#!/usr/bin/env python3
"""GenoAstra 17-assembly orthology audit and matched 11/13/17-tip ML fits.
Run at the repository root under Python 3.10+ with BLAST+, MAFFT, IQ-TREE 2.
"""
import argparse
import bisect
import concurrent.futures as cf
import csv
import json
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path("scripts").resolve()))
import mumsyn as m
import genoastra_orthology as ortho

REF = "Osat"
ALL = "Osat Oruf CW09 Oniv Obar NH281 Ogla NH271 Oglu W97 Olon Omer Opun Oaus Obra Omey Lper".split()
DISTANT = {"Oaus", "Omey"}
ADDED = {"CW09", "NH281", "NH271", "W97"}
PANELS = {n: [s for s in ALL if s not in omit] for n, omit in
          [(11, ADDED | DISTANT), (13, ADDED), (17, set())]}
GAP = 10000


def read_table(p):
    with Path(p).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def table(p, rows):
    if not rows:
        raise ValueError(f"Empty table: {p}")
    with Path(p).open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def dump(p, data):
    Path(p).write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def join_inputs(work):
    """Verify original nuclear inputs and use exact reference-star deltas."""
    order = [REF, "Lper", "Omey", "Obra", "Oaus", "Opun"]
    order += [s for s in ALL if s not in order]
    genomes, pairs, full, blocks, checks = {}, [], {}, {}, []
    (work / "pairs").mkdir()
    for s in order[1:]:
        key = REF + "__" + s
        path = Path("runs", key)
        data = json.loads((path / "mumsyn.json").read_text())
        if (data.get("failed_pairs") or data.get("alignment_pending") or
                data["pairs"] != [[REF, s]] or data["method"] != "minimap2"):
            raise ValueError("Unexpected or incomplete pair: " + key)
        for g in data["genomes"]:
            sp = g["name"]
            if sp not in (REF, s):
                raise ValueError("Wrong assembly " + sp)
            if sp in genomes:
                prev = genomes[sp]
                if g["seqs"] != prev["seqs"] or g["file"]["sha256"] != prev["file"]["sha256"]:
                    raise ValueError("Reference changed in " + key)
                continue
            if len(g["seqs"]) != 12 or set(dict(g["seqs"])) != {str(i) for i in range(1, 13)}:
                raise ValueError("Require 12 numbered nuclear chromosomes for " + sp)
            g["path"] = str(Path("nuclear", sp + ".fa").resolve(strict=True))
            genomes[sp] = g
            for ext in (".fa", ".fa.gz"):
                more = Path("full", sp + ext)
                if more.is_file():
                    full[sp] = str(more.resolve())
                    break
        prefix = path / "pairs" / key
        delta = prefix.with_suffix(".filter.delta")
        digest = m.sha256_file(delta)
        if (path / "stats.json").exists():
            recorded = json.loads((path / "stats.json").read_text())
            if recorded.get("delta_sha256", digest) != digest:
                raise ValueError("Changed alignment: " + key)
        (work / "pairs" / delta.name).symlink_to(delta.resolve())
        pairs.append([REF, s])
        block = prefix.with_suffix(".blocks.tsv")
        blocks[s] = (str(block), True)
        checks.append(dict(pair=key, delta_sha256=digest, blocks_sha256=m.sha256_file(block)))
    state = dict(genomes=[genomes[n] for n in order], pairs=pairs, method="minimap2")
    hashes = m._tree_inputs(str(work), state, REF, building=True)
    hashes.update(input_blocks=checks, full_assembly_sha256={sp: m.sha256_file(p) for sp, p in full.items()},
                  nuclear_only=[n for n in order if n not in full])
    return state, blocks, full, hashes


def previous(path, reference):
    old = defaultdict(list)
    if path:
        for r in read_table(path):
            if r.get("species", REF) != REF:
                continue
            seq, a, b = r["sequence"], int(r["start"]), int(r["end"])
            if not 1 <= a <= b <= reference[seq]:
                raise ValueError("Invalid prior interval")
            old[seq].append((a, b))
        if not old:
            raise ValueError("Empty holdout")
    for seq, spans in old.items():
        merged = []
        for a, b in sorted(spans):
            if merged and a <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(b, merged[-1][1]))
            else:
                merged.append((a, b))
        old[seq] = merged
    return old


def available(old, seq, a, b):
    arr = old.get(seq, [])
    j = bisect.bisect_left(arr, (a,))
    return ((j == 0 or arr[j - 1][1] + GAP < a) and (j == len(arr) or arr[j][0] > b + GAP))


def screen(opts, out):
    with tempfile.TemporaryDirectory() as work:
        state, blocks, full, hashes = join_inputs(Path(work))
        old = previous(opts.holdout, dict(state["genomes"][0]["seqs"]))
        if opts.holdout:
            hashes["prior_sha256"] = m.sha256_file(opts.holdout)
        dump(out / "inputs.json", hashes)
        print("COPY_INPUTS", sorted(full), "NUCLEAR_ONLY", hashes["nuclear_only"], flush=True)
        args = SimpleNamespace(tree_ref=REF, locus_len=1000, locus_min_gap=GAP, strict_loci=True,
                               max_n_frac=0, orthology="off", loci=opts.pool, seed=opts.seed,
                               out=work, threads=opts.threads, block_gap=250000, min_block=100000,
                               min_block_alns=1, orthology_min_loci=1, orthology_coverage=80,
                               copy_identity=80, flank_bp=1000, flank_radius=50000,
                               orthology_fasta=[s + "=" + p for s, p in full.items()])
        original_parser = m.parse_delta_full

        def checked_delta(path, **kw):
            kw["strict"] = True
            return original_parser(path, **kw)

        class HeldOut(m.CoverIndex):
            def map(self, seq, ws, we, strict=False):
                if not available(old, seq, ws, we):
                    return None
                return super().map(seq, ws, we, strict)

        # Check all delta records. Sample and screen in two passes so only
        # block-supported candidates need 49 searches per locus.
        pool = out / "pool"
        pool.mkdir()
        with patch.object(m, "CoverIndex", HeldOut), patch.object(m, "parse_delta_full", checked_delta):
            ids, names, ref = m.sample_loci(state, args, str(pool))
        if ref != REF or set(names) != set(ALL):
            raise ValueError("Unexpected sample panel")
        coords = read_table(pool / "loci.tsv")
        positions = {k: {} for k in ids}
        spans = defaultdict(list)
        for r in coords:
            key, sp, seq, a, b = r["locus"], r["species"], r["sequence"], int(r["start"]), int(r["end"])
            if sp == REF and not available(old, seq, a, b):
                raise ValueError("Overlaps a held-out reference locus")
            spans[sp, seq].append((a, b))
            positions[key][sp] = (seq, a, b, r["strand"], float(r["alignment_identity"]))
        for intervals in spans.values():
            intervals.sort()
            if any(c - b - 1 < GAP for (_, b), (c, _) in zip(intervals, intervals[1:])):
                raise ValueError("Spacing violation")
        covered = ortho.context([(positions[k], None) for k in ids], ref, blocks, pool, ids)
        inspect = [k for k, yes in zip(ids, covered) if yes][:opts.screen]
        print("RICE17_POOL", len(ids), "WITH_BLOCK", sum(covered), "TESTED", len(inspect), flush=True)
        if not inspect:
            raise ValueError("No 17-way block-supported intervals")
        def locus(k):
            return positions[k], m.read_fasta_str(pool / "loci" / (k + ".fa"))
        args.orthology = "auto"
        accepted = m._orthology_select(state, args, str(out), ref, [locus(k) for k in inspect], ids=inspect)
        kept = [inspect[i] for i in accepted]
        tab = out / "orthology"
        outcomes = {r["locus"]: r for r in read_table(tab / "decisions.tsv")}
        if kept != [k for k in inspect if outcomes[k]["kept"] == "1"]:
            raise ValueError("Accepted loci disagree with the audit")
        counts = json.loads((tab / "summary.json").read_text())
        if not counts["complete"] or counts["searches"] != 49 * len(inspect):
            raise ValueError("Incomplete copy or reciprocal audit")
        table(out / "membership.tsv", [
            dict(locus=k, chrom=positions[k][ref][0], start=positions[k][ref][1],
                 end=positions[k][ref][2], covered=int(yes), screened=int(k in outcomes),
                 decision=outcomes[k]["reason"] if k in outcomes else ("limit" if yes else "no_block"))
            for k, yes in zip(ids, covered)])
        info = dict(seed=opts.seed, holdout=bool(old), min_gap=GAP, locus_bp=1000,
                    requested=opts.pool, drawn=len(ids), block_supported=sum(covered),
                    screen_limit=opts.screen, screened=len(inspect), searches=counts["searches"],
                    decisions=counts["decisions"], retained=len(kept), by_pair=counts["pair_status"])
        print("RICE17_SCREEN", json.dumps(info), flush=True)
        dump(out / "screen.json", info)
        return kept, positions, info


def align(out, ids, threads):
    def one(k):
        src = out / "pool" / "loci" / (k + ".fa")
        dst = src.with_suffix(".aln.fa")
        m.run_mafft(shutil.which("mafft"), "--auto --quiet", str(src), str(dst), 1)
        seq = dict(m.checked_alignment(src, dst))
        if set(seq) != set(ALL):
            raise ValueError("Invalid alignment " + k)
        return k, seq
    with cf.ThreadPoolExecutor(threads) as pool:
        aligned = dict(pool.map(one, ids))
    table(out / "aligned.tsv", [dict(locus=k, **m.alignment_stats(list(seq.items())))
                                for k, seq in aligned.items()])
    return aligned


def topology(nw, names):
    root = m.parse_newick(nw)
    if sorted(m.tree_leaves(root)) != sorted(names):
        raise ValueError("Tree has missing or duplicate samples")
    tips = frozenset(names)
    branches = {}
    for node in m.tree_nodes(root):
        group = frozenset(m.tree_leaves(node))
        subset = tips - group if "Lper" in group else group
        if len(subset) >= 2 and len(tips - subset) >= 2:
            branches[subset] = node.support or "."
    asia = tips.intersection(("Osat", "Oruf", "CW09", "Oniv"))
    africa = tips.intersection(("Obar", "NH281", "Ogla", "NH271"))
    america = tips.intersection(("Oglu", "W97"))
    focus = asia | africa | america
    def support(group):
        return "single" if len(group) == 1 else branches.get(group, "absent")
    result = dict(asian_clade=support(asia), african_clade=support(africa),
                  american_clade=support(america), focal_group=support(focus),
                  topology="other", ufboot=".")
    if all(support(g) != "absent" for g in [asia, africa, america, focus]):
        for label, grp in [("A", africa | america), ("B", asia | africa), ("C", asia | america)]:
            if grp in branches:
                result.update(topology=label, ufboot=branches[grp])
    return result, branches


def fit(dirpath, recs, loci, exe, boot):
    dirpath.mkdir()
    m.write_fasta(dirpath / "concat.aln.fa", recs)
    cmd = [exe, "-s", "concat.aln.fa", "--prefix", "iq", "-T", "1", "-m", "GTR+G",
           "-o", "Lper", "--seed", "37"]
    if boot:
        cmd += ["-B", "1000"]
    with (dirpath / "console.log").open("w") as f:
        proc = subprocess.run(cmd, cwd=dirpath, stdout=f, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError((dirpath / "console.log").read_text()[-2500:])
    nw = (dirpath / "iq.treefile").read_text().strip()
    result, branches = topology(nw, [n for n, seq in recs])
    row = dict(tips=len(recs), loci=len(loci), **result, newick=nw)
    if boot:
        row.update(m.alignment_stats(recs))
        table(dirpath / "splits.tsv", [dict(clade=",".join(sorted(g)), ufboot=s)
                                       for g, s in branches.items()])
        dump(dirpath / "stats.json", row)
        print("RICE17_TREE", json.dumps(row), flush=True)
    return row


def infer(out, ids, positions, msa, exe, opts):
    chrom = {k: positions[k][REF][0] for k in ids}
    dist = dict(Counter(chrom.values()))
    joint = {s: "".join(msa[k][s] for k in ids) for s in ALL}
    lines = ["#nexus", "begin sets;"]
    start = 1
    for k in ids:
        end = start + len(msa[k][REF]) - 1
        lines.append(f"  charset {k} = {start}-{end};")
        start = end + 1
    if not all(len(seq) == start - 1 for seq in joint.values()):
        raise ValueError("Inconsistent partitions")
    (out / "partitions.nex").write_text("\n".join(lines + ["end;", ""]))

    def primary(n):
        return fit(out / str(n), [(s, joint[s]) for s in PANELS[n]], ids, exe, True)
    with cf.ThreadPoolExecutor(opts.threads) as pool:
        rows = list(pool.map(primary, PANELS))
    table(out / "trees.tsv", rows)
    jack = {}
    if opts.jackknife and len(dist) > 1:
        def drop(task):
            n, skip = task
            keep = [k for k in ids if chrom[k] != skip]
            recs = [(s, "".join(msa[k][s] for k in keep)) for s in PANELS[n]]
            with tempfile.TemporaryDirectory() as tmp:
                return dict(omit_chr=skip, **fit(Path(tmp) / "fit", recs, keep, exe, False))
        with cf.ThreadPoolExecutor(opts.threads) as pool:
            checks = list(pool.map(drop, [(n, c) for n in PANELS for c in sorted(dist, key=int)]))
        table(out / "drop_chromosome.tsv", checks)
        for n in PANELS:
            jack[n] = dict(Counter(t["topology"] for t in checks if t["tips"] == n))
        print("RICE17_JACKKNIFE", json.dumps(jack), flush=True)
    return dict(trees=rows, chromosomes=dist, leave_one_chromosome_out=jack)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("phy17"))
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--pool", type=int, default=800)
    parser.add_argument("--screen", type=int, default=180)
    parser.add_argument("--seed", type=int, default=170037)
    parser.add_argument("--holdout", type=Path)
    parser.add_argument("--jackknife", action="store_true")
    opts = parser.parse_args()
    if min(opts.pool, opts.screen, opts.threads) < 1:
        parser.error("Require positive counts")
    exe = shutil.which("iqtree2") or shutil.which("iqtree")
    if not exe or not all(shutil.which(x) for x in ("mafft", "blastn", "makeblastdb")):
        parser.error("Require IQ-TREE 2, MAFFT and NCBI BLAST+")
    out = opts.out.resolve()
    out.mkdir(parents=True)
    versions = {x: subprocess.check_output([x, flag], stderr=subprocess.STDOUT,
                                          text=True).strip().splitlines()[0]
                for x, flag in [(exe, "--version"), ("mafft", "--version"), ("blastn", "-version")]}
    ids, positions, info = screen(opts, out)
    msa = align(out, ids, opts.threads)
    fitted = infer(out, ids, positions, msa, exe, opts)
    summary = dict(software=versions, command=sys.argv, alignment="MAFFT --auto --thread 1",
                   tree="IQ-TREE GTR+G, unpartitioned, seed 37, UFBoot 1000, outgroup Lper",
                   focal="A: Africa+America, B: Asia+Africa, C: Asia+America; requires monophyletic regions",
                   conditioning="17-way orthology, identical columns across panels. Keep all gap columns.",
                   screen=info, **fitted)
    dump(out / "summary.json", summary)
    draw(out)
    shutil.rmtree(out / "pool" / "loci")


def draw(phy_dir):
    """Render the three inferred trees with an explicit outgroup and branch support."""
    import json, shutil, subprocess
    from html import escape
    from pathlib import Path
    import mumsyn as m

    dest = Path(phy_dir)
    taxa = dict(Osat="O. sativa", Oruf="O. rufipogon", CW09="O. rufipogon", Oniv="O. nivara",
                Obar="O. barthii", NH281="O. barthii", Ogla="O. glaberrima", NH271="O. glaberrima",
                Oglu="O. glumipatula", W97="O. glumipatula", Olon="O. longistaminata",
                Omer="O. meridionalis", Opun="O. punctata", Oaus="O. australiensis",
                Obra="O. brachyantha", Omey="O. meyeriana", Lper="Leersia perrieri")
    extras = {"CW09": "CW09", "NH281": "NH281", "NH271": "NH271", "W97": "W_97"}
    deep = {"Oaus": "EE", "Omey": "GG"}
    rank = {tip: j for j, tip in enumerate(taxa)}
    ink, gray, line = "#183447", "#465F72", "#D4E0E8"
    blue, green, amber = "#628CB1", "#27796E", "#A55E18"
    width, height = 2156, 1048
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" '
           'font-family="Liberation Sans,Arial,sans-serif" role="img">',
           '<title>Oryzeae nuclear phylogenies using the same alignment columns</title>',
           '<rect width="100%" height="100%" fill="white"/>']

    def text(x, y, s, size, color=ink, weight=400, anchor="start", italic=False):
        style = ' font-style="italic"' if italic else ''
        out.append(f'<text x="{x:.2f}" y="{y:.2f}" fill="{color}" font-size="{size}" '
                   f'font-weight="{weight}" text-anchor="{anchor}"{style}>{escape(str(s))}</text>')

    def path(d, color=line, stroke=1.5):
        out.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{stroke}" stroke-linecap="round"/>')

    def point(x, y, color):
        out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="5.5" fill="{color}"/>')

    text(42, 54, "Oryzeae   /   Nuclear phylogenies across sampling designs", 35, ink, 700)
    text(width-42, 53, "GENOASTRA", 22, gray, 700, "end")
    fixed = None
    for index, (n, label) in enumerate([(11, "Original accessions"), (13, "Two additional species"),
                                        (17, "Four further accessions")]):
        folder = dest / str(n)
        stats = json.loads((folder / "stats.json").read_text())
        key = (int(stats["loci"]), int(stats["length"]))
        if fixed is None:
            fixed = key
            text(42, 94, f"{key[0]:,} shared loci    /    {key[1]:,} aligned columns    /    Maximum likelihood in IQ-TREE", 22, gray)
        elif key != fixed:
            raise ValueError("A matched tree figure requires equal alignment and locus counts")
        tree = m.parse_newick((folder / "iq.treefile").read_text())
        expected = set(taxa) - (set(extras) if n < 17 else set()) - (set(deep) if n == 11 else set())
        if sorted(m.tree_leaves(tree)) != sorted(expected):
            raise ValueError(f"Unexpected tips in {n}-sample tree")
        root = m.reroot(tree, "Lper")
        # Rotate sister groups for comparison. Never reorder tips across a split.
        for v in m.tree_nodes(root):
            v.children.sort(key=lambda c: min(rank[t] for t in m.tree_leaves(c)))
        x0 = 42 + index*704
        color = [blue, green, amber][index]
        path(f"M{x0} 128h664")
        path(f"M{x0} 128h42", color, 5)
        text(x0, 169, chr(65+index), 25, color, 700)
        text(x0+42, 169, label, 25, ink, 700)
        text(x0, 203, f"{n} assemblies     /     {int(stats['parsimony_informative']):,} parsimony-informative sites", 18, gray)
        nodes = m.tree_nodes(root)
        depth = {root: 0}
        for v in nodes[1:]:
            depth[v] = depth[v.parent] + 1
        tipx = x0 + 394
        xs = {v: (x0 + 6 + depth[v] * 388 / max(depth.values())) if v.children else tipx for v in nodes}
        ys = {t: 252 + k*652/(n-1) for k,t in enumerate(m.tree_leaves(root))}
        y = {}
        for v in reversed(nodes):
            if not v.children:
                y[v] = ys[v.name]
                continue
            lo, hi = y[v.children[0]], y[v.children[-1]]
            y[v] = (lo+hi)/2
            path(f"M{xs[v]:.2f} {lo:.2f}V{hi:.2f}", "#48687D", 2)
            for c in v.children:
                nm = c.name
                col = amber if nm in extras else green if nm in deep else "#48687D"
                path(f"M{xs[v]:.2f} {y[c]:.2f}H{xs[c]:.2f}", col, 2)
                if not c.children:
                    point(tipx, y[c], col if nm in extras or nm in deep else blue)
                    text(tipx+15, y[c]+6, taxa[nm], 19, ink, italic=True)
                    tag = extras.get(nm, deep.get(nm, ""))
                    if tag:
                        text(x0+664, y[c]+6, tag, 17, col, 700, "end")
                elif c.support:
                    support = float(c.support)
                    if not 0 <= support <= 100:
                        raise ValueError(f"Unexpected UFBoot {c.support}")
                    cx = (xs[v]+xs[c])/2
                    out.append(f'<rect x="{cx-12:.2f}" y="{y[c]-9:.2f}" width="24" height="18" fill="white"/>')
                    text(cx, y[c]+4.6, f"{support:.0f}", 13.5, ink, 600, "middle")
    path(f"M42 947H{width-42}")
    text(42, 985, "Numbers show ultrafast bootstrap support (%). Trees are rooted on Leersia perrieri. Branch lengths are schematic.", 19, gray)
    for x, color, s in [(1408, blue, "Original"), (1545, green, "Added species"), (1740, amber, "Additional accessions")]:
        point(x, 978, color)
        text(x+14, 985, s, 18, gray)
    text(42, 1021, "Each tip represents one assembly. EE and GG denote genome types. The GG accession represents Oryza meyeriana var. indandamanica.", 18, gray)
    out.append("</svg>")
    svg = dest / "rice17_trees.svg"
    svg.write_text("\n".join(out)+"\n", encoding="utf-8")
    if shutil.which("rsvg-convert"):
        for fmt in ("pdf", "png"):
            subprocess.run(["rsvg-convert", "-f", fmt, "-o", str(svg.with_suffix("."+fmt)), str(svg)], check=True)


if __name__ == "__main__":
    main()
