#!/usr/bin/env python3
"""Fit unrooted trees to projected autosomal loci. No guide tree enters inference.

Inputs: panel.tsv (code, species, accession, level, url), reference.nwk,
and one aligned Code.fa per sample. Headers are chrN_position, 1-based.
Columns are anchored on GRCh38. Insertions relative to GRCh38 are absent.
Dependencies: Python 3.9+, NumPy, GenoAstra scripts/, optional IQ-TREE 2.
"""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

CLADES = {
    "gibbon": "Hsap Hagi Hmue Hklo Hmol Hpil Hleu Ssyn Nleu Nsik Ncon Ngab",
    "papionini": "Mmul Panu Mleu Caty Msph Late Pham Pcyn Pkin Purs Ctor",
    "platyrrhini": "Hsap Cimi Sbol Cjac Anan Afus Pcup Lros Soed Apal Ccal Ahyb",
    "strepsirrhini": "Ogar Pcoq Psim Mmur Dmad Lcat Cmed Alan Eruf Vrub Cmaj",
}
SUMMARY = ("panel target_n tips loci chromosomes sites variable informative "
           "min_pair_bp method shared ref_splits inferred_splits RF RF_normalized "
           "NJ_vs_ML_RF status").split()
SEED = 1729


def write(path, header, rows):
    with open(path, "w", encoding="utf8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def projected(p, length, keys=None):
    records = {}
    for name, seq in ga.read_fasta_str(p):
        if keys is not None and name not in keys:
            raise ValueError(f"{p}: unknown anchor {name}")
        if name in records or len(seq) != length:
            raise ValueError(f"{p}: duplicate or length mismatch for {name}")
        seq = re.sub(b"[^ACGT]", b"-", seq.upper().encode("ascii"))
        if seq.count(b"-") <= 0.30 * length:
            records[name] = seq
    return records


def coord(key):
    c, s = key.rsplit("_", 1)
    if not re.fullmatch(r"chr(?:[1-9]|1[0-9]|2[0-2])", c) or int(s) < 1:
        raise ValueError(f"Non-autosomal or invalid anchor {key}")
    return int(c[3:]), int(s)


def choose(keys, presence, cap):
    # Order by occupancy and modestly favor underrepresented genomes.
    # Polymorphism, tree topology and taxonomic labels are deliberately ignored.
    n = presence.shape[0]
    count = presence.sum(axis=0)
    ok = count >= max(4, int(np.ceil(0.75 * n)))
    if not ok.any():
        return []
    freq = presence[:, ok].mean(axis=1)
    weights = np.minimum(4.0, 1.0 / np.maximum(0.01, freq))
    score = np.round(weights @ presence, 6)
    priority = sorted(np.flatnonzero(ok), key=lambda j: (
        -score[j], hashlib.sha256(keys[j].encode()).digest()))
    picked, bychr = [], {}
    for j in priority:
        c, s = coord(keys[j])
        positions = bychr.setdefault(c, [])
        if all(abs(s - t) >= 2800000 for t in positions):
            positions.append(s)
            picked.append(keys[j])
            if len(picked) == cap:
                break
    return sorted(picked, key=coord)


def prune(n, keep):
    if not n.children:
        return n.name if n.name in keep else ""
    children = [x for x in (prune(c, keep) for c in n.children) if x]
    if len(children) > 1:
        return "(" + ",".join(children) + ")"
    return children[0] if children else ""


def split_info(tree):
    splits, leaves = ga.tree_splits(tree)
    root = ga.parse_newick(tree)
    if len(ga.tree_leaves(root)) != len(leaves):
        raise ValueError("Nonunique tree tips")
    info = {}
    for node in ga.tree_nodes(root):
        if not node.children or node is root:
            continue
        x = frozenset(ga.tree_leaves(node))
        k = leaves - x if min(leaves) in x else x
        if k in splits and node.support:
            info[k] = node.support
    return splits, leaves, info


def nj(d, species, bootstrap=None):
    """Neighbor joining. Return unrooted topology only; no branch length fit."""
    clades = [frozenset([x]) for x in species]
    labels = list(species)
    universe = frozenset(species)
    while len(labels) > 3:
        s = d.sum(axis=0)
        q = (len(labels) - 2) * d - s[:, None] - s[None, :]
        np.fill_diagonal(q, np.inf)
        a, b = sorted(np.unravel_index(np.argmin(q), q.shape))
        keep = [i for i in range(len(d)) if i != a and i != b]
        delta = (d[a, keep] + d[b, keep] - d[a, b]) / 2
        d = np.pad(d[np.ix_(keep, keep)], ((0, 1), (0, 1)))
        d[-1, :-1] = d[:-1, -1] = delta
        joined = clades[a] | clades[b]
        side = universe - joined if min(universe) in joined else joined
        support = "" if bootstrap is None else f"{bootstrap.get(side, 0):.1f}"
        labels = [labels[i] for i in keep] + [f"({labels[a]},{labels[b]}){support}"]
        clades = [clades[i] for i in keep] + [joined]
    return "(" + ",".join(labels) + ");"


def distances(mats, leaves, reps):
    overlaps, mismatches = [], []
    for mat in mats:
        x = (mat != 45).astype(float)
        full = x @ x.T
        same = np.zeros_like(full)
        for b in b"ACGT":
            x = (mat == b).astype(float)
            same += x @ x.T
        overlaps.append(full)
        mismatches.append(full - same)
    ov, mm = np.array(overlaps), np.array(mismatches)
    minimum = int(ov.sum(axis=0).min())
    if minimum < 1000:
        return None, minimum, 0

    def estimate(weights):
        den = np.einsum("k,kij->ij", weights, ov)
        if den.min() == 0:
            return None
        frac = np.einsum("k,kij->ij", weights, mm) / den
        if frac.max() >= 0.75:
            return None
        return -0.75 * np.log1p(-4.0 / 3.0 * frac)

    main = estimate(np.ones(len(mats)))
    if main is None:
        return None, minimum, 0
    counts, valid = Counter(), 0
    rng = np.random.default_rng(SEED)
    for weights in rng.multinomial(len(mats), [1/len(mats)] * len(mats), size=reps):
        boot = estimate(weights)
        if boot is not None:
            counts.update(ga.tree_splits(nj(boot, leaves))[0])
            valid += 1
    supports = {k: v * 100 / valid for k, v in counts.items()} if valid else None
    return nj(main, leaves, supports), minimum, valid


def run_ml(folder, args, large):
    exe = shutil.which("iqtree2") or shutil.which("iqtree") or shutil.which("iqtree3")
    if not exe or args.nj_only:
        return None
    cmd = [exe, "-s", "alignment.fa", "-m", "GTR+G4", "-bb", "1000",
           "-nt", "2", "-seed", str(SEED), "-pre", "ml", "-redo", "-quiet"]
    with open(folder / "execution.log", "w") as log:
        print(" ".join(cmd), file=log, flush=True)
        try:
            subprocess.run(cmd, cwd=folder, stdout=log, stderr=subprocess.STDOUT,
                           check=True, timeout=args.timeout if large else max(360, args.timeout // 2))
            tree = (folder / "ml.treefile").read_text().strip()
            if any(not n.support for n in ga.tree_nodes(ga.parse_newick(tree))
                   if n.children and n.parent):
                print("Missing ML support values. Check ml.treefile.", file=log)
                return None
            return tree
        except (OSError, subprocess.SubprocessError) as err:
            print(str(err), file=log)
            return None


def analyze(label, target, args, db, meta, keys, guide):
    out = args.out / label
    out.mkdir(exist_ok=True)
    result = dict(panel=label, target_n=len(target))

    def stop(reason):
        result["status"] = reason
        print(label, reason, flush=True)
        return result

    active = [x for x in target if x in db and len(db[x]) >= 5]
    retained = []
    while len(active) >= 4:
        presence = np.array([[k in db[t] for k in keys] for t in active], dtype=bool)
        retained = choose(keys, presence, args.max_loci if label == "all" else min(args.clade_loci, {"gibbon":500,"papionini":100,"platyrrhini":78,"strepsirrhini":42}[label]))
        if len(retained) < 5:
            break
        good = [x for x in active if sum(k in db[x] for k in retained) >= max(5, 0.1*len(retained))]
        if good == active:
            break
        active = good
    result.update(tips=len(active), loci=len(retained))
    write(out / "taxa.tsv", ["code", "species", "callable", "selected_callable", "retained"],
          [(t, meta.get(t, "NA"), len(db.get(t, {})), sum(k in db.get(t, {}) for k in retained),
            int(t in active)) for t in target])
    if len(active) < 4 or len(retained) < 5:
        return stop("insufficient_data")
    species = [meta[t] for t in active]
    absent = b"-" * args.length
    mats, loci, pos = [], [], 0
    for k in retained:
        mat = np.stack([np.frombuffer(db[t].get(k, absent), dtype=np.uint8) for t in active])
        keep = (mat != 45).mean(axis=0) >= 0.70
        if keep.sum() < 250:
            continue
        mats.append(mat[:, keep])
        loci.append([k, sum(k in db[t] for t in active), pos + 1, pos + int(keep.sum())])
        pos += int(keep.sum())
    write(out / "loci.tsv", ["anchor", "called_taxa", "concat_start1", "concat_end1"], loci)
    result.update(loci=len(loci), chromosomes=len(set(coord(k)[0] for k, *_ in loci)))
    if len(mats) < 5:
        return stop("short_alignment")
    cat = np.concatenate(mats, axis=1)
    calls = np.stack([(cat == b).sum(axis=0) for b in b"ACGT"])
    result.update(sites=pos, variable=int(((calls > 0).sum(axis=0) >= 2).sum()),
                  informative=int(((calls > 1).sum(axis=0) >= 2).sum()))
    ga.write_fasta(out / "alignment.fa", [(name, row.tobytes().decode()) for name, row in zip(species, cat)])
    print("ALIGNMENT", result, flush=True)
    if result["informative"] < 10:
        return stop("too_few_informative_sites")
    njtree, common, reps = distances(mats, species, args.reps)
    result.update(min_pair_bp=common)
    if njtree is None:
        return stop("low_overlap_or_saturation")
    (out / "nj.nwk").write_text(njtree + "\n")
    print("NJ",label,njtree,flush=True)
    ml = run_ml(out, args, label == "all")
    tree = ml or njtree
    method = "IQ-TREE GTR+G4 UFBoot 1000" if ml else f"JC69 NJ locus bootstrap {reps}"
    (out / "tree.nwk").write_text(tree + "\n")
    ref = prune(guide, set(species)) + ";"
    (out / "reference_pruned.nwk").write_text(ref + "\n")
    r, rset = ga.tree_splits(ref)
    s, leaves, support = split_info(tree)
    if leaves != rset or leaves != frozenset(species):
        raise ValueError(f"{label}: inconsistent taxa")
    rf = len(r ^ s)
    result.update(method=method, shared=len(s & r), ref_splits=len(r), inferred_splits=len(s),
                  RF=rf, RF_normalized=round(rf / max(1, len(s) + len(r)), 6),
                  NJ_vs_ML_RF=len(s ^ ga.tree_splits(njtree)[0]) if ml else "NA",
                  status="complete" if active == target else "partial_taxa")
    rows = []
    for side in r | s:
        opposite = leaves - side
        a, b = sorted([sorted(side), sorted(opposite)], key=lambda x: (len(x), x))
        rows.append((",".join(a), ",".join(b), int(side in r), int(side in s), support.get(side, "NA")))
    write(out / "splits.tsv", ["side_A", "side_B", "reference", "inferred", "support_pct"], sorted(rows))
    root = ga.parse_newick(tree)
    if label != "all" and target[0] in active:
        root = ga.reroot(root, meta[target[0]])
        display = "display outgroup " + meta[target[0]]
    else:
        display = "unrooted, arbitrary display node"
    ga.draw_tree(str(out / "tree.svg"), root, f"{label.capitalize()} | {len(active)} taxa, {len(mats)} loci",
                 f"{method} | {display} | unrooted RF {rf}", kind="cladogram")
    print(result, flush=True)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for opt in ["ga", "data", "meta", "reference", "out"]:
        p.add_argument("--" + opt, type=Path, required=True)
    p.add_argument("--max-loci", type=int, default=256)
    p.add_argument("--clade-loci", type=int, default=500)
    p.add_argument("--timeout", type=int, default=1000)
    p.add_argument("--length", type=int, default=900)
    p.add_argument("--reps", type=int, default=200)
    p.add_argument("--nj-only", action="store_true")
    args = p.parse_args()
    sys.path.insert(0, str(args.ga.resolve()))
    global ga
    import mumsyn as ga
    if args.out.exists() and (args.out / "all").exists():
        p.error("Use a fresh output directory")
    args.out.mkdir(exist_ok=True, parents=True)
    meta = {}
    with open(args.meta, encoding="utf-8-sig") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["code"] in meta:
                raise ValueError("Duplicate panel code")
            meta[row["code"]] = row["species"].replace(" ", "_")
    guide = ga.parse_newick(args.reference.read_text().strip())
    if not set(meta.values()) <= set(ga.tree_leaves(guide)) or len(set(meta.values())) != len(meta):
        p.error("Check reference names against panel")
    db = {}
    keys = None
    for code in ["Hsap"] + [x for x in meta if x != "Hsap"]:
        files = list(args.data.rglob(code + ".fa"))
        if not files and code != "Hsap":
            continue
        if not files or len(files) > 1 and len({hashlib.sha256(f.read_bytes()).digest() for f in files}) != 1:
            raise ValueError(f"{code}: missing reference or conflicting input files")
        db[code] = projected(files[0], args.length, keys)
        if code == "Hsap":
            keys = set(db[code])
    keys = sorted(keys, key=coord)
    panels = {"all": list(meta), **{k: v.split() for k, v in CLADES.items()}}
    with ThreadPoolExecutor(max_workers=2) as ex:
        jobs = [ex.submit(analyze, k, t, args, db, meta, keys, guide) for k, t in panels.items()]
        rows = [j.result() for j in jobs]
    write(args.out / "summary.tsv", SUMMARY, [[r.get(k, "NA") for k in SUMMARY] for r in rows])
    print((args.out / "summary.tsv").read_text(), flush=True)
    if rows[0]["status"] not in ("complete", "partial_taxa"):
        raise SystemExit("Full-panel inference unavailable. See summary.tsv.")


if __name__ == "__main__":
    main()
