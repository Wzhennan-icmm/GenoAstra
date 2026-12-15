#!/usr/bin/env python3
"""Reconcile the archived 15- and 13-tip matrices and fit four matched trees.

Run from repository root after extracting extended-assemblies into extAA and
extended-deep into extEE. No alignment trimming or realignment is performed.
"""
import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path("scripts").resolve()))
import mumsyn as m

ALL = "Osat Oruf CW09 Oniv Obar NH281 Ogla NH271 Oglu W97 Olon Omer Opun Oaus Obra Omey Lper".split()
BASE = "Osat Oruf Oniv Obar Ogla Oglu Olon Omer Opun Obra Lper".split()
PANELS = {11: set(BASE), 13: set(BASE + ["Oaus", "Omey"]),
          15: set(BASE + ["CW09", "NH281", "NH271", "W97"]), 17: set(ALL)}


def table(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2) + "\n")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source(directory, n):
    paths = list(directory.rglob("new/added/concat.aln.fa"))
    if len(paths) != 1:
        raise ValueError(f"{directory}: expected one new/added matrix, found {paths}")
    fa = paths[0]
    nex = fa.with_name("partitions.nex")
    recs = [("W97" if k == "South2" else k, s) for k, s in m.read_fasta_str(fa)]
    seq = dict(recs)
    if len(recs) != n or set(seq) != PANELS[n]:
        raise ValueError(f"{fa}: unexpected samples or duplicates: {[k for k,s in recs]}")
    parts = {}
    cursor = 0
    content = nex.read_text()
    for k, a, b in re.findall(r"charset\s+(\w+)\s*=\s*(\d+)\s*-\s*(\d+)\s*;", content, re.I):
        a, b = int(a), int(b)
        if k in parts or a != cursor + 1 or b < a:
            raise ValueError(f"{nex}: invalid or duplicate partition {k} {a}-{b}")
        parts[k] = (a - 1, b)
        cursor = b
    if (not parts or len(parts) != len(re.findall(r"\bcharset\b", content, re.I))
            or set(map(len, seq.values())) != {cursor}):
        raise ValueError(f"{fa}: invalid partitions or matrix length")
    coords = {}
    decisions = fa.parents[2] / "decisions.tsv"
    if decisions.is_file():
        with decisions.open() as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if row["panel"] == "new" and row["locus"] in parts:
                    k = row["locus"]
                    if k in coords or row["status"] != "supported":
                        raise ValueError(f"{decisions}: duplicate or unretained locus {k}")
                    coords[k] = (row["refseq"], int(row["start"]), int(row["end"]))
        if set(coords) != set(parts):
            raise ValueError(f"{decisions}: reference coordinates missing")
    provenance = dict(path=str(fa), fasta_sha256=digest(fa), partitions_sha256=digest(nex),
                      decisions_sha256=digest(decisions) if coords else None,
                      tips=n, loci=len(parts), length=cursor)
    return seq, parts, coords, provenance


def combine(aa, deep, out):
    sa, pa, ca, ma = source(aa, 15)
    sd, pd, cd, md = source(deep, 13)
    keys = [k for k in pa if k in pd]
    if not keys:
        raise ValueError("No common loci by original partition name")
    matrix = {t: [] for t in ALL}
    rows, cursor = [], 0
    for k in keys:
        a, b = pa[k]
        c, d = pd[k]
        if b-a != d-c:
            raise ValueError(f"{k}: unequal alignment lengths {b-a} vs {d-c}")
        if ca and cd and ca[k] != cd[k]:
            raise ValueError(f"{k}: different reference intervals {ca[k]} vs {cd[k]}")
        h = hashlib.sha256()
        for t in BASE:
            old, check = sa[t][a:b], sd[t][c:d]
            if old != check:
                col = next(i for i, pair in enumerate(zip(old, check), 1) if pair[0] != pair[1])
                raise ValueError(f"{k}: differing original row {t} at local column {col}")
            h.update(f">{t}\n{old}\n".encode("ascii"))
        for t in ALL:
            matrix[t].append(sa[t][a:b] if t in sa else sd[t][c:d])
        ref, lo, hi = ca.get(k, cd.get(k, (".", ".", ".")))
        rows.append(dict(locus=k, refseq=ref, ref_lo=lo, ref_hi=hi,
                         from15_start=a+1, from15_end=b, from13_start=c+1, from13_end=d,
                         start=cursor+1, end=cursor+b-a, length=b-a,
                         identical_rows=11, old11_sha256=h.hexdigest()))
        cursor += b-a
    out.mkdir(parents=True, exist_ok=False)
    table(out / "windows.tsv", rows)
    (out / "ids.txt").write_text("".join(k + "\n" for k in keys))
    (out / "partitions.nex").write_text("#NEXUS\nbegin sets;\n" + "".join(
        "  charset {locus} = {start}-{end};\n".format(**r) for r in rows) + "end;\n")
    audit = dict(source15=ma, source13=md, shared_loci=len(keys), shared_columns=cursor,
                 only15=sorted(pa.keys()-pd.keys()), only13=sorted(pd.keys()-pa.keys()),
                 checked_rows=BASE, compared_characters=11*cursor, differences=0,
                 reference_coordinates_verified=bool(ca and cd), alias={"South2": "W97"},
                 partition_index="1-based inclusive", reference_index="1-based inclusive",
                 old11_sha256_format="ASCII FASTA, single-line sequences, LF, checked_rows order")
    dump(out / "audit.json", audit)
    print("MATCHED_AUDIT", len(keys), cursor, 11*cursor, flush=True)
    return {t: "".join(s) for t, s in matrix.items()}, len(keys)


def topology(nw, tips):
    root = m.parse_newick(nw)
    if sorted(m.tree_leaves(root)) != sorted(tips):
        raise ValueError("Missing or duplicate tips in IQ-TREE result")
    branches = {}
    for node in m.tree_nodes(root):
        g = frozenset(m.tree_leaves(node))
        if "Lper" in g:
            g = frozenset(tips - g)
        if 2 <= len(g) <= len(tips)-2:
            branches[g] = node.support or "."
    asia = frozenset(tips & {"Osat", "Oruf", "CW09", "Oniv"})
    africa = frozenset(tips & {"Obar", "NH281", "Ogla", "NH271"})
    america = frozenset(tips & {"Oglu", "W97"})
    focus = asia | africa | america
    def support(g):
        return "single" if len(g) == 1 else branches.get(g, "absent")
    result = dict(asian_clade=support(asia), african_clade=support(africa),
                  american_clade=support(america), focal_group=support(focus),
                  topology="other", ufboot=".")
    if all(support(g) != "absent" for g in (asia, africa, america, focus)):
        for label, group in (("A", africa | america), ("B", asia | africa), ("C", asia | america)):
            if group in branches:
                result.update(topology=label, ufboot=branches[group])
    return result, branches


def fit(n, matrix, loci, out, exe):
    dest = out / str(n)
    dest.mkdir()
    recs = [(t, matrix[t]) for t in ALL if t in PANELS[n]]
    m.write_fasta(dest / "concat.aln.fa", recs)
    shutil.copyfile(out / "partitions.nex", dest / "partitions.nex")
    row = dict(tips=n, loci=loci, **m.alignment_stats(recs),
               fasta_sha256=digest(dest / "concat.aln.fa"))
    if exe:
        cmd = [exe, "-s", "concat.aln.fa", "--prefix", "iq", "-T", "1",
               "-m", "GTR+G", "-o", "Lper", "--seed", "37", "-B", "1000"]
        with (dest / "console.log").open("w") as f:
            proc = subprocess.run(cmd, cwd=dest, stdout=f, stderr=subprocess.STDOUT)
        if proc.returncode:
            raise RuntimeError((dest / "console.log").read_text()[-2500:])
        nw = (dest / "iq.treefile").read_text().strip()
        result, branches = topology(nw, PANELS[n])
        table(dest / "splits.tsv", [dict(clade=",".join(sorted(g)), ufboot=s)
                                    for g, s in branches.items()])
        row.update(**result, newick=nw)
        print("MATCHED_TREE", json.dumps(row), flush=True)
    dump(dest / "stats.json", row)
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--aa", type=Path, default=Path("extAA"))
    p.add_argument("--deep", type=Path, default=Path("extEE"))
    p.add_argument("--out", type=Path, default=Path("matched"))
    p.add_argument("--matrix-only", action="store_true")
    args = p.parse_args()
    exe = None
    if not args.matrix_only:
        exe = shutil.which("iqtree2") or shutil.which("iqtree")
        if not exe:
            raise RuntimeError("IQ-TREE 2 is required")
    matrix, count = combine(args.aa, args.deep, args.out)
    with ThreadPoolExecutor(4) as pool:
        rows = list(pool.map(lambda n: fit(n, matrix, count, args.out, exe), PANELS))
    table(args.out / "summary.tsv", rows)


if __name__ == "__main__":
    main()
