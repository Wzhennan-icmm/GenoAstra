#!/usr/bin/env python3
"""Compare three local rearrangements in 17-tip alignments using IQ-TREE 2.

python3 au17.py matched phy17 --out au
Input directories contain 17/concat.aln.fa, 17/iq.treefile and partitions.nex.
"""
import argparse
import csv
import hashlib
import json
import math
import random
import re
import shutil
import subprocess
from collections import Counter
from pathlib import Path

AS = frozenset("Osat Oruf CW09 Oniv".split())
AF = frozenset("Obar NH281 Ogla NH271".split())
SA = frozenset(["Oglu", "W97"])
FOCUS = AS | AF | SA
TIPS = FOCUS | set("Olon Omer Opun Oaus Obra Omey Lper".split())
REGIONS = {"Asia": AS, "Africa": AF, "South_America": SA, "focal_group": FOCUS}
SPLITS = {"A": AF | SA, "B": AS | AF, "C": AS | SA}
TESTS = ("lnL", "deltaL", "bp_RELL", "p_KH", "p_SH", "c_ELW", "p_AU")


def write(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False)+"\n", encoding="utf-8")


def clades(newick):
    """All internal splits oriented away from Lper. Ignore lengths and node labels."""
    text = re.sub(r"\[[^]]*\]|:[^,();]*", "", newick.strip())
    text = re.sub(r"\)[^,();]*", ")", text).replace("'", "")
    tree = re.findall(r"\w+|[(),;]", text)
    stack, tips, groups = [], [], set()
    for tok in tree:
        if tok == "(":
            stack.append([])
        elif tok == ")":
            node = frozenset(stack.pop())
            if stack:
                stack[-1].extend(node)
            side = TIPS-node if "Lper" in node else node
            if 2 <= len(side) <= len(TIPS)-2:
                groups.add(side)
        elif tok not in ",;":
            tips.append(tok)
            stack[-1].append(tok)
    if stack or sorted(tips) != sorted(TIPS):
        raise ValueError("Expected the 17 unique panel labels in the tree")
    return groups


def serialize(groups):
    def subtree(node, top=False):
        inside = [g for g in groups if g < node]
        children = [g for g in inside if not any(g < other for other in inside)]
        free = node.difference(*children)
        labels = [subtree(c) for c in children] + list(free)
        if top:
            labels = sorted(labels) + ["Lper"]
        else:
            labels.sort()
        return "("+",".join(labels)+")"
    text = subtree(TIPS-{"Lper"}, True)+";"
    if clades(text) != groups:
        raise ValueError("Tree serialization changed the requested splits")
    return text


def candidates(nw):
    groups = clades(nw)
    missing = [name for name, region in REGIONS.items() if region not in groups]
    if missing:
        return {}, "Not monophyletic with Lper as outgroup: "+", ".join(missing)
    backbone = groups-set(SPLITS.values())
    if len(backbone) != len(TIPS)-4:
        return {}, "Unresolved non-focal split(s). No arbitrary resolution performed."
    return {t: serialize(backbone | {split}) for t, split in SPLITS.items()}, ""


def partitions(fa, nex):
    recs = [item.splitlines() for item in fa.read_text().split(">")[1:]]
    if sorted(r[0].split()[0] for r in recs) != sorted(TIPS):
        raise ValueError("Alignment samples do not match the expected 17")
    groups, pos = {}, 0
    text = nex.read_text()
    for key, a, b in re.findall(r"charset\s+(\w+)\s*=\s*(\d+)\s*-\s*(\d+)\s*;", text, re.I):
        a, b = int(a)-1, int(b)
        if key in groups or a != pos or b <= a:
            raise ValueError("Duplicate or noncontiguous partition "+key)
        groups[key], pos = (a, b), b
    if (not groups or len(groups) != len(re.findall(r"\bcharset\b", text, re.I))
            or {len("".join(r[1:])) for r in recs} != {pos}):
        raise ValueError("Partitions must span the alignment exactly")
    return groups, pos


def user_tree_results(report):
    lines = report.read_text().splitlines()
    headings = [i for i, line in enumerate(lines)
                if re.match(r"^\s*Tree\s+logL\s+deltaL\b", line, re.I) and "p-AU" in line]
    if len(headings) != 1:
        raise ValueError("Expected one USER TREES table including p-AU in "+str(report))
    headers = [s.replace("-", "_") for s in lines[headings[0]].split()[1:]]
    headers[0] = "lnL"
    if set(headers) != set(TESTS):
        raise ValueError(f"Unexpected USER TREES table headings: {headers}")
    rows = {}
    for line in lines[headings[0]+1:]:
        vals = [s for s in line.split() if s not in {"+", "-"}]
        if not vals or not vals[0].isdigit():
            continue
        if int(vals[0]) != len(rows)+1 or len(vals) != 1+len(headers):
            raise ValueError("Unrecognized candidate result: "+line)
        row = dict(zip(headers, map(float, vals[1:])))
        if not math.isfinite(row["lnL"]) or not 0 <= row["p_AU"] <= 1:
            raise ValueError("Invalid lnL or AU value: "+line)
        rows["ABC"[len(rows)]] = row
        if len(rows) == 3:
            return rows
    raise ValueError("Incomplete USER TREES results")


def site_scores(path, n, tests):
    """IQ-TREE may prepend its reference tree. Preserve user tree order."""
    lines = [s.split() for s in path.read_text().splitlines() if s.strip()]
    if len(lines[0]) != 2 or int(lines[0][1]) != n:
        raise ValueError("Bad IQ-TREE site-likelihood header")
    data = lines[1:]
    if len(data) not in (3, 4) or any(len(row) != n+1 for row in data):
        raise ValueError(f"Expected three user trees with optional initial row, got {len(data)} rows")
    vals, checks = {}, []
    # IQ-TREE prints LL with finite precision. Allow small cumulative rounding,
    # then verify the relative contrasts using a separate total-difference check.
    report_bound = 0.0005
    for i, (t, row) in enumerate(zip("ABC", data[-3:]), len(data)-2):
        vals[t] = list(map(float, row[1:]))
        observed = math.fsum(vals[t])
        expected = tests[t]["lnL"]
        # IQ-TREE 2.0.7 emits six significant digits per site. Sum each
        # value's maximum rounding error; zero is the exact log(1).
        tol = report_bound + math.fsum(0.5*10**(math.floor(math.log10(abs(v)))-5)
                                      for v in vals[t] if v)
        error = observed-expected
        if not math.isfinite(error) or abs(error) > tol:
            raise ValueError(f"Candidate {t} row {row[0]} sum={observed} report={expected} tol={tol}")
        checks.append(dict(topology=t, sitelh_row=i, label=row[0], iqtree_lnL=expected,
                           site_sum=observed, residual=error, tolerance=tol))
    return vals, checks


def best(scores):
    near = [k for k, v in scores.items() if abs(v-max(scores.values())) < 1e-7]
    return near[0] if len(near) == 1 else "tie"


def compare(spans, vals, tests, out, reps, seed):
    rows = []
    total = {t: math.fsum(v) for t, v in vals.items()}
    anchor = max(total, key=total.get)
    for t in "ABC":
        # IQ-TREE's displayed deltaL can be rounded to a few significant figures.
        if not math.isclose(tests[anchor]["lnL"]-tests[t]["lnL"], tests[t]["deltaL"],
                            abs_tol=0.02, rel_tol=0.005):
            raise ValueError("Inconsistent IQ-TREE deltaL for "+t)
    for k, (a, b) in spans.items():
        score = {t: math.fsum(v[a:b]) for t, v in vals.items()}
        omit = {t: total[t]-score[t] for t in "ABC"}
        rows.append(dict(locus=k, aln_start=a+1, aln_end=b, length=b-a, **score,
                         winner=best(score), **{"omit_"+t: omit[t] for t in "ABC"},
                         omit_winner=best(omit)))
    write(out/"windows.tsv", rows)
    rng = random.Random(seed)
    # Center within each window to remove the common likelihood offset.
    blocks = [tuple(r[t]-r["A"] for t in "ABC") for r in rows]
    wins = Counter()
    for _ in range(reps):
        draws = rng.choices(blocks, k=len(rows))
        scores = dict(zip("ABC", map(math.fsum, zip(*draws))))
        wins[best(scores)] += 1
    by_window = Counter(r["winner"] for r in rows)
    deleted = Counter(r["omit_winner"] for r in rows)
    table = [dict(topology=t, **tests[t], windows=by_window[t], leave_one_out=deleted[t],
                  bootstrap_wins=wins[t], bootstrap_fraction=wins[t]/reps) for t in "ABC"]
    write(out/"summary.tsv", table)
    return dict(winner=best(total), results=table, ties=dict(windows=by_window["tie"],
                leave_one_out=deleted["tie"], bootstrap=wins["tie"]))


def run(src, args):
    out = args.out/src.name
    out.mkdir(parents=True, exist_ok=args.parse_only)
    fa = src/"17/concat.aln.fa"
    tree = src/"17/iq.treefile"
    nex = src/"partitions.nex"
    spans, n = partitions(fa, nex)
    trees, reason = candidates(tree.read_text())
    meta = dict(panel=src.name, sites=n, windows=len(spans),
                sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (fa, tree, nex)},
                groups={k: sorted(g) for k, g in REGIONS.items()},
                changes={"A": "Africa+South America", "B": "Asia+Africa", "C": "Asia+South America"})
    if reason:
        save(out/"summary.json", dict(meta, status="untestable", reason=reason))
        print("AU17_SKIP", src.name, reason, flush=True)
        return
    candidate_text = "".join(nw+"\n" for nw in trees.values())
    if args.parse_only:
        if (out/"candidates.nwk").read_text() != candidate_text:
            raise ValueError("Candidates changed since original fit")
        orig = json.loads((out/"manifest.json").read_text())
        if orig["sha256"] != meta["sha256"]:
            raise ValueError("Inputs changed since original fit")
        meta = orig
    else:
        (out/"candidates.nwk").write_text(candidate_text)
        exe = args.iqtree or shutil.which("iqtree2") or shutil.which("iqtree")
        if not exe:
            raise RuntimeError("IQ-TREE 2 is required")
        cmd = [exe, "-s", str(fa.resolve()), "-te", str(tree.resolve()), "-m", "GTR+G",
               "-z", "candidates.nwk", "-n", "0", "-zb", "10000", "-au", "-wsl",
               "--prefix", "test", "-T", "1", "--seed", str(args.seed), "-o", "Lper"]
        meta.update(command=cmd, model="GTR+G, unpartitioned; candidate branches optimized by IQ-TREE",
                    AU="IQ-TREE site resampling, 10000 replicates")
        save(out/"manifest.json", meta)
        with (out/"console.log").open("w") as log:
            proc = subprocess.run(cmd, cwd=out, stdout=log, stderr=subprocess.STDOUT)
        if proc.returncode:
            raise RuntimeError((out/"console.log").read_text()[-3000:])
    tests = user_tree_results(out/"test.iqtree")
    vals, checks = site_scores(out/"test.sitelh", n, tests)
    write(out/"likelihood_check.tsv", checks)
    result = compare(spans, vals, tests, out, args.reps, args.seed)
    meta.update(status="ok", window_replicates=args.reps, window_seed=args.seed,
                resampling="Whole windows with replacement. Window and deletion scores use the full-data "
                           "branch lengths and model parameters of each candidate without refitting.",
                tie_tolerance=1e-7, **result)
    save(out/"summary.json", meta)
    print("AU17_RESULT", src.name, json.dumps(result), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", nargs="+", type=Path)
    p.add_argument("--out", type=Path, default=Path("au"))
    p.add_argument("--seed", type=int, default=170037)
    p.add_argument("--reps", type=int, default=10000)
    p.add_argument("--iqtree")
    p.add_argument("--parse-only", action="store_true", help="Reparse prior IQ-TREE output")
    opts = p.parse_args()
    if opts.reps <= 0:
        p.error("Positive replicate count required")
    for folder in opts.inputs:
        run(folder, opts)
