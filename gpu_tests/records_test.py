#!/usr/bin/env python3
"""Tests of the run records, the simulated pairs and the benchmark, the index cache, the breakpoint intervals, the
status of extracted regions and the divergence loci of mumsyn:

  - mumsyn simulate: a pair of genomes with known rearrangements, duplications and small indels (truth tables);
  - mumsyn run: run_manifest.json (inputs and their sha256, programs and versions, host, options, stages, status),
    run_steps.tsv (wall time on a monotonic clock, CPU time, memory of the process tree); a second run reuses the
    alignment; a genome changed: its pair aligned again;
  - --index-cache: the index of a genome that is the reference of two pairs built once, reused by a later run, the
    same alignments as without it;
  - pairs/A__B.breakpoints.tsv: every simulated inversion and translocation found within 1 kb, nested blocks
    (small inversions) with two breakpoints;
  - mumsyn extract: precision, status (unique, split, ambiguous) and flank anchors of the counterparts; a duplicated
    segment ambiguous with --all-alignments;
  - mumsyn bench: manifest, metrics and the comparison of the outputs (the same records with 1 and 2 threads),
    accuracy against the simulated truth;
  - mumsyn diff (two alignment methods): the divergence loci (diff_loci.tsv, report, small plots).

usage: records_test.py BUILD_DIR WORK_DIR [THREADS]
"""
import csv
import hashlib
import importlib.machinery
import json
import os
import shutil
import subprocess
import sys

B, W = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
TH = sys.argv[3] if len(sys.argv) > 3 else "2"
MUMSYN = os.path.join(B, "mumsyn")
os.makedirs(W, exist_ok=True)
fails = 0


def check(cond, what):
    global fails
    print(("ok   " if cond else "FAIL ") + what)
    if not cond:
        fails += 1


def run(*args, ok=True):
    r = subprocess.run([MUMSYN] + list(args), cwd=W, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       universal_newlines=True)
    if ok and r.returncode != 0:
        print(r.stderr[-2000:])
    return r


def P(*f):
    return os.path.join(W, *f)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def tsv(p):
    """rows of a table: comment lines ("# ...") skipped, the first other line the header (with or without #)"""
    with open(p) as f:
        rows = [l.rstrip("\n").split("\t") for l in f if not l.startswith("# ")]
    head = [h.lstrip("#") for h in rows[0]]
    return [dict(zip(head, r)) for r in rows[1:] if not r[0].startswith("#")]


m = importlib.machinery.SourceFileLoader("mumsyn_records_test", MUMSYN).load_module()
m.log = lambda msg: None

# ---------------------------------------------------------------- simulated pair
for d in ("sim", "r1", "r2", "ix", "ix0", "bench", "two"):
    shutil.rmtree(P(d), ignore_errors=True)
r = run("simulate", "-o", "sim", "--size", "2M", "--duplications", "4", "--seed", "7")
ev = [l.split("\t") for l in open(P("sim", "events.tsv")) if not l.startswith("#")] if r.returncode == 0 else []
check(r.returncode == 0 and all(os.path.isfile(P("sim", f)) for f in ("A.fa", "B.fa", "truth.tsv", "events.tsv",
                                                                        "sim.json"))
      and sum(1 for e in ev if e[0] == "duplication") == 4 and any(e[0] == "inversion" for e in ev),
      "mumsyn simulate: A.fa, B.fa, truth tables, %d events" % len(ev))

# ---------------------------------------------------------------- run records
A, Bf = P("sim", "A.fa"), P("sim", "B.fa")
r = run("run", "-o", "r1", "--aligner", "mummer", "-t", TH, "--formats", "svg", "A=" + A, "B=" + Bf)
man = json.load(open(P("r1", "run_manifest.json"))) if r.returncode == 0 else {"runs": [{}]}
last = man["runs"][-1]
ins = dict((x.get("name") or os.path.basename(x["path"]), x) for x in last.get("inputs") or [])
check(r.returncode == 0 and man.get("format") == 1 and last.get("status") == "done" and
      any(x.get("sha256") == sha(A) for x in ins.values()) and any(x.get("sha256") == sha(Bf) for x in ins.values()) and
      last.get("mumsyn") and last.get("host") and last.get("tools") and last.get("stages"),
      "run_manifest.json: inputs with their sha256, programs, host, options, stages, status")
steps = tsv(P("r1", "run_steps.tsv")) if os.path.isfile(P("r1", "run_steps.tsv")) else []
nuc = [s for s in steps if s["step"] == "nucmer"]
check(nuc and float(nuc[0]["wall_s"]) > 0 and float(nuc[0]["user_s"]) > 0 and
      (nuc[0]["tree_rss_mb"] not in ("", "-") or nuc[0]["max_rss_mb"] not in ("", "-")) and
      any(s["step"] == "delta-filter" for s in steps),
      "run_steps.tsv: nucmer and delta-filter, wall time %s s, memory %s MB" % (nuc[0]["wall_s"] if nuc else "?",
                                                                               nuc[0]["tree_rss_mb"] if nuc else "?"))
r = run("run", "-o", "r1", "--aligner", "mummer", "-t", TH, "--formats", "svg", "A=" + A, "B=" + Bf)
man = json.load(open(P("r1", "run_manifest.json")))
check(r.returncode == 0 and "A vs B: cached" in r.stderr and len(man["runs"]) == 2,
      "a second run reuses the alignment (same genomes, same command), recorded as a second run")
shutil.copy(Bf, P("sim", "B2.fa"))
with open(P("sim", "B2.fa"), "a") as f:
    f.write(">extra\n" + "ACGT" * 500 + "\n")
r = run("run", "-o", "r1", "--aligner", "mummer", "-t", TH, "--formats", "svg", "A=" + A, "B=" + P("sim", "B2.fa"))
check(r.returncode == 0 and "A vs B: cached" not in r.stderr, "a genome changed: its pair aligned again")

# ---------------------------------------------------------------- index cache
C = P("sim", "C.fa")
with open(Bf) as fi, open(C, "w") as fo:          # a third genome: B with its sequences renamed
    for line in fi:
        fo.write(line.replace(">", ">c_", 1) if line.startswith(">") else line)
gl = ["A=" + A, "B=" + Bf, "C=" + C]
r0 = run("run", "-o", "ix0", "--aligner", "mummer", "-t", TH, "--formats", "svg", "--pairs", "ref", *gl)
r = run("run", "-o", "ix", "--aligner", "mummer", "-t", TH, "--formats", "svg", "--pairs", "ref", *gl, "--index-cache")
keys = [f for f in os.listdir(P("ix", "index_cache"))] if os.path.isdir(P("ix", "index_cache")) else []


def records(p):
    with open(p) as f:
        return [l for l in f.read().split("\n")[1:]]
same = all(records(P(d, "pairs", "A__%s.filter.delta" % x)) == records(P("ix0", "pairs", "A__%s.filter.delta" % x))
           for d in ("ix",) for x in "BC") if r.returncode == 0 and r0.returncode == 0 else False
check(r.returncode == 0 and any(k.endswith(".key") for k in keys) and same,
      "--index-cache: the index of A (reference of 2 pairs) built once, the same alignments as without it")
shutil.rmtree(P("ix", "pairs"), ignore_errors=True)
r = run("run", "-o", "ix", "--aligner", "mummer", "-t", TH, "--formats", "svg", "--pairs", "ref", *gl, "--index-cache")
check(r.returncode == 0 and "index of A: reused" in r.stderr, "--index-cache: the index reused by a later run")

# ---------------------------------------------------------------- breakpoint intervals
bpf = P("r1", "pairs", "A__B.breakpoints.tsv")
r = run("run", "-o", "r2", "--aligner", "mummer", "-t", TH, "--formats", "svg", "A=" + A, "B=" + Bf)
bpf = P("r2", "pairs", "A__B.breakpoints.tsv")
bps = []
if os.path.isfile(bpf):
    for row in tsv(bpf):
        bps.append({"on": row["on"], "seq": row["seq"], "left": int(row["left"]), "right": int(row["right"]),
                    "width": int(row["width"]), "type": row["type"]})
truth = m.sim_true_breakpoints(P("sim"))
ev = m.eval_breakpoints(bps, truth, 1000)
found = sum(1 for x in ev if x["found"])
check(r.returncode == 0 and truth and found == len(truth),
      "breakpoint intervals: %d of the %d simulated inversion and translocation breakpoints found within 1 kb"
      % (found, len(truth)))
inv = [e for e in (l.rstrip("\n").split("\t") for l in open(P("sim", "events.tsv")) if not l.startswith("#"))
       if e[0] == "inversion"]
nested = all(any(b["on"] == "A" and b["seq"] == e[1] and b["type"] != "duplication" and abs(b["right"] - p) <= 1000
                 for b in bps) for e in inv for p in (int(e[2]), int(e[4]) + 1))
check(inv and nested and all(b["right"] - b["left"] - 1 >= -1000 or b["type"] == "duplication" for b in bps),
      "breakpoint intervals: each inversion (a block nested in a larger one) has its two breakpoints")

# ---------------------------------------------------------------- extraction: precision, status, flank anchors
pieces = [l.rstrip("\n").split("\t") for l in open(P("sim", "truth.tsv")) if not l.startswith("#")]
dups = [t for t in pieces if len(t) > 8 and t[8] == "duplicate"]
col = max((t for t in pieces if len(t) > 8 and t[8] == "collinear"), key=lambda t: int(t[6]) - int(t[5]))
mid = (int(col[5]) + int(col[6])) // 2
ok_dup = 0
for t in dups[:3]:
    r = run("extract", "-o", "r2", "--all-alignments", "--region", "A:%s:%s-%s" % (t[4], t[5], t[6]))
    rows = [l.split("\t") for l in r.stdout.splitlines() if l and not l.startswith("#")]
    if any(x[6] == "main" and x[-2] == "ambiguous" for x in rows):
        ok_dup += 1
r = run("extract", "-o", "r2", "--region", "A:%s:%d-%d" % (col[4], mid - 10000, mid + 10000))
rows = [l.split("\t") for l in r.stdout.splitlines() if l and not l.startswith("#")]
main = [x for x in rows if x[6] == "main"]
check(dups and ok_dup == min(3, len(dups)) and main and main[0][-3:] == ["exact", "unique", "both"],
      "extract: a unique region exact and anchored on both sides; %d duplicated segments ambiguous with "
      "--all-alignments" % ok_dup)

# ---------------------------------------------------------------- benchmark
r = run("bench", "-o", "bench", "--simulate", "size=1M,duplications=2,seed=3", "--engines", "mummer", "-t", "1,2",
        "--repeats", "2")
met = tsv(P("bench", "metrics.tsv")) if os.path.isfile(P("bench", "metrics.tsv")) else []
mani = tsv(P("bench", "manifest.tsv")) if os.path.isfile(P("bench", "manifest.tsv")) else []
cons = open(P("bench", "consistency.tsv")).read() if os.path.isfile(P("bench", "consistency.tsv")) else ""
acc = [x for x in met if x["precision_1to1"] not in ("", "-")]
check(r.returncode == 0 and len(met) == 4 and len(mani) == 4 and all(x["exit"] == "0" for x in met) and len(acc) >= 2 and
      all(float(x["precision_1to1"]) > 0.99 and float(x["recall_1to1"]) > 0.95 for x in acc) and
      all(x["ref_sha256"] and x["qry_sha256"] for x in mani) and os.path.isfile(P("bench", "summary.tsv")) and
      "\tno\t" not in cons,
      "mumsyn bench: 2 configurations x 2 repeats, manifest with checksums, metrics, accuracy (1-to-1 precision %s), "
      "outputs compared" % (acc[0]["precision_1to1"] if acc else "?"))

# ---------------------------------------------------------------- divergence loci (two alignment methods)
feat = subprocess.run([os.path.join(B, "nucmer"), "--features"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                      universal_newlines=True).stdout
if "minimap2" in feat.split("engines:")[-1].split("\n")[0]:
    r = run("run", "-o", "two", "--aligner", "mummer,minimap2", "-t", TH, "--formats", "svg", "A=" + A, "B=" + Bf)
    loci = tsv(P("two", "diff", "diff_loci.tsv")) if os.path.isfile(P("two", "diff", "diff_loci.tsv")) else []
    rep = open(P("two", "diff", "report.html")).read() if os.path.isfile(P("two", "diff", "report.html")) else ""
    svgs = os.listdir(P("two", "diff", "loci")) if os.path.isdir(P("two", "diff", "loci")) else []
    kinds = set(x["class"] for x in loci)
    check(r.returncode == 0 and loci and kinds <= {"consistent", "partial", "endpoint", "strand", "copy", "approx"} and
          "分歧位点" in rep and len(svgs) >= 2 and all(x["mummer_precision"] == "exact" for x in loci),
          "mumsyn diff: %d divergence loci (%s), small plots of the same window for each method"
          % (len(loci), ", ".join(sorted(kinds))))
else:
    print("  (no minimap2: divergence loci not tested)")

print("all checks passed" if not fails else "%d check(s) failed" % fails)
sys.exit(1 if fails else 0)
