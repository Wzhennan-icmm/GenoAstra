#!/usr/bin/env python3
"""Paired A/B timing of nucmer builds or options, with the result checked against a CPU baseline.

Follows the acceptance protocol of the GPU21 test report (section 8):
  - correctness first: every run's delta file is reduced to a record signature (SHA-256 of each alignment record:
    reference and query ids and lengths, the 7 header fields and all the delta lines up to the closing 0; the
    digests sorted and hashed again, with the record count) and compared with the baseline; the write order and the
    header line with the input paths do not count. The byte digest of the file is reported too (gpu26 writes the
    query sequences in input order, so equal bytes are expected for any number of threads and GPUs);
  - fixed devices, CPU threads, CPU pinning (taskset), matching options and index (--load) for every variant;
  - warm-up runs first, then rounds whose order is rotated (A B / B A / ...) so that every variant runs as often
    first as last; each round's raw values are kept, with the ratio of each variant to the first one in that round;
  - the load average and the other processes on the GPUs (nvidia-smi) are recorded before each run;
  - --gpu-check and --profile runs are separate from the timed runs.

Example (two windows, the gpu21 kernel against v1, one GPU, CPU cores 24-31):
  gpu_ab_bench.py -o ab1 --ref X033.win.fa --qry X076.win.fa --qry X129.win.fa \\
      --variant v0="/opt/gpu26/nucmer --gpu --gpu-dp-kernel v0" \\
      --variant v1="/opt/gpu26/nucmer --gpu --gpu-dp-kernel v1" \\
      --common "-t 8 --gpu-devices 0 --gpu-stats" --pin 24-31 --rounds 4 --warmup 1 \\
      --baseline "/opt/gpu26/nucmer -t 32" --check --profile
Outputs in -o: rounds.tsv (every timed run), summary.tsv (per query and variant: runs, median, min, max, median
ratio to the first variant, rounds won), checks.tsv, report.txt; runs/ holds the logs (delta files are deleted
after their signature unless --keep).
"""

import argparse
import hashlib
import os
import re
import resource
import shlex
import shutil
import statistics
import subprocess
import sys
import time


def delta_signature(path):
    """(records, signature, byte digest) of a delta file"""
    digests = []
    with open(path, "rb") as f:
        data = f.read()
    byte_digest = hashlib.sha256(data).hexdigest()
    lines = data.decode("ascii", "replace").split("\n")
    i = 2                                   # paths line, NUCMER
    pair = None
    while i < len(lines):
        ln = lines[i]
        if ln.startswith(">"):
            pair = ln[1:].strip()
            i += 1
            continue
        f = ln.split()
        if len(f) == 7 and pair is not None:
            rec = [pair, " ".join(f)]
            i += 1
            while i < len(lines):
                rec.append(lines[i].strip())
                if lines[i].strip() == "0":
                    break
                i += 1
            digests.append(hashlib.sha256("\n".join(rec).encode()).hexdigest())
        i += 1
    digests.sort()
    sig = hashlib.sha256("\n".join(digests).encode()).hexdigest()
    return len(digests), sig, byte_digest


def gpu_processes():
    """other compute processes on the GPUs (nvidia-smi), as text; '' without nvidia-smi"""
    if not shutil.which("nvidia-smi"):
        return ""
    try:
        out = subprocess.run(["nvidia-smi", "--query-compute-apps=gpu_bus_id,pid,process_name,used_memory",
                              "--format=csv,noheader"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                             universal_newlines=True, timeout=30).stdout
    except (OSError, subprocess.SubprocessError):
        return "?"
    return ";".join(x.strip() for x in out.splitlines() if x.strip())


def gpu_stat_numbers(err_text):
    """key numbers of the GPU stats lines of nucmer --gpu-stats"""
    res = {}
    for key, pat in (("ondemand_gpu", r"alignments on GPU (\d+)"), ("precomputed", r"precomputed (\d+)"),
                     ("small_cpu", r"small on CPU (\d+)"), ("fallback", r"GPU fallback to CPU (\d+)"),
                     ("cells", r"GPU cells (\d+)"), ("launches", r"alignment kernel launches (\d+)"),
                     ("chunks_cpu", r"\((\d+) re-run on CPU\)"), ("check_failures", r"check failures (\d+)"),
                     ("router_cpu", r"routed to the CPU (\d+)")):
        m = re.search(pat, err_text)
        if m:
            res[key] = int(m.group(1))
    return res


def run_one(cmd, prefix, ref, qry, pin, log_path):
    """run nucmer -> dict of measures"""
    full = ([] if not pin else ["taskset", "-c", pin]) + cmd + ["-p", prefix, ref, qry]
    load1 = os.getloadavg()[0] if hasattr(os, "getloadavg") else float("nan")
    others = gpu_processes()
    t0 = time.monotonic()
    with open(log_path, "w") as lf:
        lf.write("# " + " ".join(shlex.quote(x) for x in full) + "\n")
        lf.flush()
        p = subprocess.Popen(full, stdout=lf, stderr=lf)
        _, status, ru = os.wait4(p.pid, 0)
    wall = time.monotonic() - t0
    rc = os.waitstatus_to_exitcode(status) if hasattr(os, "waitstatus_to_exitcode") else (status >> 8)
    with open(log_path) as lf:
        err = lf.read()
    res = {"wall_s": wall, "user_s": ru.ru_utime, "sys_s": ru.ru_stime, "max_rss_mb": ru.ru_maxrss / 1024.0,
           "exit": rc, "load1": load1, "other_gpu_processes": others}
    res.update(gpu_stat_numbers(err))
    delta = prefix + ".delta"
    if rc == 0 and os.path.isfile(delta):
        res["records"], res["signature"], res["bytes_sha256"] = delta_signature(delta)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-o", "--out", required=True, help="output directory")
    ap.add_argument("--ref", required=True, help="reference FASTA")
    ap.add_argument("--qry", action="append", required=True, help="query FASTA (repeat for several)")
    ap.add_argument("--variant", action="append", required=True,
                    help="NAME=\"COMMAND\" (nucmer and its options); the first variant is the reference of the ratios")
    ap.add_argument("--common", default="", help="options added to every variant (threads, devices, --load ...)")
    ap.add_argument("--pin", help="CPU list for taskset -c, the same for every run")
    ap.add_argument("--rounds", type=int, default=4, help="timed rounds (default 4)")
    ap.add_argument("--warmup", type=int, default=1, help="warm-up runs of each variant (default 1)")
    ap.add_argument("--baseline", help="command of the baseline run (e.g. \"nucmer -t 32\", CPU), run once per query")
    ap.add_argument("--baseline-signature", action="append", default=[],
                    help="QUERY_FILE=RECORDS:SIGNATURE of a baseline computed before (instead of --baseline)")
    ap.add_argument("--check", action="store_true", help="also one --gpu-check run of each variant (not timed)")
    ap.add_argument("--profile", action="store_true", help="also one --profile run of each variant (not timed)")
    ap.add_argument("--keep", action="store_true", help="keep the delta files")
    args = ap.parse_args()

    variants = []
    for v in args.variant:
        name, _, cmd = v.partition("=")
        if not cmd:
            sys.exit("--variant: NAME=COMMAND, not '%s'" % v)
        variants.append((name.strip(), shlex.split(cmd) + shlex.split(args.common)))
    os.makedirs(os.path.join(args.out, "runs"), exist_ok=True)
    if args.pin and not shutil.which("taskset"):
        sys.exit("--pin needs taskset")

    def qname(q):
        return re.sub(r"\.(fa|fasta|fna)(\.gz)?$", "", os.path.basename(q))

    report = []

    def say(msg):
        print(msg, flush=True)
        report.append(msg)

    # Baselines
    base = {}
    for b in args.baseline_signature:
        q, _, v = b.partition("=")
        n, _, sig = v.partition(":")
        base[qname(q)] = (int(n), sig)
    if args.baseline:
        for q in args.qry:
            pre = os.path.join(args.out, "runs", "%s.baseline" % qname(q))
            r = run_one(shlex.split(args.baseline), pre, args.ref, q, args.pin, pre + ".log")
            if r["exit"] != 0 or "signature" not in r:
                sys.exit("baseline run failed for %s (see %s.log)" % (q, pre))
            base[qname(q)] = (r["records"], r["signature"])
            say("baseline %s: %d records, signature %s, %.1f s" % (qname(q), r["records"], r["signature"][:16],
                                                                      r["wall_s"]))
            if not args.keep:
                os.remove(pre + ".delta")

    cols = ["query", "variant", "round", "position", "wall_s", "user_s", "sys_s", "max_rss_mb", "exit", "records",
            "same_as_baseline", "signature", "bytes_sha256", "load1", "ondemand_gpu", "router_cpu", "precomputed",
            "small_cpu", "fallback", "chunks_cpu", "launches", "cells", "other_gpu_processes"]
    rows = []
    for q in args.qry:
        qn = qname(q)
        for w in range(args.warmup):
            for name, cmd in variants:
                pre = os.path.join(args.out, "runs", "%s.%s.warmup%d" % (qn, name, w + 1))
                r = run_one(cmd, pre, args.ref, q, args.pin, pre + ".log")
                say("warm-up %s %s: %.1f s, exit %d" % (qn, name, r["wall_s"], r["exit"]))
                if os.path.isfile(pre + ".delta") and not args.keep:
                    os.remove(pre + ".delta")
        nv = len(variants)
        for rnd in range(args.rounds):
            # rotate the order: A B, B A, A B, ... for two variants (each variant runs first as often as last);
            # a Latin square rotation for more
            order = [(rnd + k) % nv for k in range(nv)]
            for pos, vi in enumerate(order):
                name, cmd = variants[vi]
                pre = os.path.join(args.out, "runs", "%s.%s.r%d" % (qn, name, rnd + 1))
                r = run_one(cmd, pre, args.ref, q, args.pin, pre + ".log")
                same = ""
                if qn in base and "signature" in r:
                    same = "yes" if (r["records"], r["signature"]) == base[qn] else "NO"
                r.update({"query": qn, "variant": name, "round": rnd + 1, "position": pos + 1,
                          "same_as_baseline": same})
                rows.append(r)
                say("round %d %s %s: %.1f s, %s records, %s" % (rnd + 1, qn, name, r["wall_s"],
                                                                r.get("records", "?"),
                                                                {"yes": "same as baseline", "NO": "DIFFERENT FROM BASELINE",
                                                                 "": "no baseline"}[same]))
                if os.path.isfile(pre + ".delta") and not args.keep:
                    os.remove(pre + ".delta")
    with open(os.path.join(args.out, "rounds.tsv"), "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(("%.3f" % r[c]) if isinstance(r.get(c), float) else str(r.get(c, "")) for c in cols) + "\n")

    # Summary: medians, ranges, ratio to the first variant within each round
    with open(os.path.join(args.out, "summary.tsv"), "w") as f:
        f.write("query\tvariant\truns\tmedian_s\tmin_s\tmax_s\tmedian_ratio_to_%s\trounds_faster_than_%s\tall_same_as_baseline\n"
                % (variants[0][0], variants[0][0]))
        for q in args.qry:
            qn = qname(q)
            ref_by_round = {r["round"]: r["wall_s"] for r in rows if r["query"] == qn and r["variant"] == variants[0][0]}
            for name, _ in variants:
                rr = [r for r in rows if r["query"] == qn and r["variant"] == name]
                if not rr:
                    continue
                walls = [r["wall_s"] for r in rr]
                ratios = [r["wall_s"] / ref_by_round[r["round"]] for r in rr if ref_by_round.get(r["round"])]
                wins = sum(1 for r in rr if ref_by_round.get(r["round"]) and r["wall_s"] < ref_by_round[r["round"]])
                same = "yes" if all(r["same_as_baseline"] == "yes" for r in rr) else \
                    ("NO" if any(r["same_as_baseline"] == "NO" for r in rr) else "unknown")
                f.write("%s\t%s\t%d\t%.2f\t%.2f\t%.2f\t%.4f\t%d/%d\t%s\n" % (
                    qn, name, len(rr), statistics.median(walls), min(walls), max(walls),
                    statistics.median(ratios) if ratios else float("nan"), wins, len(rr), same))
                say("summary %s %s: median %.1f s (%.1f-%.1f), ratio to %s %.3f, faster in %d of %d rounds, "
                    "baseline: %s" % (qn, name, statistics.median(walls), min(walls), max(walls), variants[0][0],
                                      statistics.median(ratios) if ratios else float("nan"), wins, len(rr), same))

    # Separate --gpu-check and --profile runs
    checks = []
    for q in args.qry:
        qn = qname(q)
        for name, cmd in variants:
            for kind, extra in (("check", ["--gpu-check", "--gpu-stats"]), ("profile", None)):
                if (kind == "check" and not args.check) or (kind == "profile" and not args.profile):
                    continue
                pre = os.path.join(args.out, "runs", "%s.%s.%s" % (qn, name, kind))
                if extra is None:
                    extra = ["--profile", pre]
                r = run_one(cmd + extra, pre, args.ref, q, args.pin, pre + ".log")
                same = ""
                if qn in base and "signature" in r:
                    same = "yes" if (r["records"], r["signature"]) == base[qn] else "NO"
                checks.append((qn, name, kind, r.get("exit"), r.get("check_failures", ""), same, "%.1f" % r["wall_s"]))
                say("%s run %s %s: exit %s, check failures %s, baseline %s" % (kind, qn, name, r.get("exit"),
                                                                              r.get("check_failures", "-"), same or "?"))
                if os.path.isfile(pre + ".delta") and not args.keep:
                    os.remove(pre + ".delta")
    if checks:
        with open(os.path.join(args.out, "checks.tsv"), "w") as f:
            f.write("query\tvariant\tkind\texit\tcheck_failures\tsame_as_baseline\twall_s\n")
            for c in checks:
                f.write("\t".join(str(x) for x in c) + "\n")
    with open(os.path.join(args.out, "report.txt"), "w") as f:
        f.write("\n".join(report) + "\n")
    bad = any(r["same_as_baseline"] == "NO" or r["exit"] != 0 for r in rows) or \
        any(c[3] != 0 or c[5] == "NO" or (c[4] not in ("", 0)) for c in checks)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
