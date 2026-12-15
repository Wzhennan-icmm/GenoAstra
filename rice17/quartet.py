#!/usr/bin/env python3
"""Count quartet 2:2 patterns in archived 17-tip alignments. Standard library only."""
import argparse
import csv
import hashlib
import json
import math
import random
import re
import sys
from collections import Counter
from itertools import product
from pathlib import Path

GROUPS = (("Osat", "Oruf", "CW09", "Oniv"), ("Obar", "NH281", "Ogla", "NH271"),
          ("Oglu", "W97"), ("Olon", "Omer"))
NAMES = sum(GROUPS, ())
Q = list(product(*GROUPS))
INDEX = [tuple(map(NAMES.index, q)) for q in Q]
FIELDS = ("A", "B", "C", "gap", "ambiguous", "uninformative")
MODES = list(product(("individual", "species"), ("both", "Olon", "Omer")))


def weight(q, scheme, outer):
    if outer != "both" and q[-1] != outer:
        return 0
    # Multiplicity differs only for Asian species. O. rufipogon has two accessions.
    return 2 if scheme == "species" and q[0] in ("Osat", "Oniv") else 1


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read(src):
    fa, parts = src / "17/concat.aln.fa", src / "partitions.nex"
    seq = {}
    for rec in fa.read_text().strip().split(">")[1:]:
        header, *lines = rec.splitlines()
        name = header.split()[0]
        if name in seq:
            raise ValueError("Duplicate tip " + name)
        seq[name] = "".join(lines).upper()
    if set(seq) != set(NAMES) | {"Lper", "Omey", "Opun", "Oaus", "Obra"}:
        raise ValueError("Expected the 17 original labels")
    spans = {}
    cursor = 0
    text = parts.read_text()
    for k, start, end in re.findall(r"charset\s+(\w+)\s*=\s*(\d+)\s*-\s*(\d+)\s*;", text, re.I):
        a, b = int(start)-1, int(end)
        if k in spans or a != cursor or b <= a:
            raise ValueError("Duplicate or noncontiguous partition " + k)
        spans[k] = (a, b)
        cursor = b
    if (not spans or len(spans) != len(re.findall(r"\bcharset\b", text, re.I))
            or set(map(len, seq.values())) != {cursor}):
        raise ValueError("Partitions do not span the entire alignment")
    meta = {}
    paths = [fa, parts]
    for filename, keys in (("windows.tsv", ("refseq", "ref_lo", "ref_hi")),
                           ("membership.tsv", ("chrom", "start", "end"))):
        if (src / filename).is_file():
            paths.append(src / filename)
            with paths[-1].open(encoding="utf-8-sig") as f:
                meta = {r["locus"]: tuple(r[x] for x in keys)
                        for r in csv.DictReader(f, delimiter="\t") if r["locus"] in spans}
            if set(meta) != set(spans):
                raise ValueError("Missing genomic coordinates")
            break
    return seq, spans, meta, {str(p.relative_to(src)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def pattern(a, f, s, o):
    bases = a + f + s + o
    if "-" in bases:
        return 3
    if any(x not in "ACGT" for x in bases):
        return 4
    if a == o and f == s and a != f:
        return 0
    if a == f and s == o and a != s:
        return 1
    if a == s and f == o and a != f:
        return 2
    return 5


def winner(v):
    best = max(v)
    return "none" if best == 0 else "tie" if v.count(best) > 1 else "ABC"[v.index(best)]


def counts(seq, a, b, locus, chrom, lo, hi, sites):
    matrix = [[0]*6 for _ in Q]
    diagnostics = Counter()
    columns = list(zip(*(seq[t][a:b] for t in NAMES)))
    cols = Counter(columns)
    informative = {}
    for col, mult in cols.items():
        if "-" in col:
            diagnostics["gap_columns"] += mult
        support = [0, 0, 0]
        for row, (i, j, k, h) in zip(matrix, INDEX):
            p = pattern(col[i], col[j], col[k], col[h])
            row[p] += mult
            if p < 3:
                support[p] += 1
        if sum(support):
            informative[col] = support
            diagnostics["informative_columns"] += mult
        if support.count(0) < 2:
            diagnostics["mixed_columns"] += mult
    ref = int(lo)-1 if lo != "." else 0
    for j, col in enumerate(columns, 1):
        ref += col[0] != "-"
        if col in informative:
            sites.append(dict(locus=locus, chrom=chrom, aln_pos=a+j, local_pos=j,
                              ref_pos=ref if lo != "." and col[0] != "-" else ".",
                              **dict(zip("ABC", informative[col])), **dict(zip(NAMES, col))))
    if hi != "." and ref != int(hi):
        raise ValueError("Inconsistent reference interval " + locus)
    if not all(sum(row) == b-a for row in matrix):
        raise ArithmeticError("Nonexhaustive site classes")
    return matrix, {k: diagnostics[k] for k in ("gap_columns", "informative_columns", "mixed_columns")}


def bootstrap(data, reps, seed):
    # Reinitialize with the same seed for every comparison, pairing window draws.
    rng = random.Random(seed)
    n = len(data)
    draws = [[], [], []]
    wins = Counter()
    for _ in range(reps):
        scores = [sum(v) for v in zip(*rng.choices(data, k=n))]
        wins[winner(scores)] += 1
        if sum(scores):
            for vals, score in zip(draws, scores):
                vals.append(score / sum(scores))
    row = {"replicates": reps, **{"win_"+t: wins[t] for t in ("A", "B", "C", "tie", "none")}}
    for t, vals in zip("ABC", draws):
        vals.sort()
        for tag, p in (("lo", .025), ("hi", .975)):
            row[f"{t}_{tag}"] = round(vals[math.ceil(p*len(vals))-1], 6) if vals else "NA"
    return row


def analyze(src, dest, reps, seed):
    seq, spans, meta, hashes = read(src)
    dest.mkdir(parents=True, exist_ok=True)
    weights = {mode: [weight(q, *mode) for q in Q] for mode in MODES}
    raw, windows, summary, boot, unique, sites_out = [], [], [], [], [], []
    samples = {mode: [] for mode in MODES}
    for locus, (a, b) in spans.items():
        chrom, lo, hi = meta.get(locus, (".", ".", "."))
        info = dict(locus=locus, chrom=chrom, ref_start=lo, ref_end=hi,
                    aln_start=a+1, aln_end=b, length=b-a)
        matrix, cols = counts(seq, a, b, locus, chrom, lo, hi, sites_out)
        for q, row in zip(Q, matrix):
            raw.append(dict(locus=locus, asia=q[0], africa=q[1], south_america=q[2], outer=q[3],
                            **dict(zip(FIELDS, row)), winner=winner(row[:3])))
        for mode, ws in weights.items():
            vals = [sum(w*x for w, x in zip(ws, v)) for v in zip(*matrix)]
            samples[mode].append(vals)
            windows.append(dict(**info, scheme=mode[0], outer=mode[1],
                                **{k: round(x/sum(ws), 8) for k, x in zip(FIELDS, vals)},
                                winner=winner(vals[:3])))
        # Unique physical column counts refer to the union of all 64 quartets.
        info.update(cols)
        unique.append(info)
    for mode, vals in samples.items():
        scale = sum(weights[mode])
        totals = [sum(v) for v in zip(*vals)]
        sites = [v[:3] for v in vals]
        calls = [winner(v) for v in sites]
        votes = [[int(x == t) for t in "ABC"] for x in calls]
        row = dict(scheme=mode[0], outer=mode[1], quartets=sum(w>0 for w in weights[mode]),
                   windows=len(vals), length=sum(totals)//scale,
                   **{k: round(x/scale, 8) for k, x in zip(FIELDS, totals)},
                   site_winner=winner(totals[:3]),
                   **{"windows_"+t: calls.count(t) for t in ("A", "B", "C", "tie", "none")},
                   vote_winner=winner([calls.count(t) for t in "ABC"]))
        for t, x in zip("ABC", totals):
            row[f"fraction_{t}"] = round(x / sum(totals[:3]), 6) if sum(totals[:3]) else "NA"
        summary.append(row)
        for kind, data in (("sites", sites), ("votes", votes)):
            boot.append(dict(scheme=mode[0], outer=mode[1], metric=kind, **bootstrap(data, reps, seed)))
        if mode[1] == "both":
            print(src.name, row, flush=True)
    for name, rows in (("summary", summary), ("windows", windows), ("raw", raw),
                       ("columns", unique), ("bootstrap", boot)):
        write(dest / (name+".tsv"), rows)
    if sites_out:
        write(dest / "sites.tsv", sites_out)
    settings = dict(input_sha256=hashes, seed=seed, replicates=reps,
                    python=sys.version.split()[0], groups=GROUPS, argv=sys.argv[1:])
    (dest / "parameters.json").write_text(json.dumps(settings, indent=2)+"\n", encoding="utf-8")
    (dest / "README.md").write_text(NOTES, encoding="utf-8")


NOTES = """# 四元组简约信息位点

由 17 份组装比对中选取 12 份。按亚洲、非洲、南美和外侧各取一个，组成 4×4×2×2 个四元组。
仅当四条序列同列为两种标准碱基且各出现两次时计分。A 表示非洲与南美配对，B 表示亚洲与非洲配对，C 表示亚洲与南美配对。
gap 表示至少一个缺口，ambiguous 表示无缺口但有非 ACGT 字符，uninformative 表示四个碱基均明确但没有形成二二分组。六类互斥且覆盖每一列。

* raw.tsv 每个窗口及四元组一行。asia、africa、south_america、outer 是样本名。六类均为原始位点数。64 个组合共享序列和列，不能作为独立重复。
* columns.tsv 每个窗口一行。length 为比对列数，gap_columns 为 12 份中任一缺口的列数，informative_columns 为任一四元组有二二分组的列数，mixed_columns 为出现多种分组的列数。这些是实际列数，缺口列与有信息列可重叠。chrom、ref_start 和 ref_end 指 Osat 的区间，aln_start 和 aln_end 指拼接比对区间，均从 1 起且含两端。
* sites.tsv 每个有信息的比对列一行。aln_pos、local_pos 和 ref_pos 分别为全局比对列、窗口内比对列和 Osat 染色体坐标，均从 1 起。参考行缺口或缺少参考区间时 ref_pos 记作点号。A、B、C 为 64 个组合中各分组的原始计数，随后列出 12 份的碱基。
* windows.tsv 每个窗口每种加权和外侧选择一行。scheme 为 individual 时每组合等权。species 时每组内先等权取物种，再在物种内等权取个体。亚洲 Osat 和 Oniv 各占 1/3，Oruf 和 CW09 各占 1/6。非洲 Obar 与 NH281 同种，Ogla 与 NH271 同种，各个体占 1/4。南美 Oglu 与 W97 同种，各占 1/2。outer 为 both 时 Olon 与 Omer 各占 1/2，单列外侧时固定该外侧。六类值为每四元组的加权平均列数，每窗口加和等于 length，缺失时不重新分权。winner 取 A、B、C 的唯一最高分，非零并列为 tie，全零为 none。以整数权重判定并列，输出值四舍五入。
* summary.tsv 汇总各窗口。site_winner 按加权位点总数判定，fraction 为 A、B、C 各自在三类总分中的比例。windows_ 各列统计窗口票，每个有唯一最高分的窗口投一票，vote_winner 比较三类票数。并列和无信息窗口单列，均不投票。
* bootstrap.tsv 每次有放回抽取与原数据等量的完整窗口，沿用同一组抽样索引比较方案。sites 按位点总分，votes 按窗口票数。win_ 为各结果出现次数。lo 和 hi 为相应分数占三类总和比例的 2.5% 和 97.5% 经验分位数，分母为零的重复只记入 win_none。区间描述已筛选窗口间变异，可能受连锁影响，不能解读为物种树概率或 IQ-TREE 支持度。
* parameters.json 记录输入文件 SHA-256、抽样次数、种子、样本分组及命令行参数。
"""


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path, nargs="+")
    p.add_argument("--out", type=Path, default=Path("work/down/quartets"))
    p.add_argument("--seed", type=int, default=170037)
    p.add_argument("--reps", type=int, default=10000)
    args = p.parse_args()
    if args.reps < 1:
        p.error("--reps must be positive")
    for source in args.inputs:
        analyze(source, args.out/source.name, args.reps, args.seed)
