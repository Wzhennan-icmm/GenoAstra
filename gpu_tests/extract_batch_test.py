#!/usr/bin/env python3
"""Test of the batch extraction of syntenic regions: mumsyn extract --regions (BED, GFF3, GTF, lists of regions,
several --region), one FASTA file per region with its counterparts in the other genomes, the alignments of the
counterparts to each region (aligned/: every column checked against the delta files, directly and through a third
genome), by_genome/, regions.tsv, the options; then the same in the graphical interface (panel 批量提取: the
functions, the web API, the same files as the command).

    extract_batch_test.py BUILD_DIR GENOME_DIR WORK_DIR

GENOME_DIR: A.fa B.fa C.fa of gen_synteny_genomes.py multi (scale 0.2): A Chr1 60-140 kb is inverted in B b1 and
C c1a, A Chr2 after 160 kb is on b3 after 120 kb (translocation), A Chr4 is reverse complemented in b4 and c45, C
ctg_small1 is random. WORK_DIR: the results of extract_test.py (made here when missing): multi (nucmer --multi A B
C), pair (A vs C), imp (mumsyn import A:C, B:C; only C has its FASTA file).
"""
import filecmp
import importlib.machinery
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request
import zipfile

B, GDIR, W = [os.path.abspath(x) for x in sys.argv[1:4]]
fails = 0


def check(cond, what):
    global fails
    print(("ok   " if cond else "FAIL ") + what)
    if not cond:
        fails += 1


def run(argv, **kw):
    r = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, **kw)
    return r.returncode, r.stdout, r.stderr


def read_fasta(p):
    res, name, buf = {}, None, []
    with open(p) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    res[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        res[name] = "".join(buf)
    return res


def records(p):
    recs, cur = [], None
    with open(p) as f:
        for line in f:
            if line.startswith(">"):
                cur = [line[1:].rstrip("\n"), []]
                recs.append(cur)
            elif cur is not None:
                cur[1].append(line.strip())
    return [(h, "".join(s)) for h, s in recs]


COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def rc(s):
    return s.translate(COMP)[::-1]


HEAD = re.compile(r"^(?:([^|\s]+)\|)?(\S+?):(\d+)-(\d+)\(([+-])\)$")


def where(h):
    """(genome, seq, start, end, strand) of a header: GENOME|SEQ:S-E(STRAND) ... or GENOME SEQ:S-E(STRAND) ..."""
    t = h.split()
    m = HEAD.match(t[0])
    if m and m.group(1):
        return m.group(1), m.group(2), int(m.group(3)), int(m.group(4)), m.group(5)
    m = HEAD.match(t[1])
    return re.sub(r"_\d+$", "", t[0]), m.group(2), int(m.group(3)), int(m.group(4)), m.group(5)


def slices_ok(recs):
    """every record is the slice of its genome given by its header (reverse complement for -)"""
    good = bool(recs)
    for h, sq in recs:
        g, seq, s, e, st = where(h)
        ref = SEQS[g][seq][s - 1:e]
        good = good and sq == (rc(ref) if st == "-" else ref)
    return good


def tsv(p):
    return [l.rstrip("\n").split("\t") for l in open(p) if not l.startswith("#")]


os.makedirs(W, exist_ok=True)
FA = dict((g, os.path.join(GDIR, g + ".fa")) for g in "ABC")
SEQS = dict((g, read_fasta(p)) for g, p in FA.items())
nucmer, mumsyn = os.path.join(B, "nucmer"), os.path.join(B, "mumsyn")
loader = importlib.machinery.SourceFileLoader("M", mumsyn)
M = importlib.util.module_from_spec(importlib.util.spec_from_loader("M", loader))
loader.exec_module(M)

# ---------------------------------------------------------------- the results (as extract_test.py makes them)
multi, pair, imp = [os.path.join(W, x) for x in ("multi", "pair", "imp")]
if not os.path.isfile(os.path.join(multi, "mumsyn.json")):
    run([nucmer, "--multi", "-p", multi, "-t", "2", "A=" + FA["A"], "B=" + FA["B"], "C=" + FA["C"]])
os.makedirs(pair, exist_ok=True)
pre = os.path.join(pair, "A_vs_C")
if not os.path.isfile(pre + ".filter.delta"):
    run([nucmer, "-t", "2", "-p", pre, FA["A"], FA["C"]])
    with open(pre + ".filter.delta", "w") as f:
        subprocess.run([os.path.join(B, "delta-filter"), "-1", pre + ".delta"], stdout=f)
if not os.path.isfile(os.path.join(imp, "mumsyn.json")):
    for a in "AB":
        sam = os.path.join(W, "%s_vs_C.sam" % a)
        if not os.path.isfile(sam):
            run([nucmer, "-t", "2", "--sam-long", sam, FA[a], FA["C"]])
    run([mumsyn, "import", "-o", imp, "--genome", "C=" + FA["C"], "A:C=" + os.path.join(W, "A_vs_C.sam"),
         "B:C=" + os.path.join(W, "B_vs_C.sam")])
check(all(os.path.isfile(os.path.join(d, "mumsyn.json")) for d in (multi, imp)) and
      os.path.getsize(pre + ".filter.delta") > 1000, "results: nucmer --multi A B C, pair A vs C, import A:C B:C")
for d in (multi, pair, imp):
    shutil.rmtree(os.path.join(d, "extracted"), ignore_errors=True)
LENS = {"A": dict((k, len(v)) for k, v in SEQS["A"].items()), "B": dict((k, len(v)) for k, v in SEQS["B"].items()),
        "C": dict((k, len(v)) for k, v in SEQS["C"].items())}

# ---------------------------------------------------------------- the list of regions
P = lambda text, src="A", feats=("gene",): M.parse_region_lines(text.splitlines(), LENS.get, src, feats)
r = P("Chr1\t99\t200\tg1\t0\t-\nChr2 1000 1500\n")
check([(x["name"], x["seq"], x["start"], x["end"], x["strand"]) for x in r] ==
      [("g1", "Chr1", 100, 200, "-"), ("A_Chr2_1001-1500", "Chr2", 1001, 1500, "+")],
      "list: BED (0-based start, name, strand of column 6; tabs or spaces; default name)")
r = P("Chr1:1,000-2,000 my gene\nA:Chr2:2.5k-3k\nB:b1:100-200 inB\nChr1:500-600(-) x\nChr4\n")
check([(x["genome"], x["seq"], x["start"], x["end"], x["strand"], x["name"]) for x in r] ==
      [("A", "Chr1", 1000, 2000, "+", "my gene"), ("A", "Chr2", 2500, 3000, "+", "A_Chr2_2500-3000"),
       ("B", "b1", 100, 200, "+", "inB"), ("A", "Chr1", 500, 600, "-", "x"), ("A", "Chr4", 1, LENS["A"]["Chr4"], "+", "A_Chr4_1-%d" % LENS["A"]["Chr4"])],
      "list: SEQ:START-END NAME (1-based, k / M, commas), GENOME: of another genome, (-) strand, a whole sequence")
r = P(">A|Chr1:99950-120050(+) source coverage=99.0% region=inv1\nB|b1:10-20(-) main\n")
check([(x["genome"], x["seq"], x["start"], x["end"], x["strand"], x["name"]) for x in r] ==
      [("A", "Chr1", 99950, 120050, "+", "inv1"), ("B", "b1", 10, 20, "-", "B_b1_10-20")],
      "list: FASTA headers of mumsyn extract (with >, region= of a batch)")
r = P("# comment\ntrack name=x\nbrowser position chr1\nchrom\tstart\tend\tname\nChr3\t0\t10\ta\n\n")
check([(x["name"], x["start"], x["end"]) for x in r] == [("a", 1, 10)], "list: comments, track / browser lines, the header line of a table skipped")
r = P("Chr1:270000-999999 tail")
check((r[0]["start"], r[0]["end"]) == (270000, LENS["A"]["Chr1"]), "list: an end after the sequence end is clipped")
gff = ("##gff-version 3\nChr1\tx\tgene\t1001\t2000\t.\t+\t.\tID=gene%3B1;Name=G1\nChr1\tx\tmRNA\t1001\t2000\t.\t+\t.\tID=m1;Parent=gene%3B1\n"
       "Chr1\tx\texon\t1001\t1500\t.\t+\t.\tParent=m1\nChr3\tx\tgene\t5001\t6000\t.\t-\t.\tName=G2\n##FASTA\n>Chr1\nACGT\n")
r = P(gff)
check([(x["name"], x["seq"], x["start"], x["end"], x["strand"]) for x in r] ==
      [("gene;1", "Chr1", 1001, 2000, "+"), ("G2", "Chr3", 5001, 6000, "-")], "GFF3: the genes (1-based), named by ID (unescaped) or Name, strand, ##FASTA ends the list")
check([x["name"] for x in P(gff, feats=("mRNA",))] == ["m1"] and len(P(gff, feats=("all",))) == 4 and
      len(P(gff, feats=("gene", "exon"))) == 3, "GFF3: --feature mRNA, all, several types")
gtf = 'Chr2\tx\ttranscript\t11\t40\t.\t-\t.\tgene_id "G7"; transcript_id "T7";\nChr2\tx\texon\t11\t20\t.\t-\t.\tgene_id "G7";\n'
r = P(gtf, feats=("transcript",))
check([(x["name"], x["start"], x["end"], x["strand"]) for x in r] == [("G7", 11, 40, "-")], "GTF: named by gene_id")


def perr(text, src="A", feats=("gene",)):
    try:
        P(text, src, feats)
        return ""
    except ValueError as e:
        return str(e)


e = perr("Chr1:1-10\nchr9:1-5\nChr1:5-1x\n")
check(e.startswith("line 2: no sequence chr9 in A; line 3: ") and "sequences of A: Chr1, Chr2" in e, "list errors: line numbers, the sequences of the genome (%s)" % e)
check("outside of Chr3" in perr("Chr3:900000-900100") and "after the end of Chr3" in perr("Chr3\t900000\t900100"),
      "list error: a region after the end of the sequence")
check(perr("Chr1\t100\t100") == "line 1: empty interval", "list error: an empty BED interval")
check("--source GENOME" in perr("Chr1\t1\t100", None), "list error: BED without the genome of the regions")
check(perr("A:Chr1:1-100\nB:b2:5-9", None) == "", "list: regions with their genome need no --source")
e = perr("\n".join("x%d:1-2" % i for i in range(12)))
check("... 4 more lines" in e and e.count("line ") == 8, "list errors: the first 8 lines, then a count")
check(perr("Chr1\tx\tmRNA\t1\t9\t.\t+\t.\tID=a\nChr1\tx\texon\t1\t9\t.\t+\t.\tID=b\n") ==
      "no gene feature (types of the file: mRNA 1, exon 1)", "GFF without genes: the types of the file")
check(perr("# nothing\n") == "no region", "list error: no region")
check(M.batch_file_names(["a b", "a_b", "A_B", "x/y", "CON", "", "基因1", "..z"]) ==
      ["a_b", "a_b_2", "A_B_3", "x_y", "CON_", "region", "基因1", "z"],
      "file names: safe characters, unique ignoring case, Windows device names, letters of any script")

# ---------------------------------------------------------------- mumsyn extract --regions
bed = os.path.join(W, "regs.bed")
with open(bed, "w") as f:
    f.write("Chr1\t99999\t120000\tinv1\t0\t+\nChr2\t199999\t230000\ttransl\t0\t-\nChr4\t20000\t60000\tchr4rc\n"
            "Chr2\t139999\t170000\tbreakpoint\nChr3\t50000\t52000\tsmall\n")
with open(bed + "x", "w") as f:
    f.write("Chr1\t1\t100\nchrX\t1\t100\n")
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--regions", bed, "--source", "A", "--aligned", "--by-genome"])
D = os.path.join(multi, "extracted", "regs")
names = ["inv1", "transl", "chr4rc", "breakpoint", "small"]
check(rc_ == 0 and "5 regions, 15 sequences" in e and D in e, "--regions BED --source A: 5 regions, 15 sequences -> RUN/extracted/regs")
check(sorted(os.listdir(D)) == ["aligned", "by_genome", "fasta", "regions.tsv"] and
      sorted(os.listdir(os.path.join(D, "fasta"))) == sorted(n + ".fa" for n in names) and
      sorted(os.listdir(os.path.join(D, "aligned"))) == sorted(n + ".fa" for n in names) and
      sorted(os.listdir(os.path.join(D, "by_genome"))) == ["A.fa", "B.fa", "C.fa"], "files: fasta/NAME.fa, aligned/NAME.fa, by_genome/GENOME.fa, regions.tsv")
R = dict((n, records(os.path.join(D, "fasta", n + ".fa"))) for n in names)
check(all(slices_ok(R[n]) for n in names), "every sequence is the slice of its genome given by its header (reverse complement for -)")
check(all([where(h)[0] for h, _ in R[n]] == ["A", "B", "C"] and R[n][0][0].split()[1] == "source" and
          all(h.endswith(" region=" + n) for h, _ in R[n]) for n in names), "each file: the region first, then B and C; region=NAME in the headers")
loc = lambda n, g: next(where(h) for h, _ in R[n] if where(h)[0] == g)
check(loc("inv1", "B")[1:2] + loc("inv1", "B")[4:] == ("b1", "-") and loc("inv1", "C")[1:2] + loc("inv1", "C")[4:] == ("c1a", "-") and
      abs(loc("inv1", "B")[2] - 80000) < 1500, "inversion: A Chr1 100-120 kb on the other strand of B b1 and C c1a")
check(loc("chr4rc", "B")[1] == "b4" and loc("chr4rc", "C")[1] == "c45" and loc("transl", "B")[1] == "b3" and
      abs(loc("transl", "B")[2] - 160030) < 2500, "Chr4 on b4 and c45, the translocated part of Chr2 on b3")
fa1 = os.path.join(W, "one.fa")
run([mumsyn, "extract", "-o", multi, "--region", "A:Chr1:100000-120000", "--fasta", fa1])
one = records(fa1)
check([(h + " region=inv1", s) for h, s in one] == R["inv1"], "the same records as mumsyn extract --region ... --fasta")
run([mumsyn, "extract", "-o", multi, "--region", "A:Chr2:200000-230000", "--fasta", fa1])
plus = records(fa1)
check([where(h)[:4] for h, _ in plus] == [where(h)[:4] for h, _ in R["transl"]] and
      all(s == rc(p) for (_, s), (_, p) in zip(R["transl"], plus)) and R["transl"][0][0].startswith("A|Chr2:200000-230000(-)"),
      "BED strand -: the region and its counterparts reverse complemented (the orientation of the feature)")
T = tsv(os.path.join(D, "regions.tsv"))
check(len(T) == 15 and [t[7] for t in T[:3]] == ["source", "main", "main"] and
      all(t[11] == h.split()[0] for t, (h, _) in zip([t for t in T if t[0] == "inv1"], R["inv1"])),
      "regions.tsv: region, genome, positions, role, coverage, identity, the FASTA name")
bp = [t for t in T if t[0] == "breakpoint" and t[1] == "B"][0]
check(bp[2] == "b2" and 60 < float(bp[8]) < 75, "region across the translocation breakpoint: main counterpart b2, %s%% covered" % bp[8])
Bg = records(os.path.join(D, "by_genome", "B.fa"))
check(len(Bg) == 5 and all(Bg[i] == R[n][1] for i, n in enumerate(names)), "by_genome/B.fa: the counterparts in B of every region, as in the region files")
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--regions", bed, "--source", "A"])
check(rc_ == 0 and os.path.isdir(D + "_2") and not os.path.exists(os.path.join(D + "_2", "aligned")),
      "a second run: RUN/extracted/regs_2 (nothing replaced); no aligned/ without --aligned")


# ---------------------------------------------------------------- the alignments, column by column
def delta_pairs(path, invert=False):
    """{(seq, pos): set((seq, pos))} of the aligned columns (match or mismatch) of a delta file, from its
    reference to its query (invert: from the query), read from the delta integers"""
    res, cur, ds = {}, None, []
    with open(path) as f:
        f.readline()
        f.readline()
        for line in f:
            if line.startswith(">"):
                p = line[1:].split()
                r_, q_ = p[0], p[1]
                continue
            t = line.split()
            if len(t) == 7:
                cur, ds = (r_, q_) + tuple(int(x) for x in t[:4]), []
            elif len(t) == 1 and cur:
                d = int(t[0])
                if d:
                    ds.append(d)
                    continue
                rn, qn, s1, e1, s2, e2 = cur
                cur, step, rp, qp = None, -1 if s2 > e2 else 1, s1, s2
                cols = []
                for d in ds:
                    for _ in range(abs(d) - 1):
                        cols.append((rp, qp))
                        rp += 1
                        qp += step
                    if d > 0:
                        rp += 1
                    else:
                        qp += step
                while rp <= e1:
                    cols.append((rp, qp))
                    rp += 1
                    qp += step
                for x, y in cols:
                    a, b = ((qn, y), (rn, x)) if invert else ((rn, x), (qn, y))
                    res.setdefault(a, set()).add(b)
    return res


def compose(m1, m2):
    res = {}
    for a, bs in m1.items():
        for b in bs:
            for c in m2.get(b, ()):
                res.setdefault(a, set()).add(c)
    return res


def check_alignment(path, maps, what, min_idy):
    """rows of equal length; the source row = the source sequence; each row = the slice of its genome; every column
    with a base in the source and in a row: an aligned pair of maps[genome] (source position -> position); nearly
    every aligned pair of the window present; identity of the columns"""
    A = records(path)
    good = len(set(len(s) for _, s in A)) == 1
    g0, s0, w0, w1, st0 = where(A[0][0])
    src = SEQS[g0][s0][w0 - 1:w1]
    good = good and A[0][1].replace("-", "") == (rc(src) if st0 == "-" else src)
    info = []
    for h, row in A[1:]:
        g, seq, lo, hi, st = where(h)
        ref = SEQS[g][seq][lo - 1:hi]
        good = good and row.replace("-", "") == (rc(ref) if st == "-" else ref)
        m = maps[g]
        p = (w1 + 1 if st0 == "-" else w0 - 1)
        t = (hi + 1 if st == "-" else lo - 1)
        bad = both = same = 0
        for a, b in zip(A[0][1], row):
            if a != "-":
                p += -1 if st0 == "-" else 1
            if b != "-":
                t += -1 if st == "-" else 1
            if a != "-" and b != "-":
                both += 1
                same += a.upper() == b.upper()
                if (seq, t) not in m.get((s0, p), ()):
                    bad += 1
        want = sum(1 for x in range(w0, w1 + 1) for y in m.get((s0, x), ()) if y[0] == seq and lo <= y[1] <= hi)
        idy = 100.0 * same / max(1, both)
        info.append("%s %d cols, %.1f%%" % (g, both, idy))
        good = good and bad == 0 and both >= 0.995 * want and idy > min_idy
    check(good, what + " (%s)" % "; ".join(info))
    return A


AB = delta_pairs(os.path.join(multi, "pairs", "A__B.filter.delta"))
AC = delta_pairs(os.path.join(multi, "pairs", "A__C.filter.delta"))
MAPS = {"B": AB, "C": AC}
for n in names:
    A = check_alignment(os.path.join(D, "aligned", n + ".fa"), MAPS, "aligned/%s.fa: every column an aligned pair of the delta files" % n, 93)
check([h.split()[0] for h, _ in A] == ["A", "B", "C"] and "aligned=" in A[1][0], "aligned: rows named by genome, positions and aligned %% in the description")
AL = dict((n, records(os.path.join(D, "aligned", n + ".fa"))) for n in names)
check(any("-" in AL[n][0][1] for n in names), "aligned: bases a genome has in more are inserted columns (gaps in the region's row)")
p2 = os.path.join(W, "plus.bed")
with open(p2, "w") as f:
    f.write("Chr2\t199999\t230000\ttransl\t0\t+\n")
run([mumsyn, "extract", "-o", multi, "--regions", p2, "--source", "A", "--aligned", "--dest", os.path.join(W, "plus")])
AP = records(os.path.join(W, "plus", "aligned", "transl.fa"))
check(len(AP) == 3 and all(a[1] == rc(b[1]) for a, b in zip(AL["transl"], AP)), "aligned, strand -: the reverse complement of the alignment of the + region")
# through a third genome: imported A:C and B:C, B reached from A through C
CB = delta_pairs(os.path.join(imp, "pairs", "B__C.filter.delta"), invert=True)
IA = delta_pairs(os.path.join(imp, "pairs", "A__C.filter.delta"))
rc_, o, e = run([mumsyn, "extract", "-o", imp, "--regions", bed, "--source", "A", "--aligned", "--genome", "A=" + FA["A"],
                 "--genome", "B=" + FA["B"], "--dest", os.path.join(W, "via")])
check(rc_ == 0 and [t[10] for t in tsv(os.path.join(W, "via", "regions.tsv")) if t[1] == "B"] == ["C"] * 5,
      "import A:C B:C: B reached through C for every region")
for n in ("inv1", "transl"):
    check_alignment(os.path.join(W, "via", "aligned", n + ".fa"), {"C": IA, "B": compose(IA, CB)},
                    "through C: aligned/%s.fa, the columns of B = the alignments A-C then C-B" % n, 93)
check(slices_ok(records(os.path.join(W, "via", "fasta", "inv1.fa"))), "through C: the sequences of B")
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--region", "A:Chr3:50001-52000", "--aligned", "--flank", "500",
                 "--dest", os.path.join(W, "flank")])
FL = records(os.path.join(W, "flank", "fasta", "A_Chr3_50001-52000.fa"))
check_alignment(os.path.join(W, "flank", "aligned", "A_Chr3_50001-52000.fa"), MAPS, "--flank 500: the alignment of the extended window", 93)
check(where(FL[0][0])[2:4] == (49501, 52500) and slices_ok(FL), "--flank 500: the sequences 500 bp longer on both sides")

# ---------------------------------------------------------------- options
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--region", "A:Chr2:140000-170000", "--all-hits", "--genome-ids",
                 "--dest", os.path.join(W, "ids")])
I = records(os.path.join(W, "ids", "fasta", "A_Chr2_140000-170000.fa"))
check([h.split()[0] for h, _ in I] == ["A", "B", "B_2", "C", "C_2"] and slices_ok(I) and " other " in I[2][0],
      "--genome-ids --all-hits: names A, B, B_2 (other counterpart), C, C_2; positions in the description")
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--regions", bed, "--source", "A", "--min-coverage", "80", "--dest", os.path.join(W, "cov")])
T = tsv(os.path.join(W, "cov", "regions.tsv"))
check([t[7] for t in T if t[0] == "breakpoint"] == ["source", "none", "none"] and
      len(records(os.path.join(W, "cov", "fasta", "breakpoint.fa"))) == 1 and "no counterpart: B in 1 region, C in 1 region" in e,
      "--min-coverage 80: the counterparts covering 67%% are left out (none in regions.tsv, reported)")
rc_, o, e = run([mumsyn, "extract", "-o", imp, "--region", "A:Chr2:140000-170000", "--min-coverage", "80",
                 "--genome", "A=" + FA["A"], "--genome", "B=" + FA["B"], "--dest", os.path.join(W, "cas")])
T = tsv(os.path.join(W, "cas", "regions.tsv"))
check(rc_ == 0 and sorted((t[1], t[7]) for t in T) == [("A", "source"), ("B", "none"), ("C", "none")],
      "--min-coverage: B, reached through the dropped counterpart of C, is left out too")
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--regions", bed, "--source", "A", "--no-orient", "--dest", os.path.join(W, "noor")])
N = records(os.path.join(W, "noor", "fasta", "inv1.fa"))
check(all("(+)" in h for h, _ in N) and slices_ok(N), "--no-orient: the sequences as they are in their genome")
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--region", "A:Chr1:100000-120000", "--region", "C:ctg_small1:1000-3000",
                 "--dest", os.path.join(W, "two"), "--json"])
J = json.loads(o) if rc_ == 0 else {}
T = tsv(os.path.join(W, "two", "regions.tsv"))
check(rc_ == 0 and J.get("regions") == 2 and J.get("source") == ["A", "C"] and J["found"] == {"A": 1, "B": 1, "C": 2} and
      [t[7] for t in T if t[0] == "C_ctg_small1_1000-3000"] == ["source", "none", "none"] and "no counterpart: A in 1 region, B in 1 region" in e,
      "several --region of two genomes, --json: a random contig has no counterpart")
gffp = os.path.join(W, "genes.gff3")
with open(gffp, "w") as f:
    f.write("##gff-version 3\nChr1\tt\tgene\t100001\t120000\t.\t+\t.\tID=geneInv\nChr1\tt\tmRNA\t100001\t120000\t.\t+\t.\tID=m\n"
            "Chr3\tt\tgene\t50001\t52000\t.\t-\t.\tID=geneM\n")
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--regions", gffp, "--source", "A"])
G = os.path.join(multi, "extracted", "genes")
gm = records(os.path.join(G, "fasta", "geneM.fa"))
check(rc_ == 0 and sorted(os.listdir(os.path.join(G, "fasta"))) == ["geneInv.fa", "geneM.fa"] and slices_ok(gm) and
      gm[0][1] == rc(SEQS["A"]["Chr3"][50000:52000]), "GFF3: one file per gene (named by ID), a gene on - in its orientation")
rc_, o, e = run([mumsyn, "extract", "-o", multi, "--regions", gffp, "--source", "A", "--feature", "mRNA", "--dest", os.path.join(W, "mrna")])
check(rc_ == 0 and os.listdir(os.path.join(W, "mrna", "fasta")) == ["m.fa"], "--feature mRNA")
for enc, bom in (("utf-8", "\ufeff"), ("gb18030", "")):
    p = os.path.join(W, "cn_%s.txt" % enc)
    with open(p, "w", encoding=enc, newline="\r\n") as f:
        f.write(bom + "Chr1:100,000-120,000 倒位区\nChr3:50001-52000 小片段\n")
    shutil.rmtree(os.path.join(W, "cn"), ignore_errors=True)
    rc_, o, e = run([mumsyn, "extract", "-o", multi, "--regions", p, "--source", "A", "--dest", os.path.join(W, "cn")])
    got = sorted(os.listdir(os.path.join(W, "cn", "fasta"))) if rc_ == 0 else e
    check(got == ["倒位区.fa", "小片段.fa"] and "region=倒位区" in open(os.path.join(W, "cn", "fasta", "倒位区.fa"), encoding="utf-8").readline(),
          "a list written on Windows (%s%s, CR LF): Chinese names read, kept in the file names (%s)" % (enc, " with BOM" if bom else "", got))
for args, msg, what in ((["--regions", bed], "--source GENOME", "BED without --source"),
                        (["--regions", bed, "--source", "Z"], "--source: no genome Z", "unknown --source"),
                        (["--regions", bed, "--source", "A", "--fasta", fa1], "--fasta: a single region", "--fasta with --regions"),
                        (["--regions", bed, "--source", "A", "--block", "A:B:1"], "--block: one synteny block", "--block with --regions"),
                        (["--region", "A:Chr1:1-10", "--region", "A:chr9:1-5"], "--region A:chr9:1-5: no sequence chr9 in A", "a bad --region named"),
                        (["--regions", bed + "x", "--source", "A"], "line 2: no sequence chrX in A", "a bad line of the file: its line number"),
                        (["--regions", os.path.join(W, "nope.bed"), "--source", "A"], "--regions:", "missing file"),
                        (["--aligned"], "--regions FILE or --region", "nothing to extract")):
    rc_, o, e = run([mumsyn, "extract", "-o", multi] + args)
    check(rc_ == 1 and msg in e, "error: %s (%s)" % (what, e.strip()[-90:]))
rc_, o, e = run([mumsyn, "extract", "-o", imp, "--region", "C:c1a:80021-100002", "--dest", os.path.join(W, "nofa")])
check(rc_ == 1 and "no FASTA file for A, B" in e and not os.path.exists(os.path.join(W, "nofa")),
      "imported result: the FASTA files of the genomes with counterparts are asked for, nothing written")
rc_, o, e = run([mumsyn, "extract", "-o", imp, "--regions", bed, "--source", "A", "--dest", os.path.join(W, "nofa")])
check(rc_ == 1 and "no FASTA file for A, B" in e, "imported result: also the genome of the regions")

# ---------------------------------------------------------------- the interface: functions
loader = importlib.machinery.SourceFileLoader("G", os.path.join(B, "mumsyn-gui"))
GU = importlib.util.module_from_spec(importlib.util.spec_from_loader("G", loader))
loader.exec_module(GU)


class Env(object):
    tools = {"mumsyn": mumsyn}


class AppStub(object):
    pass


app = AppStub()
app.env = Env()
app.seqs = GU.SeqIndex(os.path.join(W, "state_b"))
S = GU.Synteny(app)
JM = {"id": "m1", "key": "k1", "kind": "multi", "status": "done", "outdir": multi, "name": "multi", "title": "A B C",
      "steps": [], "inputs": []}
JP = {"id": "p1", "key": "k2", "kind": "pair", "status": "done", "outdir": pair, "name": "A_vs_C", "title": "A vs C",
      "steps": [{"argv": [nucmer, "-t", "2", "-p", pre, FA["A"], FA["C"]], "label": "比对（nucmer）"}], "inputs": []}
JI = {"id": "i1", "key": "k3", "kind": "import", "status": "done", "outdir": imp, "name": "imp", "title": "import",
      "steps": [], "inputs": []}


def wait(j, t=120):
    t0 = time.time()
    while S.batch_status(j)["running"] and time.time() - t0 < t:
        time.sleep(0.05)
    return S.batch_status(j)


check(S.batch_status(JM) == {"running": False, "result": None, "error": None}, "interface: no batch yet")
st = S.batch(JM, {"genome": "A", "file": bed, "aligned": True, "by_genome": True})
check(st["running"] and st["regions"] == 5 and st["rel"] == "extracted/regs_3", "interface: the batch runs in the background -> extracted/regs_3 (named after the file)")
st = wait(JM)
r = st["result"] or {}
GD = os.path.join(multi, "extracted", "regs_3")
same = r and all(filecmp.cmp(os.path.join(D, x, f), os.path.join(GD, x, f), shallow=False)
                 for x in ("fasta", "aligned", "by_genome") for f in os.listdir(os.path.join(D, x)))
check(st["error"] is None and same and filecmp.cmp(os.path.join(D, "regions.tsv"), os.path.join(GD, "regions.tsv"), shallow=False),
      "interface: the same files as mumsyn extract --regions (sequences read through the FASTA index)")
check(r.get("regions") == 5 and r.get("sequences") == 15 and len(r.get("rows", [])) == 5 and r["rows"][0]["hits"]["B"]["seq"] == "b1" and
      r["rows"][0]["file"] == "fasta/inv1.fa" and r["rows"][0]["aligned_file"] == "aligned/inv1.fa" and r["found"] == {"A": 5, "B": 5, "C": 5},
      "interface: the summary (regions, counterparts per genome, files)")
z = os.path.join(multi, r.get("zip") or "-")
check(r.get("zip") == "extracted/regs_3.zip" and zipfile.ZipFile(z).testzip() is None and
      "regs_3/aligned/inv1.fa" in zipfile.ZipFile(z).namelist() and len(zipfile.ZipFile(z).namelist()) == 14, "interface: everything in a zip file")
for body, msg, what in (({"genome": "A", "text": "Chr1:1-10\nnope:1-5\n"}, "区间有误：第 2 行：基因组 A 中没有序列 nope", "a bad line, in Chinese"),
                        ({"genome": "A", "text": "  \n"}, "没有区间", "no region"),
                        ({"genome": "Z", "text": "Chr1:1-10"}, "没有这个基因组", "unknown genome"),
                        ({"genome": "A", "file": os.path.join(W, "none.bed")}, "找不到区间文件", "missing file"),
                        ({"genome": "A", "text": "Chr1:1-10", "min_cov": 120}, "0 到 100", "coverage out of range"),
                        ({"genome": "A", "text": "Chr1:1-10", "flank": -1}, "超出范围", "negative flank"),
                        ({"genome": "A", "text": gff.replace("gene\t", "region\t")}, "没有 gene 类型的特征", "GFF without genes")):
    try:
        S.batch(JM, body)
        check(False, "interface error: " + what)
    except ValueError as ex:
        check(msg in str(ex), "interface error: %s (%s)" % (what, ex))
try:
    S.batch(JM, {"genome": "A", "text": "Chr1:1-100 ok", "file": bed + "x"})
    check(False, "interface: bad line of a file")
except ValueError as ex:
    check(str(ex).startswith("文件 regs.bedx 中的区间有误：第 2 行：基因组 A 中没有序列 chrX"), "interface: a bad line of the file, numbered in the file (%s)" % ex)
S.MAX_BATCH = 3
try:
    S.batch(JM, {"genome": "A", "file": bed})
    check(False, "interface: too many regions")
except ValueError as ex:
    check("一次最多提取 3 个区间（这里有 5 个）" in str(ex), "interface: at most MAX_BATCH regions (%s)" % ex)
S.MAX_BATCH = 20000
many = "\n".join("Chr%d:%d-%d" % (1 + i % 5, 1000 + 7 * i, 1500 + 7 * i) for i in range(4000))
S.batch(JM, {"genome": "A", "text": many, "name": "many"})
try:
    S.batch(JM, {"genome": "A", "text": "Chr1:1-10"})
    check(False, "interface: one batch at a time")
except ValueError as ex:
    check("请等它完成" in str(ex), "interface: one batch at a time per result")
S.batch_cancel(JM)
st = wait(JM)
check(st["error"] == "已取消" and not os.path.exists(os.path.join(multi, "extracted", "many")), "interface: cancel, the partial folder removed")
try:
    S.batch(JI, {"genome": "A", "text": "Chr1:100k-120k"})
    check(False, "interface: FASTA of the genome of the regions")
except ValueError as ex:
    check("基因组 A 没有 FASTA 文件" in str(ex), "interface, import: the genome of the regions needs its FASTA file")
S.batch(JI, {"genome": "C", "text": "c1a:80021-100002 inC", "aligned": True})
st = wait(JI)
check(st["missing"] == ["A", "B"] and "A、B 没有 FASTA 文件" in st["error"] and not os.path.exists(os.path.join(imp, "extracted", "regions")),
      "interface, import: the genomes without FASTA file listed (to choose them on the page)")
S.batch(JI, {"genome": "C", "text": "c1a:80021-100002 inC", "aligned": True, "fasta": {"A": FA["A"], "B": FA["B"]}})
st = wait(JI)
x = os.path.join(imp, "extracted", "regions")
check(st["error"] is None and slices_ok(records(os.path.join(x, "fasta", "inC.fa"))) and
      len(records(os.path.join(x, "aligned", "inC.fa"))) == 3, "interface, import: with the FASTA files chosen on the page")
S.batch(JP, {"genome": "A", "text": "Chr4:20k-60k a\nChr1:100k-120k b", "genome_ids": True, "name": "p 1"})
st = wait(JP)
x = os.path.join(pair, "extracted", "p_1")
pr = records(os.path.join(x, "fasta", "a.fa"))
check(st["error"] is None and st["rel"] == "extracted/p_1" and [h.split()[0] for h, _ in pr] == ["A", "C"] and slices_ok(pr) and
      where(pr[1][0])[1] == "c45", "interface, pair job: two genomes, names = genome names, folder name made safe")

# ---------------------------------------------------------------- the interface: web server
state = os.path.join(W, "gui_state_b")
shutil.rmtree(state, ignore_errors=True)
os.makedirs(state)
now = time.time()
json.dump([dict(j, created=now, started=now, ended=now, rc=0, step=len(j["steps"]), error=None,
                log=os.path.join(state, j["id"] + ".log")) for j in (JM, JP, JI)], open(os.path.join(state, "jobs.json"), "w"))
port = 21000 + (os.getpid() + 7) % 20000
srv = subprocess.Popen([os.path.join(B, "mumsyn-gui"), "--no-browser", "--port", str(port), "--token", "TK",
                        "--workdir", os.path.join(W, "gui_work_b"), "--state-dir", state],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
base = "http://127.0.0.1:%d" % port


def call(path, body=None, token="TK"):
    req = urllib.request.Request(base + path, data=None if body is None else json.dumps(body).encode(),
                                 headers=dict({"Content-Type": "application/json"}, **({"X-Token": token} if token else {})))
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            return r.status, json.loads(r.read().decode())
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read().decode() or "{}")


try:
    for i in range(100):
        try:
            if call("/api/info")[0] == 200:
                break
        except OSError:
            time.sleep(0.1)
    check(call("/api/jobs/m1/batch")[1] == {"running": False, "result": None, "error": None}, "web: GET /api/jobs/ID/batch, no batch yet")
    code, st = call("/api/jobs/m1/batch", {"genome": "A", "text": "Chr1:100,000-120,000 inv1\nChr4:20k-60k", "aligned": True, "name": "web"})
    check(code == 200 and st["running"] and st["rel"] == "extracted/web", "web: POST /api/jobs/ID/batch starts it")
    for i in range(600):
        code, st = call("/api/jobs/m1/batch")
        if not st["running"]:
            break
        time.sleep(0.1)
    r = st.get("result") or {}
    check(code == 200 and r.get("regions") == 2 and r.get("zip") == "extracted/web.zip", "web: polled until done")
    with urllib.request.urlopen(base + "/files/m1/k1/" + r["rel"] + "/" + r["rows"][0]["aligned_file"], timeout=30) as f:
        got = f.read().decode()
    check(got == open(os.path.join(multi, "extracted", "web", "aligned", "inv1.fa")).read() and got.startswith(">A Chr1:100000-120000(+)"),
          "web: the files of the batch served with the results of the job")
    with urllib.request.urlopen(base + "/files/m1/k1/" + r["zip"], timeout=30) as f:
        check(f.read(2) == b"PK", "web: the zip file")
    code, e = call("/api/jobs/m1/batch", {"genome": "A", "text": "Chr1:5-1x"})
    check(code == 400 and e["error"].startswith("区间有误：第 1 行"), "web: errors as messages (400)")
    check(call("/api/jobs/m1/batch", {}, token=None)[0] == 403 and call("/api/jobs/zz/batch")[0] == 404 and
          call("/api/jobs/zz/batch_cancel", {})[0] == 404, "web: access token, unknown job")
    code, d = call("/api/jobs/m1/batch_cancel", {})
    check(code == 200 and d == {"ok": False}, "web: cancel when nothing runs")
finally:
    srv.terminate()
    srv.wait(10)

print("%d failure(s)" % fails if fails else "all batch extraction checks passed")
sys.exit(1 if fails else 0)
