#!/usr/bin/env python3
"""Tests of mumsyn import and of the alignment formats it reads (delta, PAF, SAM, BAM, MAF, BLAST tabular).

The same alignments are written in every format and read back:
  - SAM: nucmer --sam-long (MUMmer's own SAM writer) of the alignments of nucmer -p: coordinates, errors and
    indels must equal the delta file;
  - PAF: nucmer --aligner minimap2 --paf (minimap2's own PAF, with cg:Z) against the delta of the same run;
  - BAM: written here from the SAM records (one of them with its CIGAR in the CG tag, as minimap2 does for long
    CIGARs);
  - MAF: written here from the delta and the sequences (gapped rows; reverse alignments on the - strand; the
    same blocks with the reference row reverse complemented; a block with a third genome, GENOME.SEQ names);
  - BLAST tabular: written here from the delta (subject reversed for the reverse strand);
then mumsyn import on each: the synteny blocks equal the ones of the delta file; several files, FASTA files,
coordinates-only files, errors; mumsyn dotplot on every format.

usage: import_test.py BUILD_DIR GENOME_DIR WORK_DIR      (GENOME_DIR: A.fa B.fa C.fa of gen_synteny_genomes.py)
"""
import gzip
import importlib.machinery
import importlib.util
import json
import os
import struct
import subprocess
import sys

B, G, W = [os.path.abspath(x) for x in sys.argv[1:4]]
os.makedirs(W, exist_ok=True)
loader = importlib.machinery.SourceFileLoader("mumsyn", os.path.join(B, "mumsyn"))
spec = importlib.util.spec_from_loader("mumsyn", loader)
M = importlib.util.module_from_spec(spec)
loader.exec_module(M)
fails = 0


def check(cond, what):
    global fails
    print(("ok   " if cond else "FAIL ") + what)
    if not cond:
        fails += 1


def run(*cmd):
    return subprocess.run(list(cmd), cwd=W, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)


def fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def key(a):
    return (a.r, a.q, a.rs, a.re, a.qs, a.qe, a.strand)


def same(ref_alns, alns, what, indels=True, err=True):
    d = dict((key(a), a) for a in ref_alns)
    o = dict((key(a), a) for a in alns)
    ok = set(d) == set(o) and len(d) == len(ref_alns) and len(o) == len(alns)
    if ok and err:
        ok = all(d[k].err == o[k].err for k in d)
    if ok and indels:
        ok = all(list(d[k].indels) == list(o[k].indels) for k in d)
    check(ok, "%s: %d alignments, same coordinates%s%s as the delta file" % (
        what, len(alns), ", errors" if err else "", " and indels" if indels else ""))


A_fa, B_fa, C_fa = [os.path.join(G, x + ".fa") for x in "ABC"]
nucmer = os.path.join(B, "nucmer")
mumsyn = os.path.join(B, "mumsyn")
assert run(nucmer, "-t", "2", "-p", "A_vs_C", A_fa, C_fa).returncode == 0
assert run(nucmer, "-t", "2", "--sam-long", "A_vs_C.sam", A_fa, C_fa).returncode == 0
assert run(nucmer, "-t", "2", "--sam-long", "B_vs_C.sam", B_fa, C_fa).returncode == 0
mm = run(nucmer, "-t", "2", "--aligner", "minimap2", "--paf", "mm_A_vs_C.paf", "-p", "mm_A_vs_C", A_fa, C_fa)
have_mm = mm.returncode == 0
P = lambda x: os.path.join(W, x)
delta = M.read_delta_imp(P("A_vs_C.delta"))[0][2]
dal = delta.alns
check(len(dal) >= 5 and any(a.strand == "-" for a in dal), "test data: %d alignments, both strands" % len(dal))

# ---------------------------------------------------------------- formats
for name, fmt in (("A_vs_C.delta", "delta"), ("A_vs_C.sam", "sam")) + ((("mm_A_vs_C.paf", "paf"),) if have_mm else ()):
    check(M.sniff_alignment(P(name)) == fmt, "format of %s: %s" % (name, fmt))
sam = M.read_alignments(P("A_vs_C.sam"))[1][0][2]
same(dal, sam.alns, "SAM (nucmer --sam-long)")
check(sam.rlens == delta.rlens and sam.qlens == delta.qlens and sam.base_level, "SAM: sequence lengths (@SQ, CIGAR with clips)")
if have_mm:
    mmd = M.read_delta_imp(P("mm_A_vs_C.delta"))[0][2].alns
    paf = M.read_alignments(P("mm_A_vs_C.paf"))[1][0][2]
    same(mmd, paf.alns, "PAF (minimap2 with cg:Z)")
    # PAF without the CIGAR: coordinates only, a consistent delta file
    with open(P("mm_A_vs_C.paf")) as f, open(P("nocg.paf"), "w") as o:
        for line in f:
            o.write("\t".join(x for x in line.rstrip("\n").split("\t") if not x.startswith("cg:Z:")) + "\n")
    nocg = M.read_alignments(P("nocg.paf"))[1][0][2]
    same(mmd, nocg.alns, "PAF without cg:Z", indels=False)
    check(not nocg.base_level and nocg.notes, "PAF without cg:Z: coordinates only, noted")
    M.write_delta(P("nocg.delta"), [nocg], "A", "C", nocg.rlens, nocg.qlens)
    good = True
    for d in M.read_delta_imp(P("nocg.delta"))[0][2].alns:
        rl, ql = d.re - d.rs + 1, d.qe - d.qs + 1
        ins_r = sum(1 for x in d.indels if x > 0)
        ins_q = sum(1 for x in d.indels if x < 0)
        good = good and rl - ins_r == ql - ins_q
    check(good, "PAF without cg:Z: delta file consistent (aligned columns of both sequences)")
else:
    print("     (no minimap2 engine: PAF from minimap2 not tested)")


# BAM from the SAM records: binary records, one long CIGAR in the CG tag
def bam_from_sam(sam, out, cg_first=True):
    refs, recs = [], []
    with open(sam) as f:
        for line in f:
            if line.startswith("@SQ"):
                d = dict(x.split(":", 1) for x in line.rstrip("\n").split("\t")[1:])
                refs.append((d["SN"], int(d["LN"])))
            elif not line.startswith("@"):
                recs.append(line.rstrip("\n").split("\t"))
    rid = dict((n, i) for i, (n, _) in enumerate(refs))
    body = bytearray()
    for k, t in enumerate(recs):
        qn = t[0].encode() + b"\0"
        ops = [(int(n), op) for n, op in M.CIGAR_RE.findall(t[5])]
        cig = [n << 4 | "MIDNSHP=X".index(op) for n, op in ops]
        seq = t[9] if t[9] != "*" else ""
        tags = b""
        nm = [x for x in t[11:] if x.startswith("NM:i:")]
        if nm:
            tags += b"NMi" + struct.pack("<i", int(nm[0][5:]))
        if cg_first and k == 0:                     # the real CIGAR in CG:B:I, placeholder kSmN
            tags += b"CGBI" + struct.pack("<i", len(cig)) + struct.pack("<%dI" % len(cig), *cig)
            rsp = sum(n for n, op in ops if op in "MDN=X")
            cig = [len(seq) << 4 | 4, rsp << 4 | 3]
        packed = bytearray((len(seq) + 1) // 2)
        for i, c in enumerate(seq):
            v = "=ACMGRSVTWYHKDBN".find(c.upper())
            v = 15 if v < 0 else v
            packed[i // 2] |= v << (4 if i % 2 == 0 else 0)
        core = struct.pack("<iiBBHHHiiii", rid[t[2]], int(t[3]) - 1, len(qn), int(t[4]), 0, len(cig), int(t[1]),
                           len(seq), -1, -1, 0)
        rec = core + qn + struct.pack("<%dI" % len(cig), *cig) + bytes(packed) + b"\xff" * len(seq) + tags
        body += struct.pack("<i", len(rec)) + rec
    head = b"BAM\x01" + struct.pack("<i", 0) + struct.pack("<i", len(refs))
    for n, l in refs:
        head += struct.pack("<i", len(n) + 1) + n.encode() + b"\0" + struct.pack("<i", l)
    with gzip.open(out, "wb") as f:
        f.write(head + bytes(body))


bam_from_sam(P("A_vs_C.sam"), P("A_vs_C.bam"))
check(M.sniff_alignment(P("A_vs_C.bam")) == "bam", "format of A_vs_C.bam: bam")
bam = M.read_alignments(P("A_vs_C.bam"))[1][0][2]
same(dal, bam.alns, "BAM (one CIGAR in the CG tag)")

# MAF from the delta and the sequences
SA, SC = fasta(A_fa), fasta(C_fa)


def gapped(d, sr, sq):
    """the two gapped rows of a delta alignment (query in the alignment direction)"""
    r = sr[d.rs - 1:d.re]
    q = sq[d.qs - 1:d.qe]
    if d.strand == "-":
        q = rc(q)
    ra, qa, i, j = [], [], 0, 0
    for x in d.indels:
        n = abs(x) - 1
        ra.append(r[i:i + n])
        qa.append(q[j:j + n])
        i, j = i + n, j + n
        if x > 0:
            ra.append(r[i])
            qa.append("-")
            i += 1
        else:
            ra.append("-")
            qa.append(q[j])
            j += 1
    ra.append(r[i:])
    qa.append(q[j:])
    return "".join(ra), "".join(qa)


def write_maf(path, flip=False, third=False):
    with open(path, "w") as f:
        f.write("##maf version=1\n")
        for d in dal:
            ra, qa = gapped(d, SA[d.r], SC[d.q])
            rl, ql = len(SA[d.r]), len(SC[d.q])
            rows = [["A." + d.r if third else d.r, d.rs - 1, d.re - d.rs + 1, "+", rl, ra]]
            qs, qe = d.qs, d.qe
            qrow = [d.q, qs - 1, qe - qs + 1, "+", ql, qa] if d.strand == "+" else [d.q, ql - qe, qe - qs + 1, "-", ql, qa]
            rows.append(qrow if not third else ["C." + qrow[0]] + qrow[1:])
            if third:
                rows.append(["D." + qrow[0]] + qrow[1:])
            if flip:                                   # the same block from the other strand
                for r in rows:
                    r[1] = r[4] - r[1] - r[2]
                    r[3] = "-" if r[3] == "+" else "+"
                    r[5] = rc(r[5])
            f.write("a score=0\n")
            for r in rows:
                f.write("s %s %d %d %s %d %s\n" % tuple(r))
            f.write("\n")


write_maf(P("A_vs_C.maf"))
write_maf(P("A_vs_C_flip.maf"), flip=True)
write_maf(P("ACD.maf"), third=True)
check(M.sniff_alignment(P("A_vs_C.maf")) == "maf", "format of A_vs_C.maf: maf")
same(dal, M.read_alignments(P("A_vs_C.maf"))[1][0][2].alns, "MAF (gapped rows)")
same(dal, M.read_alignments(P("A_vs_C_flip.maf"))[1][0][2].alns, "MAF with the reference row reverse complemented")
three = M.read_alignments(P("ACD.maf"))[1]
check(sorted((r, q) for r, q, _ in three) == [("A", "C"), ("A", "D")], "MAF with 3 genomes: pairs A-C and A-D (GENOME.SEQ names)")
same(dal, [s for r, q, s in three if q == "D"][0].alns, "MAF with 3 genomes, A-D")

# BLAST tabular from the delta
with open(P("A_vs_C.blast"), "w") as f:
    for d in dal:
        cols = d.re - d.rs + 1 + sum(1 for x in d.indels if x < 0)
        pid = 100.0 * (cols - d.err) / cols
        qs, qe = d.qs, d.qe
        ss, se = (d.rs, d.re) if d.strand == "+" else (d.re, d.rs)
        f.write("%s\t%s\t%.3f\t%d\t0\t0\t%d\t%d\t%d\t%d\t0\t100\n" % (d.q, d.r, pid, cols, qs, qe, ss, se))
check(M.sniff_alignment(P("A_vs_C.blast")) == "blast", "format of A_vs_C.blast: blast")
bl = M.read_alignments(P("A_vs_C.blast"))[1][0][2]
same(dal, bl.alns, "BLAST tabular", indels=False, err=False)
check(all(abs(a.err - d.err) <= 1 for a in bl.alns for d in dal if key(d) == key(a)) and bl.estimated and not bl.base_level,
      "BLAST tabular: errors from the identity, lengths estimated, coordinates only")
with open(P("junk.txt"), "w") as f:
    f.write("hello\tworld\n")
for bad in ("junk.txt", "A_vs_C.sam.missing"):
    try:
        M.sniff_alignment(P(bad))
        check(False, "unknown format refused: " + bad)
    except (ValueError, OSError):
        check(True, "unknown format refused: " + bad)
check(M.names_from_file("x/A_vs_B.paf") == ("A", "B") and M.names_from_file("Ath__Aly.filter.delta") == ("Ath", "Aly") and
      M.names_from_file("ref-to-asm.sam.gz") == ("ref", "asm") and M.names_from_file("aln.paf") == (None, None),
      "genome names from the file names")
ins = json.loads(run(mumsyn, "import", "--inspect", "A_vs_C.sam", "nocg.paf" if have_mm else "A_vs_C.blast", "junk.txt").stdout)
check(ins[0]["format"] == "sam" and ins[0]["pairs"][0]["ref"] == "A" and ins[0]["pairs"][0]["alignments"] == len(dal) and
      ins[1]["pairs"][0]["base_level"] is False and "error" in ins[2], "mumsyn import --inspect (JSON)")


# ---------------------------------------------------------------- mumsyn import
def blocks(d, pair="A__C"):
    with open(os.path.join(W, d, "pairs", pair + ".blocks.tsv")) as f:
        return f.read().split("\n", 1)[1]


r = run(mumsyn, "import", "-o", "r_delta", "A_vs_C.delta", "--formats", "svg")
check(r.returncode == 0 and os.path.isfile(P("r_delta/report.html")) and os.path.isfile(P("r_delta/plots/karyotype.svg")),
      "import of a delta file: report, synteny figure")
st = json.load(open(P("r_delta/mumsyn.json")))
check(st["genomes"][0]["path"] == A_fa and len(st["genomes"][1]["seqs"]) == len(fasta(C_fa)),
      "delta file: the FASTA files of its header used (all the sequences)")
for name, spec_ in (("sam", "A:C=A_vs_C.sam"), ("bam", "A:C=A_vs_C.bam"), ("maf", "A:C=A_vs_C.maf")):
    r = run(mumsyn, "import", "-o", "r_" + name, spec_, "--genome", "A=" + A_fa, "--genome", "C=" + C_fa, "--formats", "svg")
    check(r.returncode == 0 and blocks("r_" + name) == blocks("r_delta"), "import of the %s file: same synteny blocks as the delta file" % name.upper())
if have_mm:
    r = run(mumsyn, "import", "-o", "r_mmd", "mm_A_vs_C.delta", "--formats", "svg")
    r2 = run(mumsyn, "import", "-o", "r_paf", "A:C=mm_A_vs_C.paf", "--formats", "svg")
    check(r.returncode == 0 and r2.returncode == 0 and blocks("r_paf") == blocks("r_mmd"),
          "import of the minimap2 PAF file: same synteny blocks as its delta file")
    r = run(mumsyn, "import", "-o", "r_nocg", "A:C=nocg.paf", "--genome", "A=" + A_fa, "--genome", "C=" + C_fa,
            "--formats", "svg")
    st = json.load(open(P("r_nocg/mumsyn.json")))
    page = open(P("r_nocg/plots/dotplot_A__C.html")).read()
    check(r.returncode == 0 and st["run"]["coords_only"] == [["A", "C"]] and '"windows":null' in page.replace(" ", ""),
          "coordinates-only PAF: pair marked, dot plot with the identity of whole alignments")
r = run(mumsyn, "import", "-o", "r_multi", "A:C=A_vs_C.sam", "B:C=B_vs_C.sam", "--genome", "C=" + C_fa, "--formats", "svg")
st = json.load(open(P("r_multi/mumsyn.json"))) if r.returncode == 0 else {}
summ = open(P("r_multi/summary.tsv")).read().strip().split("\n") if r.returncode == 0 else []
check(r.returncode == 0 and [g["name"] for g in st["genomes"]] == ["A", "C", "B"] and len(summ) == 3 and
      os.path.isfile(P("r_multi/plots/karyotype.svg")) and os.path.isfile(P("r_multi/plots/dotplot_B__C.html")),
      "two files, three genomes: karyotype, summary, dot plots")
check(st and st["genomes"][0]["path"] is None and len(st["genomes"][1]["seqs"]) == len(fasta(C_fa)) and
      "没有 FASTA 文件" in open(P("r_multi/report.html")).read(), "genomes with and without FASTA file")
r = run(mumsyn, "import", "-o", "r_bad", "A:C=A_vs_C.sam", "--genome", "C=" + B_fa)
check(r.returncode != 0 and "wrong FASTA" in r.stderr, "wrong FASTA file refused")
with open(P("aln.paf"), "w") as f:
    f.write(open(P("mm_A_vs_C.paf")).read() if have_mm else "")
if have_mm:
    r = run(mumsyn, "import", "-o", "r_noname", "aln.paf")
    check(r.returncode != 0 and "REF:QRY=" in r.stderr, "file without genome names: REF:QRY= asked")
r = run(mumsyn, "unique", "-o", "r_multi")
check(r.returncode != 0 and "FASTA" in r.stderr, "analyses needing the sequences refused without FASTA files")
r = run(mumsyn, "plot", "-o", "r_multi", "--order", "B,C,A", "--formats", "svg")
check(r.returncode == 0, "mumsyn plot on an imported result (other order)")

# ---------------------------------------------------------------- mumsyn dotplot on every format
for f in ("A_vs_C.sam", "A_vs_C.bam", "A_vs_C.maf", "A_vs_C.blast"):
    r = run(mumsyn, "dotplot", f, "--formats", "svg")
    base = f.rsplit(".", 1)[0]
    check(r.returncode == 0 and os.path.isfile(P(base + ".dotplot.svg")) and os.path.isfile(P(base + ".dotplot.html")) and
          "A vs C" in open(P(base + ".dotplot.svg")).read(), "mumsyn dotplot of %s" % f)

print("%d failure(s)" % fails if fails else "all import tests passed")
sys.exit(1 if fails else 0)
