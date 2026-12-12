#!/usr/bin/env python3
"""Unit tests of the helpers of mumsyn unique (genome-specific sequence,
genes and repeats): alignment gaps, interval arithmetic, GFF3 / GTF and
repeat annotation parsing, CDS translation, gene and repeat family classes.

Usage: unique_test.py [path/to/mumsyn.py]
"""
import importlib.machinery
import os
import shutil
import sys
import tempfile

here = os.path.dirname(os.path.abspath(__file__))
path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..", "scripts", "mumsyn.py")
m = importlib.machinery.SourceFileLoader("mumsyn_unique_test", path).load_module()
m.log = lambda msg: None
fails = 0


def check(cond, what):
    global fails
    print("%s %s" % ("ok  " if cond else "FAIL", what))
    if not cond:
        fails += 1


# gaps inside alignments: positive deltas = reference bases against gaps
r, q = m.split_alignment(100, 200, 1000, 1080, [31] + [1] * 19, 10)
check(r == [(100, 129), (150, 200)] and q == [(1000, 1080)], "20-base insertion in the reference is not aligned")
r, q = m.split_alignment(1, 50, 200, 136, [-11] + [-1] * 14, 10)
check(r == [(1, 50)] and q == [(191, 200), (136, 175)], "15-base insertion in a reverse query is not aligned")
r, q = m.split_alignment(1, 50, 1, 52, [5, -3, 1, 1], 10)
check(r == [(1, 50)] and q == [(1, 52)], "short indels (< 10 bases) stay aligned")

d = tempfile.mkdtemp()
with open(os.path.join(d, "t.delta"), "w") as f:
    f.write("/a.fa /b.fa\nNUCMER\n>r1 q1 1000 1000\n1 300 1 280 5 5 0\n101\n1\n1\n1\n1\n1\n1\n1\n1\n1\n1\n1\n1\n1\n1\n"
            "1\n1\n1\n1\n1\n0\n401 500 600 501 30 30 0\n0\n")
ri, qi = m.delta_aligned(os.path.join(d, "t.delta"))
check(ri == [("r1", 1, 100), ("r1", 121, 300), ("r1", 401, 500)] and qi == [("q1", 1, 280), ("q1", 501, 600)],
      "delta_aligned: aligned stretches on both genomes")
ri, qi = m.delta_aligned(os.path.join(d, "t.delta"), min_idy=90.0)
check(ri == [("r1", 1, 100), ("r1", 121, 300)], "delta_aligned: alignments below the identity dropped")

# interval arithmetic
u = {"c": [(1, 100), (201, 300)]}
v = {"c": [(50, 60), (90, 210), (290, 400)]}
check(m.iv_subtract(u, v) == {"c": [(1, 49), (61, 89), (211, 289)]}, "interval subtraction")
check(m.iv_filter({"c": [(1, 49), (61, 89)]}, 40) == {"c": [(1, 49)]}, "interval length filter")
cc = m.count_cover({"c": 100}, [{"c": [(1, 50)]}, {"c": [(41, 60)]}])
check(cc == {2: {"c": [(41, 50)]}, 1: {"c": [(1, 40), (51, 60)]}, 0: {"c": [(61, 100)]}},
      "bases covered by 0, 1 or 2 partners")
iv = m.IvSet({"c": [(1, 10), (21, 30)]})
check(iv.cover("c", 5, 25) == 11 and iv.cover("x", 1, 5) == 0 and iv.total() == 20, "covered length of a range")
uf = m.UnionFind()
uf.union(1, 2)
uf.union(3, 4)
uf.union(2, 4)
check(uf.find(1) == uf.find(3) and uf.find(5) != uf.find(1), "union-find")

# genes: GFF3 (two transcripts, minus strand, phase) and GTF
seq = "ATG" + "GCT" * 10 + "TAA"                      # M A10 *
plus = "NNNNN" + seq[:16] + "GTAAGTNNNNNNNNNAG" + seq[16:] + "NNNNN"
e1 = (6, 21)
e2 = (39, 39 + len(seq) - 16 - 1)
genome = plus + m.revcomp(plus)
L = len(plus)
with open(os.path.join(d, "g.fa"), "w") as f:
    f.write(">chr1\n%s\n" % genome)
gff = ["##gff-version 3",
       "chr1\tt\tgene\t%d\t%d\t.\t+\t.\tID=g1;Name=one" % (e1[0], e2[1]),
       "chr1\tt\tmRNA\t%d\t%d\t.\t+\t.\tID=g1.t1;Parent=g1" % (e1[0], e2[1]),
       "chr1\tt\tCDS\t%d\t%d\t.\t+\t0\tParent=g1.t1" % e1,
       "chr1\tt\tCDS\t%d\t%d\t.\t+\t2\tParent=g1.t1" % e2,
       "chr1\tt\tmRNA\t%d\t%d\t.\t+\t.\tID=g1.t2;Parent=g1" % (e1[0], e1[1]),
       "chr1\tt\tCDS\t%d\t%d\t.\t+\t0\tParent=g1.t2" % e1,
       "chr1\tt\tgene\t%d\t%d\t.\t-\t.\tID=g2" % (2 * L - e2[1] + 1, 2 * L - e1[0] + 1),
       "chr1\tt\tmRNA\t%d\t%d\t.\t-\t.\tID=g2.t1;Parent=g2" % (2 * L - e2[1] + 1, 2 * L - e1[0] + 1),
       "chr1\tt\tCDS\t%d\t%d\t.\t-\t2\tParent=g2.t1" % (2 * L - e2[1] + 1, 2 * L - e2[0] + 1),
       "chr1\tt\tCDS\t%d\t%d\t.\t-\t0\tParent=g2.t1" % (2 * L - e1[1] + 1, 2 * L - e1[0] + 1),
       "chr1\tt\tgene\t1\t50\t.\t+\t.\tID=nc1",
       "chr1\tt\tncRNA\t1\t50\t.\t+\t.\tID=nc1.t;Parent=nc1",
       "chr1\tt\texon\t1\t50\t.\t+\t.\tParent=nc1.t"]
with open(os.path.join(d, "a.gff3"), "w") as f:
    f.write("\n".join(gff) + "\n")
gs = dict((g["id"], g) for g in m.parse_gene_annotation(os.path.join(d, "a.gff3")))
check(sorted(gs) == ["g1", "g2", "nc1"] and gs["g1"]["tx"] == "g1.t1" and len(gs["g1"]["cds"]) == 2,
      "GFF3: genes, representative transcript = longest CDS")
check(not gs["nc1"]["coding"] and gs["nc1"]["exons"] == [(1, 50)], "GFF3: non-coding gene with its exons")
rows = [{"genome": "A", "gene": gs["g1"]}, {"genome": "A", "gene": gs["g2"]}]
m.add_proteins(rows, {"A": {"path": os.path.join(d, "g.fa")}})
check(rows[0]["protein"] == "M" + "A" * 10 and not rows[0]["internal_stop"], "CDS of the + strand translated")
check(rows[1]["protein"] == "M" + "A" * 10, "CDS of the - strand translated (reverse complement)")
gtf = ['chr1\tt\texon\t%d\t%d\t.\t+\t.\tgene_id "G"; transcript_id "T1"; gene_name "gee";' % e1,
       'chr1\tt\tCDS\t%d\t%d\t.\t+\t0\tgene_id "G"; transcript_id "T1";' % e1,
       'chr1\tt\tCDS\t%d\t%d\t.\t+\t2\tgene_id "G"; transcript_id "T1";' % e2]
with open(os.path.join(d, "a.gtf"), "w") as f:
    f.write("\n".join(gtf) + "\n")
gt = m.parse_gene_annotation(os.path.join(d, "a.gtf"))
check(len(gt) == 1 and gt[0]["name"] == "gee" and gt[0]["start"] == e1[0] and gt[0]["end"] == e2[1] and
      len(gt[0]["cds"]) == 2, "GTF: gene, transcript and CDS")

# repeat annotations
out = ["   SW   perc perc perc  query      position in query           matching       repeat",
       "score   div. del. ins.  sequence    begin     end    (left)    repeat         class/family",
       "",
       "  1000   8.0  0.0  0.0  chr1          101    300   (500) +  TEx         LTR/Gypsy   1 200 (0) 1",
       "  1000   8.0  0.0  0.0  chr1          401    600   (300) C  TEy         DNA/hAT     (0) 200 1 2"]
rgff = ["##gff-version 3",
        'chr1\tRepeatMasker\tsimilarity\t101\t300\t8.0\t+\t.\tTarget "Motif:TEx" 1 200',
        "chr1\tEDTA\tLTR_retrotransposon\t401\t600\t.\t-\t.\tID=te1;Name=TE_00001;Classification=LTR/Copia"]
bed = ["chr1\t100\t300\tTEx#LTR/Gypsy\t0\t+", "chr1\t400\t600\tTEz"]
for name, lines, want in (("r.out", out, [("chr1", 101, 300, "+", "TEx", "LTR/Gypsy"),
                                          ("chr1", 401, 600, "-", "TEy", "DNA/hAT")]),
                          ("r.gff3", rgff, [("chr1", 101, 300, "+", "TEx", "similarity"),
                                            ("chr1", 401, 600, "-", "TE_00001", "LTR/Copia")]),
                          ("r.bed", bed, [("chr1", 101, 300, "+", "TEx", "LTR/Gypsy"),
                                          ("chr1", 401, 600, "+", "TEz", "Unknown")])):
    with open(os.path.join(d, name), "w") as f:
        f.write("\n".join(lines) + "\n")
    got = m.parse_repeat_annotation(os.path.join(d, name))
    check(got == want, "repeats from %s" % name)

# classes
check(m.gene_class({"B": "U", "C": "S"}) == "denovo_candidate", "class: syntenic, unannotated -> de novo candidate")
check(m.gene_class({"B": "O", "C": "U"}) == "core", "class: ortholog + unannotated -> core")
check(m.gene_class({"B": "N", "C": "N"}) == "nonsyntenic", "class: homologs only elsewhere -> non-syntenic copy")
check(m.gene_class({"B": "A", "C": "P"}) == "specific", "class: absent / partial -> specific")
check(m.gene_class({"B": "H", "C": "A"}) == "specific_homolog", "class: protein homolog only -> specific_homolog")
check(m.gene_class({"B": "O", "C": "A"}) == "dispensable", "class: present in some -> dispensable")
check(m.repeat_status(8, 8, [0, 0], 3, 2.0) == "specific", "repeats: copies in one genome only -> specific")
check(m.repeat_status(10, 4, [6, 6], 3, 2.0) == "expanded", "repeats: more copies, 4 private -> expanded")
check(m.repeat_status(13, 0, [6, 5], 3, 2.0) == "expanded", "repeats: >= 2x the copies -> expanded")
check(m.repeat_status(6, 3, [6, 7], 3, 2.0) == "private_insertions", "repeats: private copies, not more -> insertions")
check(m.repeat_status(6, 0, [6, 6], 3, 2.0) == "", "repeats: shared family -> nothing")
check(m.repeat_status(2, 2, [0], 3, 2.0) == "", "repeats: fewer than 3 copies -> nothing")

# annotation files of the genomes
os.makedirs(os.path.join(d, "ann"))
for fn in ("A.gff3", "B.gtf.gz", "Bx.gff3", "C.out"):
    open(os.path.join(d, "ann", fn), "w").close()
sp = m.genome_file_spec(os.path.join(d, "ann"), ["A", "B", "Bx"], "--gff", (".gff3", ".gff", ".gtf"))
check(sorted(sp) == ["A", "B", "Bx"] and sp["B"].endswith("B.gtf.gz") and sp["Bx"].endswith("Bx.gff3"),
      "annotation directory: files named after the genomes")
sp = m.genome_file_spec("A=%s" % os.path.join(d, "ann", "A.gff3"), ["A", "B"], "--gff", (".gff3",))
check(list(sp) == ["A"], "annotation list GENOME=PATH")

shutil.rmtree(d, ignore_errors=True)
print("all checks passed" if not fails else "%d check(s) failed" % fails)
sys.exit(1 if fails else 0)
