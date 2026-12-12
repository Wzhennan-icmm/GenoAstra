#!/usr/bin/env python3
"""Simulated genomes with known genome-specific genes and repeats, to test
mumsyn unique.

Usage: gen_unique_genomes.py OUT_DIR [SCALE=1] [SEED=1]

Three genomes A, B and C derive from one ancestral genome (2 chromosomes,
1 Mb x SCALE) with 2% substitutions each, outside the genes. Written in
OUT_DIR: genomes/{A,B,C}.fa (soft-masked: repeats in lower case),
gff/{A,B,C}.gff3, repeats/{A,B,C}.out (RepeatMasker format) and truth.tsv,
the expected class of every gene and repeat family:

  genes (GFF3, 2-4 exons, phases)
    shared_*      40 genes of the ancestor, annotated in A, B and C   -> core
    denovo_*      2 ancestral ORFs annotated in A only               -> denovo_candidate
    Aspec_*       5 genes inserted in A only                          -> specific (A)
    Bspec_*       3 genes inserted in B only                          -> specific (B)
    Cspec_*       2 genes inserted in C only                          -> specific (C)
    Ahom_*        2 genes inserted in A; the same proteins, recoded
                  with other synonymous codons, inserted in B (Bhom_*) -> specific_homolog (A)
    Cdup_shared_5 a copy of shared_5 (exons and introns) in C         -> non-syntenic copy
  repeats (RepeatMasker .out, soft-masked)
    TEa           LTR/Gypsy, 3 kb, 8 copies inserted in A only         -> specific family (A)
    TEs1          DNA/hAT, 2 kb, 6 old copies in the ancestor (A, B, C)
                  and 4 recent copies inserted in C only               -> expanded (C), 4 private copies
  assembly gap    5 kb of N in B (not genome-specific sequence)
  bases           inserted bases of each genome: novel, private_homolog
                  (similar sequence elsewhere) and gaps, in the class column
"""
import os
import random
import sys

CODONS = [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"]
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = dict(zip(CODONS, AA))
SYN = {}
for c, a in CODE.items():
    SYN.setdefault(a, []).append(c)
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def rc(s):
    return s.translate(COMP)[::-1]


def rseq(rng, n, gc=0.4):
    return "".join(rng.choices("ACGT", weights=((1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2), k=n))


def orf(rng, n_codons):
    sense = [c for c in CODONS if CODE[c] != "*"]
    return "ATG" + "".join(rng.choice(sense) for _ in range(n_codons - 2)) + rng.choice(["TAA", "TAG", "TGA"])


def recode(rng, cds):
    """Same protein, other synonymous codons where possible"""
    out = []
    for i in range(0, len(cds), 3):
        c = cds[i:i + 3]
        alt = [x for x in SYN[CODE[c]] if x != c]
        # change as many bases as possible
        if alt:
            alt.sort(key=lambda x: -sum(1 for p, q in zip(x, c) if p != q))
            best = [x for x in alt if sum(1 for p, q in zip(x, c) if p != q) ==
                    sum(1 for p, q in zip(alt[0], c) if p != q)]
            c = rng.choice(best)
        out.append(c)
    return "".join(out)


def gene_model(rng, cds):
    """Split a CDS in 2-4 exons with GT..AG introns: (sequence, [(start, end) of the exons in it])"""
    n = rng.randint(2, 4)
    cuts = sorted(rng.sample(range(60, len(cds) - 60), n - 1))
    parts = [cds[a:b] for a, b in zip([0] + cuts, cuts + [len(cds)])]
    seq, exons = "", []
    for k, p in enumerate(parts):
        exons.append((len(seq) + 1, len(seq) + len(p)))
        seq += p
        if k < len(parts) - 1:
            seq += "GT" + rseq(rng, rng.randint(80, 300)) + "AG"
    return seq, exons


def mutate(rng, s, rate, keep):
    s = list(s)
    for p in rng.sample(range(len(s)), int(len(s) * rate)):
        if p in keep or s[p] == "N":
            continue
        s[p] = rng.choice([c for c in "ACGT" if c != s[p].upper()])
    return "".join(s)


def te_copy(rng, cons, div):
    return mutate(rng, cons, div, set())


def main():
    out = sys.argv[1]
    scale = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    rng = random.Random(seed)
    chrom_len = {"chr1": int(600000 * scale), "chr2": int(400000 * scale)}
    anc = dict((c, rseq(rng, n)) for c, n in chrom_len.items())
    # slots: non-overlapping ancestral positions for the features
    slots = []
    for c, n in chrom_len.items():
        for p in range(20000, n - 20000, 7000):
            slots.append((c, p))
    rng.shuffle(slots)
    take = lambda: slots.pop()
    keep = dict((c, set()) for c in anc)
    feats = []    # ancestral features: (kind, name, chrom, pos, length, exons or None)
    # shared genes and the de novo ORFs: written into the ancestor
    for kind, n in (("shared", 40), ("denovo", 2)):
        for i in range(n):
            c, p = take()
            cds = orf(rng, rng.randint(120, 400))
            seq, exons = gene_model(rng, cds) if kind == "shared" else (cds, [(1, len(cds))])
            anc[c] = anc[c][:p] + seq + anc[c][p + len(seq):]
            keep[c].update(range(p, p + len(seq)))
            feats.append((kind, "%s_%d" % (kind, i + 1), c, p, len(seq), exons, cds))
    # old copies of TEs1 in the ancestor
    tes1 = rseq(rng, 2000, 0.45)
    for i in range(6):
        c, p = take()
        cp = te_copy(rng, tes1, 0.08)
        st = rng.choice("+-")
        anc[c] = anc[c][:p] + (cp if st == "+" else rc(cp)) + anc[c][p + len(cp):]
        feats.append(("te", "TEs1", c, p, len(cp), st, None))
    tea = rseq(rng, 3000, 0.42)
    # insertions per genome: (chrom, anc position, sequence, features in it)
    ins = dict((g, []) for g in "ABC")

    def new_gene(g, name, cds=None):
        c, p = take()
        cds = cds or orf(rng, rng.randint(150, 350))
        seq, exons = gene_model(rng, cds)
        ins[g].append((c, p, seq, [("gene", name, 0, len(seq), exons, cds)]))
        return cds
    for i in range(5):
        new_gene("A", "Aspec_%d" % (i + 1))
    for i in range(3):
        new_gene("B", "Bspec_%d" % (i + 1))
    for i in range(2):
        new_gene("C", "Cspec_%d" % (i + 1))
    for i in range(2):
        cds = new_gene("A", "Ahom_%d" % (i + 1))
        new_gene("B", "Bhom_%d" % (i + 1), recode(rng, cds))
    # duplicated copy of shared_5 (exons and introns) in C
    sh5 = [f for f in feats if f[1] == "shared_5"][0]
    c, p = take()
    ins["C"].append((c, p, anc[sh5[2]][sh5[3]:sh5[3] + sh5[4]], [("gene", "Cdup_shared_5", 0, sh5[4], sh5[5], sh5[6])]))
    for i in range(8):
        c, p = take()
        cp = te_copy(rng, tea, 0.01)
        ins["A"].append((c, p, cp, [("te", "TEa", 0, len(cp), "+", None)]))
    for i in range(4):
        c, p = take()
        cp = te_copy(rng, tes1, 0.01)
        ins["C"].append((c, p, cp, [("te", "TEs1", 0, len(cp), "+", None)]))
    c, p = take()
    ins["B"].append((c, p, "N" * 5000, []))
    os.makedirs(os.path.join(out, "genomes"), exist_ok=True)
    os.makedirs(os.path.join(out, "gff"), exist_ok=True)
    os.makedirs(os.path.join(out, "repeats"), exist_ok=True)
    truth = []
    for g in "ABC":
        grng = random.Random(seed * 100 + ord(g))
        gff, rm = [], []
        seqs = {}
        for c in anc:
            s = mutate(grng, anc[c], 0.02, keep[c])
            here = sorted([x for x in ins[g] if x[0] == c], key=lambda x: x[1])
            pieces, last, shift = [], 0, []
            for _, p, seq, fs in here:
                pieces.append(s[last:p])
                shift.append((p, len(seq)))
                pieces.append(seq)
                last = p
            pieces.append(s[last:])
            gs = "".join(pieces)

            def gpos(p):  # ancestral 0-based position -> genome 1-based position
                return p + 1 + sum(l for q, l in shift if q <= p)
            feats_here = []
            for kind, name, fc, p, ln, x, cds in feats:
                if fc != c:
                    continue
                if kind == "denovo" and g != "A":
                    continue
                feats_here.append((kind, name, gpos(p), ln, x, cds))
            off = 0
            for _, p, seq, fs in here:
                start = p + 1 + sum(l for q, l in shift if q < p)
                for kind, name, a0, ln, x, cds in fs:
                    feats_here.append((kind, name, start + a0, ln, x, cds))
            low = list(gs)
            nte = 0
            for kind, name, start, ln, x, cds in sorted(feats_here, key=lambda f: f[2]):
                if kind in ("shared", "denovo", "gene"):
                    gid = "%s.%s" % (g, name) if not name.startswith(("Aspec", "Bspec", "Cspec", "Ahom", "Bhom", "Cdup")) \
                        else name
                    end = start + ln - 1
                    gff.append("%s\tsim\tgene\t%d\t%d\t.\t+\t.\tID=%s;Name=%s" % (c, start, end, gid, name))
                    gff.append("%s\tsim\tmRNA\t%d\t%d\t.\t+\t.\tID=%s.t1;Parent=%s" % (c, start, end, gid, gid))
                    done = 0
                    for k, (a, b) in enumerate(x):
                        gff.append("%s\tsim\texon\t%d\t%d\t.\t+\t.\tID=%s.t1.e%d;Parent=%s.t1"
                                   % (c, start + a - 1, start + b - 1, gid, k + 1, gid))
                        phase = (3 - done % 3) % 3
                        gff.append("%s\tsim\tCDS\t%d\t%d\t.\t+\t%d\tID=%s.t1.cds;Parent=%s.t1"
                                   % (c, start + a - 1, start + b - 1, phase, gid, gid))
                        done += b - a + 1
                    cls = {"shared": "core", "denovo": "denovo_candidate"}.get(kind)
                    if kind == "gene":
                        cls = ("specific_homolog" if name.startswith("Ahom") else
                               "homolog_of_A" if name.startswith("Bhom") else
                               "nonsyntenic_copy" if name.startswith("Cdup") else "specific")
                    truth.append("gene\t%s\t%s\t%s\t%s:%d-%d" % (g, gid, cls, c, start, start + ln - 1))
                else:
                    nte += 1
                    st = x
                    for i in range(start - 1, start - 1 + ln):
                        low[i] = low[i].lower()
                    cls = "LTR/Gypsy" if name == "TEa" else "DNA/hAT"
                    rm.append("%6d %5.1f %4.1f %4.1f  %-10s %9d %9d %10s %s  %-12s %-14s %6d %6d %6s %5d"
                              % (ln * 8, 1.0 if name == "TEa" else 8.0, 0.0, 0.0, c, start, start + ln - 1,
                                 "(%d)" % (len(gs) - start - ln + 1), "+" if st == "+" else "C", name, cls, 1, ln,
                                 "(0)", nte))
            seqs[c] = "".join(low)
        with open(os.path.join(out, "genomes", g + ".fa"), "w") as f:
            for c, s in seqs.items():
                f.write(">%s\n" % c)
                for p in range(0, len(s), 80):
                    f.write(s[p:p + 80] + "\n")
        with open(os.path.join(out, "gff", g + ".gff3"), "w") as f:
            f.write("##gff-version 3\n" + "\n".join(gff) + "\n")
        with open(os.path.join(out, "repeats", g + ".out"), "w") as f:
            f.write("   SW   perc perc perc  query      position in query           matching       repeat              "
                    "position in  repeat\nscore   div. del. ins.  sequence    begin     end    (left)    repeat         "
                    "class/family         begin  end (left)   ID\n\n")
            f.write("\n".join(rm) + "\n")
    truth += ["repeat\tA\tTEa\tspecific", "repeat\tC\tTEs1\texpanded"]
    # inserted bases: novel (no similar sequence elsewhere) or with similar
    # sequence elsewhere (recent TEs1 copies, copy of shared_5); class = bp
    for g in "ABC":
        sim = lambda fs: any(f[1] in ("TEs1", "Cdup_shared_5") for f in fs)
        truth.append("bases\t%s\tnovel\t%d" % (g, sum(len(x[2]) for x in ins[g] if x[3] and not sim(x[3]))))
        truth.append("bases\t%s\tprivate_homolog\t%d" % (g, sum(len(x[2]) for x in ins[g] if sim(x[3]))))
        truth.append("bases\t%s\tgaps\t%d" % (g, sum(len(x[2]) for x in ins[g] if not x[3])))
    with open(os.path.join(out, "truth.tsv"), "w") as f:
        f.write("kind\tgenome\tname\tclass\tlocation\n" + "\n".join(t if t.count("\t") == 4 else t + "\t" for t in truth)
                + "\n")


if __name__ == "__main__":
    main()
