#!/usr/bin/env python3
"""Synthetic genomes to test LASTZ (lastz-mt, nucmer --aligner lastz) and mumsyn.

Usage:
  gen_synteny_genomes.py pair  OUT_DIR [SEED]          t.fa (4 seqs) and q.fa (6 seqs, odd names)
  gen_synteny_genomes.py tree  OUT_DIR [SCALE] [SEED]  A..E.fa: 3 chromosomes (SCALE x 300 kb) evolved
        along the tree ((A,B),(C,D),E) (C carries an inversion), to test the species tree
  gen_synteny_genomes.py multi OUT_DIR [SCALE] [SEED]  A.fa B.fa C.fa: 5 ancestral chromosomes
        (SCALE x 1.4, 1.2, 1.0, 0.8, 0.6 Mb) with an inversion, a reciprocal translocation,
        a fission, a fusion, 1%, 3% and 5% divergence
Pure Python, no dependency.
"""
import os
import random
import sys

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def rc(s):
    return s.translate(COMP)[::-1]


def write(fn, recs, width=70):
    with open(fn, "w") as f:
        for name, s in recs:
            f.write(">%s\n" % name)
            for p in range(0, len(s), width):
                f.write(s[p:p + width] + "\n")


def main():
    mode, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    if mode == "pair":
        rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 7)
    else:
        rng = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 11)

    def rnd(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    def mut(x, r=0.04):
        o = []
        for c in x:
            u = rng.random()
            if u < r * 0.8:
                o.append(rng.choice("ACGT"))
            elif u < r * 0.9:
                pass
            elif u < r:
                o.append(c + rng.choice("ACGT"))
            else:
                o.append(c)
        return "".join(o)

    if mode == "pair":
        rep = rnd(300)
        T = []
        for i in range(4):
            s = list(rnd(60000))
            for _ in range(5):  # shared repeats
                p = rng.randrange(0, 59000)
                s[p:p + 300] = list(mut(rep, 0.1))
            s = "".join(s)
            if i == 1:  # soft-masked and N regions
                s = s[:20000] + s[20000:25000].lower() + s[25000:30000] + "N" * 500 + s[30500:]
            T.append(s)
        write(os.path.join(out, "t.fa"), list(zip(["chr1 first chromosome", "chr2", "scaf|3|x", "chr4.fa"], T)))
        Q = [("q1 contig one", mut(T[0][5000:25000])),
             ("q2|rev", rc(mut(T[1][10000:40000]))),
             ("q3", mut(T[2][0:15000]) + mut(T[3][30000:45000])),
             ("q4:unrelated", rnd(8000)),
             ("q5", rc(mut(T[3][1000:12000])) + mut(T[0][40000:52000])),
             ("q6", mut(T[2][40000:58000], 0.08))]
        write(os.path.join(out, "q.fa"), Q, 60)
        return
    scale = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    if mode == "tree":
        root = [rnd(int(scale * 300000)) for _ in range(3)]
        ev = lambda chroms, d: [mut(c, d) for c in chroms]
        E = ev(root, 0.06)
        X = ev(root, 0.02)
        AB, CD = ev(X, 0.02), ev(X, 0.02)
        sp = {"A": ev(AB, 0.01), "B": ev(AB, 0.012), "C": ev(CD, 0.01), "D": ev(CD, 0.008), "E": E}
        c = sp["C"][1]
        sp["C"][1] = c[:len(c) // 3] + rc(c[len(c) // 3:2 * len(c) // 3]) + c[2 * len(c) // 3:]
        for n, chroms in sp.items():
            write(os.path.join(out, n + ".fa"), [("%s_chr%d" % (n, i + 1), c) for i, c in enumerate(chroms)])
        return
    L = [int(scale * x) for x in (1400000, 1200000, 1000000, 800000, 600000)]
    anc = [rnd(x) for x in L]
    a0, a1, a2, a3, a4 = anc
    i1, i2 = int(0.3 * L[0] / 1.4), int(0.7 * L[0] / 1.4)
    t1, t2 = int(0.8 * L[1] / 1.2), int(0.6 * L[2] / 1.0)
    A = [("Chr%d" % (i + 1), mut(s, 0.01)) for i, s in enumerate(anc)]
    c1 = a0[:i1] + rc(a0[i1:i2]) + a0[i2:]
    c2 = a1[:t1] + a2[t2:]
    c3 = a2[:t2] + a1[t1:]
    B = [("b1", mut(c1, 0.03)), ("b2", mut(c2, 0.03)), ("b3", mut(c3, 0.03)),
         ("b4", mut(rc(a3), 0.03)), ("b5", mut(a4, 0.03))]
    h = L[4] // 2
    C = [("c1a", mut(c1[:i2], 0.05)), ("c1b", mut(c1[i2:], 0.05)), ("c2", mut(c2, 0.05)),
         ("c3", mut(c3, 0.05)), ("c45", mut(rc(a3) + a4[:h] + rc(a4[h:]), 0.05)),
         ("ctg_small1", rnd(max(1000, int(20000 * scale))))]
    write(os.path.join(out, "A.fa"), A)
    write(os.path.join(out, "B.fa"), B)
    write(os.path.join(out, "C.fa"), C)


if __name__ == "__main__":
    main()
