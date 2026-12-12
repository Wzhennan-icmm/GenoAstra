#!/usr/bin/env python3
"""Generate a synthetic reference / query genome pair to test nucmer --gpu.

Usage: gen_test_genomes.py OUT_PREFIX [REF_LEN=3000000] [DIVERGENCE=0.02] [SEED=1]

The query is derived from the reference with SNPs, small indels, inversions,
translocations, interspersed repeats, N runs, a few IUPAC codes, and is cut
into contigs (some reverse complemented). Pure Python, no dependency.
"""
import random
import sys

COMP = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv", "TGCANtgcanYRMKSWVHDByrmkswvhdb")


def rand_seq(rng, n):
    return "".join(rng.choices("ACGT", weights=(29, 21, 21, 29), k=n))


def mutate(rng, s, div):
    s = list(s)
    n = len(s)
    for _ in range(int(n * div * 0.85)):
        p = rng.randrange(n)
        s[p] = rng.choice([c for c in "ACGT" if c != s[p]])
    out = []
    i = 0
    indel_rate = div * 0.15 / 3
    while i < n:
        step = max(1, int(rng.expovariate(indel_rate))) if indel_rate > 0 else n
        out.append("".join(s[i:i + step]))
        i += step
        if i < n:
            L = rng.randint(1, 5)
            if rng.random() < 0.5:
                i += L                      # deletion
            else:
                out.append(rand_seq(rng, L))  # insertion
    return "".join(out)


def revcomp(s):
    return s.translate(COMP)[::-1]


def write_fasta(path, recs, width=70):
    with open(path, "w") as f:
        for name, s in recs:
            f.write(">%s\n" % name)
            for i in range(0, len(s), width):
                f.write(s[i:i + width] + "\n")


def main():
    prefix = sys.argv[1]
    ref_len = int(sys.argv[2]) if len(sys.argv) > 2 else 3000000
    div = float(sys.argv[3]) if len(sys.argv) > 3 else 0.02
    rng = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 1)

    repeats = [rand_seq(rng, rng.randint(300, 4000)) for _ in range(20)]
    chroms = []
    nchrom = 3
    for c in range(nchrom):
        L = ref_len // nchrom
        s = list(rand_seq(rng, L))
        for _ in range(L // 25000):          # interspersed repeats
            r = mutate(rng, rng.choice(repeats), 0.02)
            p = rng.randrange(0, L - len(r))
            s[p:p + len(r)] = r
        for _ in range(max(1, L // 500000)):  # low complexity
            p = rng.randrange(0, L - 1000)
            unit = rand_seq(rng, rng.randint(1, 6))
            s[p:p + 1000] = (unit * 1000)[:1000]
        p = rng.randrange(0, L - 400)        # N run
        s[p:p + 300] = "N" * 300
        for _ in range(L // 100000):         # a few IUPAC codes
            s[rng.randrange(L)] = rng.choice("RYKMSW")
        chroms.append("".join(s)[:L])
    write_fasta(prefix + ".ref.fa", [("chr%d" % (i + 1), s) for i, s in enumerate(chroms)])

    q = mutate(rng, "".join(chroms), div)
    for _ in range(4):                       # inversions
        p = rng.randrange(0, len(q) - 100000)
        L = rng.randint(5000, 80000)
        q = q[:p] + revcomp(q[p:p + L]) + q[p + L:]
    for _ in range(3):                       # translocations
        p = rng.randrange(0, len(q) - 100000)
        L = rng.randint(5000, 80000)
        seg = q[p:p + L]
        q = q[:p] + q[p + L:]
        p2 = rng.randrange(0, len(q))
        q = q[:p2] + seg + q[p2:]
    ncontig = 15
    cuts = sorted(rng.sample(range(1000, len(q) - 1000), ncontig - 1))
    recs = []
    last = 0
    for i, c in enumerate(cuts + [len(q)]):
        s = q[last:c]
        last = c
        if rng.random() < 0.3:
            s = revcomp(s)
        recs.append(("ctg%d" % (i + 1), s))
    write_fasta(prefix + ".qry.fa", recs)


if __name__ == "__main__":
    main()
