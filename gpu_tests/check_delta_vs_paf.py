#!/usr/bin/env python3
# Usage: check_delta_vs_paf.py OUT.delta OUT.paf
#   (from nucmer --aligner minimap2|winnowmap2 --paf OUT.paf -p OUT)
# Checks that every alignment of the delta file has the coordinates of a PAF
# record and an error count consistent with its edit distance NM:
#   NM - nn <= Errors <= NM
# (minimap2 counts ambiguous bases, nn, as mismatches even when identical in
# both sequences, MUMmer counts identical characters as matches).
import sys
paf = {}
for l in open(sys.argv[2]):
    f = l.rstrip('\n').split('\t')
    tags = dict((t[:2], t[5:]) for t in f[12:])
    qs, qe = int(f[2]), int(f[3])
    q1, q2 = (qs + 1, qe) if f[4] == '+' else (qe, qs + 1)
    paf.setdefault((f[5], f[0], int(f[7]) + 1, int(f[8]), q1, q2), []).append((int(tags['NM']), int(tags.get('nn', 0))))
n = ok = 0
hdr = None
for l in open(sys.argv[1]).read().split('\n')[2:]:
    if l.startswith('>'):
        p = l[1:].split()
        hdr = (p[0], p[1])
        continue
    f = l.split()
    if len(f) == 7:
        n += 1
        key = hdr + tuple(map(int, f[:4]))
        err = int(f[4])
        if any(nm - nn <= err <= nm for nm, nn in paf.get(key, [])):
            ok += 1
        elif n - ok <= 3:
            print("mismatch", key, err, paf.get(key))
print("delta alignments: %d, consistent with PAF (coordinates, NM): %d" % (n, ok))
sys.exit(0 if n > 0 and n == ok else 1)
