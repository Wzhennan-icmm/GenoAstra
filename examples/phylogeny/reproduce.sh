#!/usr/bin/env bash
# Run from the repository root in a fresh checkout with GenoAstra gpu27 on PATH.
set -euo pipefail
for tool in genoastra nucmer delta-filter mafft bpp python3 curl; do
    command -v "$tool"
done
command -v iqtree2 || command -v iqtree
test "$(genoastra --version)" = "GenoAstra 4.0.1-gpu27"
test -f gpu_tests/phylo_x.py
python3 -c 'import sys; assert sys.version_info >= (3, 11) and __debug__, "Use Python >= 3.11 with assertions enabled"'
for entry in x run check standard standard-check initial; do
    if [[ -e "$entry" || -L "$entry" ]]; then
        echo "Use a fresh working directory. Found $entry" >&2
        exit 1
    fi
done
python3 -u gpu_tests/phylo_x.py
genoastra run -o run --aligner minimap2 --pairs ref --preset asm20 --filter 1 -t 2 -j 2 --formats svg \
    --engine-opts="-k 15 -w 15 -f 40 -g 1000 -r 300,2000 -m 50 -s 120 -A 2 -B 4 -O 8,24 -E 2,1" \
    hg38=x/hg38.fa panTro6=x/panTro6.fa gorGor6=x/gorGor6.fa rheMac10=x/rheMac10.fa mm39=x/mm39.fa
common=(tree -o run -t 4 --tree-ref hg38 --loci 50 --locus-len 1000 --seed 37 --max-n-frac 0
        --tree-msa locus --tree-methods concat,bpp --outgroup mm39 --iqtree-model GTR+G --bootstrap 1000
        --bpp-mode A01,A00 --bpp-runs 2 --bpp-sampfreq 2 --formats svg)
genoastra "${common[@]}" --bpp-burnin 2000 --bpp-nsample 5000
python3 gpu_tests/verify_x.py
cp -R run/phylo standard
cp -R check standard-check
genoastra "${common[@]}" --strict-loci --locus-min-gap 1000 --bpp-burnin 5000 --bpp-nsample 20000
python3 gpu_tests/verify_x.py --strict
python3 - <<'PY'
import csv
from pathlib import Path

def coords(path):
    with Path(path).open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    return sorted((r['locus'], r.get('assembly') or r['species'], int(r['start']), int(r['end']), r['strand'])
                  for r in rows)

if coords("check/intervals.tsv") != coords("examples/phylogeny/tables/strict-intervals.tsv"):
    raise SystemExit("Sampling differs from the published run. Do not apply the published locus IDs.")
print("Verified all 250 published intervals and strands.")
PY
