#!/usr/bin/env bash
# Start at the repository root. The argument names a new scratch directory.
set -euo pipefail
[[ $# == 1 && ! -e "$1" ]] || { echo "Usage: bash examples/primates/validation/run.sh NEW_DIRECTORY" >&2; exit 2; }
base=$(cd "$(dirname "$0")" && pwd -P)
root=$(cd "$base/../../.." && pwd -P)
test -f "$root/scripts/mumsyn.py"
export PATH="/usr/lib/iqtree/bin:$PATH"
for name in python3 bpp minimap2 curl rsvg-convert; do command -v "$name"; done
command -v iqtree2 || command -v iqtree
python3 -c 'import numpy'
unset ARCHIVE
mkdir -p "$1"
cd "$1"
ln -s "$root/scripts" scripts
python3 scripts/genoastra.py --version
python3 "$base/fresh.py" Hsap
while read -r t; do
    python3 "$base/fresh.py" "$t"
done < <(awk -F '\t' 'NR>1 && $1!="Hsap" && NF>=2 { print $1 }' "$base/../panel.tsv")
python3 "$base/select_loci.py" collected data
python3 "$base/neighbours.py" data/all neighbours
for g in all joint backbone gibbon papionini platyrrhini strepsirrhini; do
    python3 "$base/likelihood.py" "$g" "data/$g"
    if [[ $g != all ]]; then python3 "$base/msc.py" "$g" "data/$g" --bpp bpp; fi
done
for g in papionini gibbon platyrrhini backbone; do
    python3 "$base/extended.py" "$g" "data/$g" "extra/$g" bpp
done
python3 "$base/previous.py" prior
python3 "$base/topotest.py" prior AU/prior
python3 "$base/topotest.py" data AU/fresh
python3 "$base/benchmark.py" data comparison
python3 "$base/divergence.py" data comparison
for t in Ptro Pabe Nleu Mmul Panu Rrox Sbol Cjac Pcup Lcat Mmur; do
    python3 "$base/genome.py" "$t"
done
python3 "$base/genome.py" merge
python3 "$base/plot_genomes.py" --data wga --out figures --tree "$base/../results/current/all/tree.nwk"
python3 "$base/chromosome_pairs.py" figures
python3 "$base/stability.py" data figures
for name in stability primates; do
    rsvg-convert -w 3400 "figures/$name.svg" -o "figures/$name.png"
    rsvg-convert -f pdf "figures/$name.svg" -o "figures/$name.pdf"
done
