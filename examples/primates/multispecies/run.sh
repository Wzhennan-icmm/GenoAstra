#!/usr/bin/env bash
# Rebuild the chromosome map, select loci and repeat the new fits in an empty directory.
set -euo pipefail
[[ $# == 1 && ! -e "$1" ]] || { echo "Supply one new directory name" >&2; exit 2; }
d=$(cd "$(dirname "$0")" && pwd -P)
root=$(cd "$d/../../.." && pwd -P)
v="$d/../validation"
test -f "$root/scripts/mumsyn.py"
export PATH="/usr/lib/iqtree/bin:$PATH"
for name in python3 minimap2 bpp g++ curl rsvg-convert; do command -v "$name"; done
command -v iqtree2 || command -v iqtree
python3 -c 'import numpy'
bppbin=$(realpath "$(command -v bpp)")
unset ARCHIVE
mkdir -p "$1"
cd "$1"
ln -s "$root/scripts" scripts
python3 scripts/genoastra.py --version
python3 "$d/scan.py"
python3 "$d/chains.py" markers multi
python3 "$d/core.py" multi
python3 "$d/plot_multi.py" --data multi --out figures --tree "$v/results/data/all/tree.nwk"
python3 "$d/plot_matrix.py" --data multi --out figures
python3 "$v/fresh.py" Hsap
while read -r t; do
    python3 "$v/fresh.py" "$t"
done < <(awk -F '\t' 'NR>1 && $1!="Hsap" && NF>=2 { print $1 }' "$d/../panel.tsv")
python3 "$d/joint.py" collected data
python3 "$d/groups.py" collected groups
for f in mapping previous summary; do mv "groups/$f.tsv" "groups/group_$f.tsv"; done
cp -r groups/. data/
python3 "$d/spatial.py" collected data multi report
python3 "$d/subset.py" collected data report
for g in joint144 joint216 joint151; do
    python3 "$v/likelihood.py" "$g" "data/$g"
    for i in 1 2; do (cd "data/$g/A01_$i" && "$bppbin" --cfile bpp.ctl > bpp.log 2>&1); done
done
for group in gibbon papionini platyrrhini; do
    for level in 1 2 3; do
        tag="$group$level"
        if [[ $level != 1 ]]; then python3 "$v/likelihood.py" "$tag" "data/$tag"; fi
        python3 "$d/fit_group.py" "$tag" "$bppbin"
    done
done
for i in 2 3; do python3 "$d/alternatives.py" data "au/$i" "$i"; done
python3 "$d/diagnostics.py" data report
python3 "$d/reference.py" data report
python3 "$d/plot_chains.py" report
for f in figures/matrix figures/multi report/stability; do
    rsvg-convert -w 3400 "$f.svg" -o "$f.png"
    rsvg-convert -f pdf "$f.svg" -o "$f.pdf"
done
