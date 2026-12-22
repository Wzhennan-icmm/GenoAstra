#!/usr/bin/env bash
# From the repository root, supply an unused working directory.
set -euo pipefail
test -f scripts/mumsyn.py
mode=${1:-audit}
out=$(realpath -m "${2:?give a fresh output directory}")
d=$PWD/examples/primates/reticulation
r=$d/results
mkdir "$out"
ln -s "$PWD/scripts" "$out/scripts"
cd "$out"
export PYTHONPATH="$d${PYTHONPATH:+:$PYTHONPATH}" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
if [[ $mode == audit || $mode == sites || $mode == trees ]]; then
  (cd "$r" && sha256sum -c SHA256SUMS)
  for name in bab ape; do unzip -q "$r/$name.zip"; done
  if [[ $mode == audit ]]; then
    unzip -q "$r/networks.zip"
    if python3 -c 'import numpy' 2>/dev/null; then
      python3 "$d/crosscheck.py" data count cross
      for p in cross/*.tsv; do cmp "$p" "$r/tables/$(basename "$p")"; done
    fi
    python3 "$d/score.py" count fits scores
    python3 "$d/fit_check.py" fits scores
    for p in scores/*.tsv; do cmp "$p" "$r/tables/$(basename "$p")"; done
    python3 "$d/figures.py" "$r/tables" count scores fits figures
    python3 "$d/posterior_plot.py" "$r/tables" figures
    for p in figures/*.svg; do cmp "$p" "$r/$p"; done
    echo "Verified chromosome scores, cycle counts and four SVGs."
    exit 0
  fi
elif [[ $mode == full ]]; then
  # Separate directories prevent overwrites by programs with fixed temporary names.
  mkdir maps
  while read -r g t; do
    w=$out/map-$g-$t
    mkdir "$w"; ln -s "$out/scripts" "$w/scripts"
    if [[ $t != Panu && $t != Nleu ]]; then cp "maps/$g/queries.fa" "$w"; fi
    (cd "$w" && python3 "$d/map.py" "$g" "$t" "$out/maps")
  done < <(awk -F '\t' 'NR>1 {print $1,$2}' "$d/assemblies.tsv" | sort -k2,2 | awk '$2=="Panu"||$2=="Nleu"{print;next}{a[++i]=$0}END{for(j=1;j<=i;j++)print a[j]}')
  python3 "$d/prep.py" maps data
  python3 "$d/matched.py" maps matched
  for g in bab ape; do
    for p in data matched; do
      cmp "$p/$g/verified.tsv" "$r/tables/${p}_${g}_verified.tsv"
      cmp "$p/$g/filters.tsv" "$r/tables/${p}_${g}_filters.tsv"
    done
  done
else
  echo "Modes: audit | sites | trees | full" >&2
  exit 2
fi
python3 "$d/sites.py" data sites
python3 "$d/relatives.py" data siblings
python3 "$d/external.py" data siblings
if [[ $mode == sites ]]; then
  for p in sites/*.tsv siblings/*.tsv; do cmp "$p" "$r/tables/$(basename "$p")"; done
  exit 0
fi
for g in bab ape; do
  for j in {0..5}; do python3 "$d/genes.py" data/"$g" shards "$j" 6; done
done
python3 "$d/quartets.py" data shards count 10 20
python3 "$d/crosscheck.py" data count cross
cp -r "$r/julia" env
julia --project=env -e 'using Pkg; Pkg.instantiate()'
for i in {0..9}; do julia --project=env "$d/fit.jl" count fits "$i"; done
mkdir qc
python3 "$d/fit_check.py" fits qc
julia --project=env "$d/refit.jl" count fits qc/training_checks.tsv
python3 "$d/score.py" count fits scores
python3 "$d/fit_check.py" fits scores
python3 -c 'from score import *; assert all(abs(float(r["difference"]))<1e-4 for r in ct.read(Path("scores/training_checks.tsv")))'
python3 "$d/figures.py" sites count scores fits figures
for z in figures/*.svg; do
  rsvg-convert -w 3200 "$z" -o "${z%.svg}.png"
  rsvg-convert -f pdf "$z" -o "${z%.svg}.pdf"
done
