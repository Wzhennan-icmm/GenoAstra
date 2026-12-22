#!/usr/bin/env bash
# From the repository root. BPP 4.8.7 in PATH. See README.md for Python dependencies.
set -euo pipefail
test -f scripts/mumsyn.py
d="$PWD/examples/primates/reticulation"
w=$(realpath -m "${1:?give a new output folder}")
mkdir "$w"
(cd "$d/results" && sha256sum -c SHA256SUMS)
for name in bab ape; do unzip -q "$d/results/$name.zip" -d "$w"; done
exe=$(command -v bpp)
"$exe" --version
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
for panel in south south2 white white2 north north2 buff whiteAlt southAlt; do
  for subset in A B; do
    python3 "$d/bpp.py" "$panel" "$subset" "$w/data" "$w/raw" "$exe" 80000
  done
done
python3 "$d/diagnose.py" "$w/raw" "$w/first_pass"
python3 "$d/bpp.py" south A "$w/data" "$w/long" "$exe" 240000 A01
python3 "$d/bpp.py" north A "$w/data" "$w/long" "$exe" 240000 A01
python3 "$d/bpp.py" southAlt A "$w/data" "$w/long" "$exe" 240000 A01
python3 "$d/bpp.py" white B "$w/data" "$w/long" "$exe" 240000 reverse
cp -r "$w/long/." "$w/raw/"
python3 "$d/diagnose.py" "$w/raw" "$w/diagnostics"
python3 "$d/posterior_plot.py" "$w/diagnostics" "$w/figures"
