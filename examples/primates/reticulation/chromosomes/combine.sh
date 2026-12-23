#!/usr/bin/env bash
# Rebuild the nine-way map from verified, independently generated indexes.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd -P)
m="$here/../../multispecies"
mkdir -p markers meta results
cp "$here/panel.tsv" meta/
printf 'code\tsequence\tchromosome\tlength\n' >meta/chromosomes.tsv
printf 'code\tmd5\tsha256\tcompressed_bytes\tprimary_nuclear_bp\treport_md5\n' >results/checksums.tsv
mapfile -t codes < <(awk 'NR>1 {print $1}' meta/panel.tsv)
test "${#codes[@]}" = 9
for c in "${codes[@]}"; do
    test -s "index/$c.bin"
    ln -sf "index/$c.bin" "$c.bin"
    cp "index/$c.counts" markers/
    cat "index/$c.tsv" >>meta/chromosomes.tsv
    cat "index/$c.hash" >>results/checksums.tsv
done
g++ -std=c++17 -O3 -fopenmp "$m/markers.cpp" -lz -o markers21
export OMP_NUM_THREADS=3 GENOASTRA_PANEL=meta GENOASTRA_JOINT_DENOMINATOR=2048
./markers21 "${codes[@]}"
python3 -u "$m/chains.py" markers results
python3 -u "$m/core.py" results
