#!/usr/bin/env bash
# Run from any location. No mapping files are written to the source checkout.
set -euo pipefail
export LC_ALL=C.UTF-8
unset ARCHIVE OFFLINE
source_root="$(cd "$(dirname "$0")/../.." && pwd)"
d="$source_root/examples/primates"
if [[ $# -ne 1 || -e "$1" ]]; then
    echo "Usage: bash examples/primates/reproduce.sh NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
for exe in python3 curl bpp minimap2; do command -v "$exe" >/dev/null; done
command -v iqtree2 >/dev/null || command -v iqtree >/dev/null
python3 -c 'import numpy,sys; assert sys.version_info >= (3,10) and __debug__'
if [[ -n "${ASSEMBLIES:-}" ]]; then export ASSEMBLIES="$(realpath "$ASSEMBLIES")"; fi
mkdir -- "$1"
cd -- "$1"
ln -s "$source_root/scripts" scripts
mkdir stage
mapfile -t current < <(awk -F '\t' 'NR>1 && NF && $1!="Hsap"{print $1}' "$d/panel.tsv")
mapfile -t replace < <(awk -F '\t' 'NR>1 && NF && $5!=$7 {print $1}' "$d/assemblies.tsv")
[[ ${#current[@]} == 54 && ${#replace[@]} == 23 ]]
python3 "$d/anchors.py" Hsap
mkdir processed
mv collected processed/collected
python3 "$d/anchors.py" "${current[@]}"
mv collected/* processed/
rmdir collected
fit_panel() {
    local name="$1" meta="$2" dest="stage/$1"
    python3 "$d/gather.py" "$meta"
    python3 "$d/quartets.py" collected result/quartets
    python3 "$d/fit.py" --ga scripts --data collected --meta "$d/$meta.tsv" --reference "$d/reference.nwk" --out result --timeout 3600
    python3 "$d/atlas.py" --data collected --panel "$d/$meta.tsv" --result result --out result/atlas
    mv result "$dest"
    for group in gibbon papionini platyrrhini strepsirrhini backbone; do
        python3 "$d/coalescent.py" --data collected --group "$group" --out "$dest/msc/$group" --timeout 7200
    done
    python3 "$d/same_loci.py" "$dest/msc" "$dest/same_loci"
    mv collected "projected-$name"
}
fit_panel current panel
python3 "$d/networks.py" --data stage/current/msc --out stage/current/networks --n1-samples 12000 --timeout 3600
# Only the primary collection has a user-selectable FASTA cache.
( unset ASSEMBLIES
  ARCHIVE=1 python3 "$d/anchors.py" "${replace[@]}" )
mv collected replacement
fit_panel archive archive
python3 "$d/paired.py" stage/matched --timeout 3600
python3 "$d/dense.py" Hsap "${current[@]}"
python3 "$d/dense_report.py" collected stage/chr1
python3 "$d/compare.py" stage
echo "Finished in $PWD/stage"
