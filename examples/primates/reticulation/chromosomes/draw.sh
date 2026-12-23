#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd -P)
python3 "$here/../../multispecies/plot_multi.py" \
    --tree "$here/../../conflict/results/trees/sixty/concat.nwk" \
    --data results --out results --names "$here/names.tsv" \
    --display-clade Nleu Hleu Ssyn Hpil \
    --title "Genome-wide synteny in papionins and gibbons"
python3 "$here/export.py"
