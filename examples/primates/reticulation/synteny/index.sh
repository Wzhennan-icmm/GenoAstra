#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
code=${1:?provide one Case 3 genome code}
row=$(awk -F '\t' -v c="$code" '$2==c && $5=="exact"{print $8, $9}' ../results/tables/provenance.tsv)
read -r checksum url <<< "$row"
test "${#checksum}" -eq 64
mkdir -p index
curl --retry 5 --retry-all-errors --connect-timeout 30 -fsSL "$url" -o "index/$code.fa.gz"
echo "$checksum  index/$code.fa.gz" | sha256sum --check
./scan "index/$code.fa.gz" "index/$code"
rm -- "index/$code.fa.gz"
