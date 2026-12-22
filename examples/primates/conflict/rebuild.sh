#!/usr/bin/env bash
# Supply a new work directory as the sole argument. Run from a clean checkout.
set -euo pipefail
test "$#" -eq 1 && test ! -e "$1" || { echo "Specify an unused directory" >&2; exit 2; }
d=$(cd "$(dirname "$0")" && pwd -P)
base=$(cd "$d/.." && pwd -P)
repo=$(cd "$base/../.." && pwd -P)
unset ARCHIVE TREE_CACHE
export PATH="/usr/lib/iqtree/bin:$PATH" OPENBLAS_NUM_THREADS=1
command -v iqtree2 || command -v iqtree
exe=$(realpath "$(command -v bpp)")
mkdir -p "$1"
cd "$1"
ln -s "$repo/scripts" scripts
python3 scripts/genoastra.py --version
bash "$d/get_astral.sh"
(cd "$base/multispecies/results" && sha256sum --check --quiet SHA256SUMS)
unzip -q "$base/multispecies/results/PrimateMultispecies.zip" 'PrimateMultispecies/data/*'
mv PrimateMultispecies/data data
unzip -q "$base/validation/results/PrimateValidation.zip" 'PrimateValidation/data/all/*'
cp -r PrimateValidation/data/all data/
python3 "$base/validation/fresh.py" Hsap
test "$(grep -c '>' queries.fa)" -eq 52856
while read -r t; do python3 "$base/validation/fresh.py" "$t"; done < <(awk -F '\t' 'NR>1 && $1!="Hsap" && NF>=2 {print $1}' "$base/panel.tsv")
python3 "$d/holdout.py" collected holdout
for t in Ppap Tgel Nann Mcyc Mthi; do python3 "$d/additional.py" "$t"; done
cp -r extra/. collected/
mkdir -p stage/flow confirm
python3 "$d/extend.py" collected data holdout stage/data
mv stage/data/plusPCheck confirm/papionini3
mv stage/data/plusNCheck confirm/gibbon3
cp -r stage/data/{plusN,plusP,plusM,sixty} data/
python3 "$d/introgression.py" data stage/flow/discovery --check data/all
python3 "$d/introgression.py" holdout stage/flow/replication
python3 "$d/introgression.py" confirm stage/flow/expanded --expanded
cp holdout/summary.tsv stage/flow/replication/
for g in gibbon3 papionini3; do
    cp holdout/$g/loci.tsv stage/flow/replication/$g.loci.tsv
    cp confirm/$g/loci.tsv stage/flow/expanded/$g.loci.tsv
done
gzip -n stage/flow/*/per_locus.tsv
for g in sixty plusN plusP plusM; do
    python3 "$d/fit_ml.py" "data/$g"
    mkdir -p "stage/trees/$g"
    cp data/$g/{tree.nwk,ml.iqtree} "stage/trees/$g/"
done
for g in all joint216 gibbon3 papionini3 platyrrhini3 sixty plusN plusP plusM; do
    python3 "$d/conflict_trees.py" "data/$g" "stage/trees/$g"
done
for g in gibbon3 papionini3; do
    python3 "$d/fit_ml.py" "holdout/$g"
    python3 "$d/conflict_trees.py" "holdout/$g" "stage/replicate/$g"
    cp holdout/$g/{tree.nwk,ml.iqtree,loci.tsv,taxa.tsv} "stage/replicate/$g/"
done
python3 "$d/quartets.py" stage/trees stage/flow/gene
python3 "$d/quartets.py" stage/replicate stage/flow/replicate_gene --replicate
python3 "$d/evidence.py" stage
python3 "$d/reference60.py" stage/trees stage/tables
python3 "$d/sharing.py" stage
python3 "$d/replicate.py" stage
ld=stage/local
for g in genera Hylobates Papio Nomascus Aotus Macaca Papio6 Nomascus5 Macaca5; do
    for p in A B; do
        python3 "$d/local.py" "$g" "$p" data "$ld/estimate/fit" "$exe"
        python3 "$d/integrate.py" "${g}_$p" "$ld/estimate/fit" "$ld/integrated/fit" "$exe"
    done
done
for g in north south ape crested smallapes macaques night; do
    for p in A B; do python3 "$d/triplets.py" "$g" "$p" "$ld/estimate/fit" "$ld/triplets/fit" "$exe"; done
done
python3 "$d/matched.py" "$ld"
for g in genera Hylobates Papio6 Nomascus5; do
    for p in A B; do python3 "$d/focus.py" "${g}_$p" "$ld/estimate/fit" "$ld/extended/fit" "$exe"; done
done
python3 "$d/monitor.py" "$ld/extended/fit" "$ld/extended/report"
for k in 1 2 3 4; do
    python3 "$d/full.py" data/joint216 stage/global/estimate/fit "$k" "$exe"
    python3 "$d/full.py" data/joint216 stage/global/integrated/fit "$k" "$exe" --integrate
done
python3 "$d/full_report.py" stage/global
python3 "$d/scaffold.py" stage
python3 "$d/plot_diagnostics.py" stage
for mode in initial long extra; do
    opt=()
    if [[ $mode != initial ]]; then opt=("--$mode"); fi
    nd=stage/models/$mode
    for g in genera Nomascus south southAlt; do
        for m in MSC forward reverse prior; do
            if [[ $mode == long && $m == MSC && $g != southAlt ]]; then continue; fi
            if [[ $mode == extra ]]; then
                case "$g/$m" in genera/reverse|south/forward|south/reverse|southAlt/reverse) ;; *) continue ;; esac
            fi
            python3 "$d/network.py" "$g" "$m" data "$nd/fit" "$exe" "${opt[@]}"
            gzip -n "$nd/fit/$g/$m"*/out.mcmc.txt
        done
    done
    python3 "$d/network_report.py" "$nd/fit" "$nd/report" "${opt[@]}"
done
nd=stage/models/followup
for g in Q18 Q18alt; do
    for m in MSC forward reverse prior; do
        python3 "$d/network.py" "$g" "$m" data "$nd/fit" "$exe" --long
        gzip -n "$nd/fit/$g/$m"*/out.mcmc.txt
    done
done
python3 "$d/network_report.py" "$nd/fit" "$nd/report" --followup
for fig in stage/figures/*.svg; do
    rsvg-convert -w 3200 "$fig" -o "${fig%.svg}.png"
    rsvg-convert -f pdf "$fig" -o "${fig%.svg}.pdf"
done
