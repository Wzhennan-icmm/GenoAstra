#!/usr/bin/env bash
# In a fresh checkout of the GenoAstra plant test branch. Requires Python >=3.11, GNU Make, MAFFT, IQ-TREE 2, BLAST+, curl.
set -euo pipefail
for x in runs run input nuclear tables screen result leave_out figures; do
    if [[ -e $x ]]; then echo "Use a fresh work directory, found $x" >&2; exit 1; fi
done
touch aclocal.m4 configure config.h.in Makefile.in
find src tests -name '*_cmdline.hpp' -exec touch {} +
bash configure --enable-minimap2 --disable-shared CFLAGS='-O2 -g0' CXXFLAGS='-O2 -g0 -DNDEBUG'
make -j4 nucmer delta-filter mumsyn genoastra
export PATH="$PWD:$PATH"
python3 -u bench/prepare.py
python3 -u bench/pair.py Osat Oruf
python3 -u bench/pair.py Osat Oniv
python3 -u bench/pair.py Osat Obar
python3 -u bench/pair.py Osat Ogla
python3 -u bench/pair.py Osat Oglu
python3 -u bench/pair.py Osat Olon
python3 -u bench/pair.py Osat Omer
python3 -u bench/pair.py Osat Opun
python3 -u bench/pair.py Osat Obra
python3 -u bench/pair.py Osat Lper
python3 -u bench/pair.py Oruf Oniv
python3 -u bench/pair.py Oniv Obar
python3 -u bench/pair.py Obar Ogla
python3 -u bench/pair.py Ogla Oglu
python3 -u bench/pair.py Oglu Olon
python3 -u bench/pair.py Olon Omer
python3 -u bench/pair.py Omer Opun
python3 -u bench/pair.py Opun Obra
python3 -u bench/pair.py Obra Lper
python3 -u bench/combine.py
python3 scripts/genoastra.py tree -o run --tree-ref Osat --loci 100 --locus-len 1000 --seed 37 --strict-loci --locus-min-gap 10000 --max-n-frac 0 --tree-msa locus --tree-methods concat --outgroup Lper --iqtree-model GTR+G --bootstrap 1000 --formats svg --block-gap 250000 --min-block 100000 -t 4
python3 -u bench/fit.py
python3 -u bench/prepare.py --full
python3 -u bench/audit.py run/phylo input screen --ref Osat --threads 4
python3 -u bench/fit.py --screen
python3 -u bench/fit.py --context
python3 -u bench/chromosomes.py
PYTHONPATH=. python3 -u bench_tables.py
sites=$(python3 -c 'import json;print(json.load(open("result/strict/info.json"))["sites"]["length"])')
nloci=$(python3 -c 'import json;print(json.load(open("result/strict/info.json"))["loci"])')
python3 bench/plot.py --tables tables --out figures --min-aligned 250000 --loci "$nloci" --sites "$sites" --model GTR+G --pdf
python3 bench/plot.py --tables tables --out figures/all --only synteny --pdf
for set in strict no_competition supported block block_same; do
    mkdir -p "tables/$set"
    cp tables/assemblies.tsv tables/summary.tsv "result/$set/tree.nwk" "tables/$set/"
    read -r n m < <(python3 -c 'import json,sys; g=json.load(open(sys.argv[1]));print(g["loci"],g["sites"]["length"])' "result/$set/info.json")
    python3 bench/plot.py --tables "tables/$set" --out "figures/$set" --only tree --loci "$n" --sites "$m" --model GTR+F+G4 --pdf
done
