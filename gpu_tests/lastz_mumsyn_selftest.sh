#!/bin/bash
# Self-test of the LASTZ integration and of mumsyn:
#   1. lastz-mt (parallel) output == single LASTZ process, byte for byte,
#      for the supported output formats and some options
#   2. nucmer --aligner lastz: same delta with 1 and 3 threads, PAF output
#      identical to LASTZ --format=paf, delta coordinates and errors equal
#      to the LASTZ alignments
#   3. mumsyn: 3 genomes, all pairs, plots and report
#   4. nucmer multi-genome mode (--multi, --genome-dir)
#   5. all the alignment methods in the multi-genome mode
#   6. species tree: random loci, MAFFT, IQ-TREE (if installed)
#   7. ASTRAL, gene / site concordance factors, BPP (those installed)
#   8. BUSCO genes in the synteny blocks: classification unit test, then
#      nucmer --busco-lineage / --busco-results (if BUSCO is installed)
#   9. differences between the alignment methods: statistics unit tests,
#      the 7 methods of section 5, mumsyn diff --methods
#  10. genome-specific sequence, new genes and repeats (mumsyn unique): unit
#      tests, then simulated genomes with known specific genes, gene copies,
#      repeat families and novel sequence (miniprot used if installed)
#  11. dot plots (mumsyn dotplot, nucmer --dotplot): unit tests, pairwise
#      nucmer with both engines, delta and PAF, regions, contig layout, run
#      directories (pairs, grid)
#  12. graphical interface (mumsyn-gui): server tests, then the interface
#      driven in headless Chrome (if google-chrome / chromium and node 22)
#  13. alignment files of other programs (mumsyn import, mumsyn dotplot):
#      delta, SAM, BAM, PAF, MAF, BLAST tabular read back as the delta file
#  14. syntenic regions (mumsyn extract, the synteny region page)
#  15. GPU on Windows / WSL 2 (emulated GPU engine, installer, CUDA build)
#  16. batch extraction of syntenic regions (mumsyn extract --regions, the
#      batch panel): sequences and alignment columns checked against the
#      genomes and the delta files
#  17. BLAST (mumsyn blast, the BLAST page): with the stand-in of BLAST+
#      (gpu_tests/blast_stub), and with NCBI BLAST+ when it is installed
#  18. Windows installer (GenoAstra-Setup.exe): its PowerShell scripts checked
#      for Windows PowerShell 5.1, their Linux commands run, the .exe built
#      and checked (if clang and lld are installed); the launcher GenoAstra.exe
#      (its text functions compiled and tested here) and GenoAstra.bat
#  19. start of the interface under WSL (simulated, fake Windows programs):
#      Windows folders with Chinese names, browser, second start, a start
#      while another is starting, a hung interface, errors explained, --check
#  20-22. viewer, server mode, run records and benchmarks
#  23. gpu26: the alignment kernels v0 / v1 / v2 run by groups of threads
#      (gpu_tests/dp_simt_test.cc) against the CPU aligner; output in query
#      order (same bytes for any number of threads, as MUMmer 4.0.1 with one);
#      kernel variants, on-demand router and scheduling by work on emulated
#      GPUs with --gpu-check; --profile tables; the A/B acceptance script;
#      CPU pinning of mumsyn GPU jobs
#
# Usage: lastz_mumsyn_selftest.sh [BUILD_DIR] [THREADS]
#   BUILD_DIR: directory with nucmer, mummer-lastz, lastz-mt, mumsyn (default .)

B=$(cd "${1:-.}" && pwd)
TH=${2:-3}
SRC=$(cd "$(dirname "$0")" && pwd)
W=$(mktemp -d "${TMPDIR:-/tmp}/lastz_selftest.XXXXXX")
trap 'rm -rf "$W"' EXIT
pass=0; fail=0
ok()  { pass=$((pass+1)); printf "  OK    %s\n" "$*"; }
bad() { fail=$((fail+1)); printf "  FAIL  %s\n" "$*"; }

for p in nucmer mummer-lastz lastz-mt mumsyn delta-filter; do
  [ -x "$B/$p" ] || { echo "missing $B/$p"; exit 1; }
done
python3 "$SRC/gen_synteny_genomes.py" pair "$W" || exit 1
cd "$W"

echo "== 1. lastz-mt -t $TH vs single LASTZ process"
cmpl() {
  "$B/mummer-lastz" "t.fa[multiple]" q.fa "$@" > ref.out 2> /dev/null; r1=$?
  "$B/lastz-mt" -t "$TH" --mt-jobs=4 "t.fa[multiple]" q.fa "$@" > mt.out 2> mt.err; r2=$?
  if [ $r1 = 0 ] && [ $r2 = 0 ] && [ -s ref.out ] && cmp -s ref.out mt.out; then ok "$* ($(wc -l < ref.out) lines)"
  else bad "$* (exit $r1/$r2)"; head -3 mt.err; fi
}
for f in general general- "general:name1,zstart1,end1,strand2,score" "general-:number,name1,start1,end1,name2,cigarx" \
         mapping segments paf cigar differences sam sam- maf maf+ maf- axt axt+; do
  cmpl --format=$f
done
cmpl --format=maf --markend
cmpl --format=axt --step=7
cmpl --format=general --notransition --step=20 --chain --gapped
cmpl --format=maf+ --step=3
cmpl --format=paf --strand=minus
cmpl --format=general --queryhsplimit=40
cmpl --format=general --ambiguous=iupac --seed=12of19 --hspthresh=2500

echo "== 2. nucmer --aligner lastz"
sed 's/^>chr1 .*/>chr1/; s/^>scaf.*/>chr3/; s/^>chr4.fa/>chr4/' t.fa > t2.fa
sed 's/^>q1 .*/>q1/; s/^>q2.*/>q2/; s/^>q4.*/>q4/' q.fa > q2.fa
"$B/nucmer" --aligner lastz -t 1 -p n1 --paf n1.paf t2.fa q2.fa 2> n1.err || bad "nucmer -t 1 failed"
"$B/nucmer" --aligner lastz -t "$TH" -p n3 --paf n3.paf t2.fa q2.fa 2> n3.err || bad "nucmer -t $TH failed"
cmp -s n1.delta n3.delta && ok "delta identical with 1 and $TH threads ($(grep -c '^>' n3.delta) records)" || bad "delta differs between 1 and $TH threads"
"$B/mummer-lastz" "t2.fa[multiple]" q2.fa --format=paf > lz.paf
cmp -s lz.paf n3.paf && ok "nucmer --paf identical to LASTZ --format=paf ($(wc -l < lz.paf) alignments)" || bad "PAF differs from LASTZ"
"$B/mummer-lastz" "t2.fa[multiple]" q2.fa --format=general-:name1,zstart1,end1,name2,strand2,zstart2+,end2+,nmismatch,cgap > lz.gen
python3 - <<'EOF' && ok "delta coordinates and errors == LASTZ (mismatches + gap columns)" || bad "delta != LASTZ alignments"
import sys
lz = []
for l in open('lz.gen'):
    n1, zs1, e1, n2, st, zs2, e2, mm, cg = l.split('\t')
    zs1, e1, zs2, e2, mm, cg = map(int, (zs1, e1, zs2, e2, mm, cg))
    q = (zs2 + 1, e2) if st == '+' else (e2, zs2 + 1)
    lz.append((n1, n2, zs1 + 1, e1) + q + (mm + cg,))
dl, cur = [], None
for l in open('n3.delta'):
    if l.startswith('>'):
        a = l[1:].split(); cur = (a[0], a[1]); continue
    f = l.split()
    if len(f) == 7: dl.append(cur + tuple(map(int, f[:5])))
sys.exit(0 if lz and sorted(lz) == sorted(dl) else 1)
EOF
"$B/show-coords" -rcl n3.delta > /dev/null && "$B/show-snps" -C n3.delta > /dev/null && ok "show-coords / show-snps read the delta" || bad "MUMmer tools failed on the delta"

echo "== 3. mumsyn (3 genomes, all pairs)"
python3 "$SRC/gen_synteny_genomes.py" multi syn 0.15 || exit 1
eng=${ENGINE:-lastz}
"$B/mumsyn" run -o syn/out --aligner $eng -t "$TH" --orient auto --formats svg syn/A.fa syn/B.fa syn/C.fa 2> syn/log.txt
if [ $? = 0 ] && [ -s syn/out/report.html ] && [ -s syn/out/plots/karyotype.svg ] && [ -s syn/out/plots/matrix.svg ] \
   && [ $(ls syn/out/plots/dotplot_*__*.svg | wc -l) = 3 ] && [ -s syn/out/plots/dotplot_grid.svg ]; then
  ok "mumsyn run ($eng): report, karyotype, matrix, 3 dot plots and the all-vs-all grid"
else bad "mumsyn run ($eng)"; tail -5 syn/log.txt; fi
python3 - <<'EOF' && ok "synteny blocks recover the simulated rearrangements" || bad "unexpected synteny blocks"
import sys
rows = [l.split('\t') for l in open('syn/out/summary.tsv')][1:]
st = dict(((r[0], r[1]), r) for r in rows)
ok = len(st) == 3
for k, r in st.items():
    ok = ok and float(r[7]) > 90 and float(r[8]) > 90          # block coverage of both genomes
inv = int(st[('A', 'B')][9])                                    # inverted blocks A vs B: chr1 inversion + chr4
ok = ok and inv == 2
sys.exit(0 if ok else 1)
EOF
"$B/mumsyn" plot -o syn/out --reorder auto --color-by chrom --formats svg 2> /dev/null && ok "mumsyn plot (re-draw)" || bad "mumsyn plot"
[ -s syn/out/jcvi/layout ] && [ -s syn/out/jcvi/seqids ] && [ -s syn/out/jcvi/A.B.anchors.simple ] && ok "JCVI files" || bad "JCVI files"

echo "== 4. nucmer multi-genome mode"
mkdir -p gdir && cp syn/A.fa gdir/A.fa && cp syn/B.fa gdir/B.fasta && gzip -c syn/C.fa > gdir/C.fna.gz && echo x > gdir/notes.txt
"$B/nucmer" --genome-dir gdir -t "$TH" -p multi1 2> multi1.log
if [ $? = 0 ] && [ -s multi1/plots/karyotype.svg ] && [ $(tail -n +2 multi1/summary.tsv | wc -l) = 3 ]; then
  ok "nucmer --genome-dir (mummer engine, gzipped genome): 3 pairs and plots"
else bad "nucmer --genome-dir"; tail -5 multi1.log; fi
"$B/nucmer" --multi --aligner lastz --preset fast -t "$TH" --plot-opts "--orient auto --title 'multi test'" -p multi2 \
  X=syn/A.fa Y=syn/B.fa Z=gdir/C.fna.gz 2> multi2.log
if [ $? = 0 ] && grep -q "multi test" multi2/plots/karyotype.svg && grep -q "^X	Y" multi2/summary.tsv; then
  ok "nucmer --multi --aligner lastz with names and --plot-opts"
else bad "nucmer --multi --aligner lastz"; tail -5 multi2.log; fi
"$B/nucmer" --multi --maxmatch -l 25 -t "$TH" -p multi3 syn/A.fa syn/B.fa 2> /dev/null
"$B/nucmer" --maxmatch -l 25 -t 1 -p direct syn/A.fa syn/B.fa 2> /dev/null
python3 "$SRC/norm_delta.py" multi3/pairs/A__B.delta > m3.norm; python3 "$SRC/norm_delta.py" direct.delta > d.norm
cmp -s m3.norm d.norm && ok "nucmer options passed on to each pair (same delta as a direct run)" || bad "options not passed on"

echo "== 5. all the alignment methods in the multi-genome mode"
"$B/nucmer" --multi --aligner all --chain all --lastz-preset fast -t "$TH" -p allm --orient auto --color-by chrom \
  --title "all methods" --max-chroms 10 --formats svg syn/A.fa syn/B.fa syn/C.fa 2> allm.log
rc=$?
nm=$(ls allm/*/mumsyn.json 2> /dev/null | wc -l)
if [ $rc = 0 ] && [ "$nm" = 7 ] && [ $(tail -n +2 allm/methods.tsv | wc -l) = 21 ] && [ -s allm/report.html ]; then
  ok "nucmer --multi --aligner all --chain all: 7 methods x 3 pairs, comparison report"
else bad "all methods ($nm method directories)"; tail -5 allm.log; fi
grep -q "all methods" allm/lastz/plots/karyotype.svg && grep -q -- "--preset fast" allm/lastz/pairs/A__B.log \
  && grep -q -- "--chain minimap2-rmq" "allm/mummer+minimap2-rmq/pairs/A__B.log" \
  && ok "plot options, per-engine presets and collinearity modules passed on" || bad "options not passed on"

echo "== 6. species tree (random loci, MAFFT, IQ-TREE)"
if command -v mafft > /dev/null && { command -v iqtree3 || command -v iqtree2 || command -v iqtree; } > /dev/null; then
  python3 "$SRC/gen_synteny_genomes.py" tree tg 0.3 || exit 1
  "$B/nucmer" --genome-dir tg -t "$TH" -p tree1 --loci 30 --locus-len 500 --tree-opts "--outgroup E" 2> tree1.log
  if [ $? = 0 ] && [ -s tree1/phylo/species_tree.treefile ] && [ $(ls tree1/phylo/loci/*.aln.fa | wc -l) = 30 ]; then
    ok "nucmer --genome-dir --loci 30 --locus-len 500: 30 loci, MAFFT, IQ-TREE"
  else bad "species tree"; tail -5 tree1.log; fi
  python3 - <<'EOF2' && ok "tree topology ((A,B),(C,D),E) recovered" || bad "unexpected tree topology: $(cat tree1/phylo/species_tree.treefile)"
import re, sys
t = open('tree1/phylo/species_tree.treefile').read()
# splits of the unrooted tree: the clades AB and CD
def leaves(s):
    return frozenset(re.findall(r'[A-E](?=[:,)])', s))
clades = set()
stack = []
for i, c in enumerate(t):
    if c == '(':
        stack.append(i)
    elif c == ')':
        clades.add(leaves(t[stack.pop():i + 1]))
alls = frozenset('ABCDE')
splits = set(min(c, alls - c, key=lambda x: (len(x), sorted(x))) for c in clades if 1 < len(c) < 4)
sys.exit(0 if frozenset('AB') in splits and frozenset('CD') in splits else 1)
EOF2
  awk -F'\t' 'NR > 1 && $2 == "C" && $6 == "-"' tree1/phylo/loci.tsv | grep -q . && ok "loci on the inversion of C extracted on the minus strand" || ok "no locus on the inversion of C (random)"
else
  echo "  SKIP  mafft and iqtree2/iqtree3/iqtree not in the PATH"
fi

echo "== 7. ASTRAL, concordance factors and BPP on the same loci"
# the methods whose programs are installed
have() { command -v "$1" > /dev/null; }
IQ=; for p in iqtree3 iqtree2 iqtree; do have $p && IQ=$p && break; done
TM=
have mafft && [ -n "$IQ" ] && TM=concat,cf
have mafft && [ -n "$IQ" ] && { have astral4 || have astral; } && TM=$TM,astral
have mafft && have bpp && TM=$TM,bpp
TM=${TM#,}
if [ -n "$TM" ]; then
  [ -d tg ] || python3 "$SRC/gen_synteny_genomes.py" tree tg 0.3 || exit 1
  "$B/nucmer" --genome-dir tg -t "$TH" -p tree2 --loci 30 --locus-len 500 --outgroup E --tree-methods "$TM" \
    --bpp-burnin 2000 --bpp-nsample 4000 --bpp-sampfreq 2 --bpp-runs 2 --bpp-rate 5e-9 --formats svg 2> tree2.log
  if [ $? = 0 ] && [ -s tree2/phylo/tree.json ] && [ -s tree2/phylo/tree_methods.tsv ]; then
    ok "nucmer --tree-methods $TM"
  else bad "--tree-methods $TM"; tail -5 tree2.log; fi
  python3 - "$TM" <<'EOF2'
import json, sys
t = json.load(open('tree2/phylo/tree.json'))
want = sys.argv[1].split(',')
bad = []
def clades(nw):
    import re
    stack, res = [], set()
    for i, c in enumerate(nw):
        if c == '(':
            stack.append(i)
        elif c == ')':
            res.add(frozenset(re.findall(r'[A-E](?=[:,)#\s])', nw[stack.pop():i + 1])))
    alls = frozenset('ABCDE')
    return set(min(c, alls - c, key=lambda x: (len(x), sorted(x))) for c in res if 1 < len(c) < 4)
for m in want:
    if m not in t['methods']:
        bad.append('no result for ' + m)
        continue
    if m in ('concat', 'astral', 'bpp'):
        cl = clades(t['methods'][m]['newick'])
        if not (frozenset('AB') in cl and frozenset('CD') in cl):
            bad.append('%s: topology %s' % (m, t['methods'][m]['newick']))
if 'cf' in want and 'cf' in t['methods']:
    for b in t['methods']['cf']['branches']:
        if b['gCF'] is None:
            bad.append('cf: no gCF for ' + b['clade'])
if 'bpp' in want and 'bpp' in t['methods']:
    b = t['methods']['bpp']
    if not b['A01']['runs_agree']:
        bad.append('bpp: the A01 runs disagree')
    if not b['A00']['params'] or not any(p['param'] == 'tau' and 'age_myr' in p for p in b['A00']['params']):
        bad.append('bpp: no tau / ages')
rf = [v for v in t['rf'].values() if v]
if rf:
    bad.append('RF > 0 between methods: %s' % t['rf'])
if bad:
    print('\n'.join(bad))
sys.exit(1 if bad else 0)
EOF2
  [ $? = 0 ] && ok "every method recovered ((A,B),(C,D),E), BPP runs agree, gCF / ages computed" || bad "tree methods (see above)"
  case ",$TM," in *,bpp,*)
    ls tree2/phylo/bpp/A01_trees.tsv tree2/phylo/bpp/A00_parameters.tsv tree2/phylo/bpp/bpp_species_tree.nex \
       tree2/phylo/bpp/A01_run2/out.txt > /dev/null 2>&1 && ok "BPP output files" || bad "BPP output files";;
  esac
  case ",$TM," in *,astral,*) ;; *) echo "  SKIP  ASTRAL (astral4 / astral not in the PATH)";; esac
  case ",$TM," in *,bpp,*) ;; *) echo "  SKIP  BPP (bpp not in the PATH)";; esac
else
  echo "  SKIP  mafft with iqtree2/iqtree3/iqtree, astral4/astral or bpp not in the PATH"
fi

echo "== 8. BUSCO genes in the synteny blocks"
python3 "$SRC/busco_categories_test.py" "$B/mumsyn" && ok "classification of the BUSCOs (unit test)" || bad "BUSCO classification"
REAL=0
if command -v busco > /dev/null && [ -n "$BUSCO_LINEAGE" ]; then
  # a real BUSCO with a dataset: the simulated genomes have no real BUSCO
  # gene, so only the command line and the output formats are checked
  LIN=$BUSCO_LINEAGE
  REAL=1
elif command -v busco > /dev/null && busco --version 2>&1 | grep -q "TEST DOUBLE"; then
  # the BUSCO test double locates marker sequences: markers from genome A
  LIN=$W/testmarkers_odb10
  python3 - "$W/syn/A.fa" "$LIN" <<'EOF3'
import os, random, sys
seqs, n, b = [], None, []
for l in open(sys.argv[1]):
    if l.startswith('>'):
        if n: seqs.append((n, ''.join(b)))
        n, b = l[1:].split()[0], []
    else:
        b.append(l.strip())
seqs.append((n, ''.join(b)))
rng = random.Random(5)
os.makedirs(sys.argv[2], exist_ok=True)
with open(os.path.join(sys.argv[2], 'markers.fa'), 'w') as f:
    k = 0
    while k < 120:
        sn, s = rng.choice(seqs)
        p = rng.randrange(0, len(s) - 1200)
        m = s[p:p + 1000]
        if 'N' not in m.upper():
            k += 1
            f.write('>%dat3193\n%s\n' % (100 + k, m))
EOF3
else
  LIN=
fi
if [ -n "$LIN" ]; then
  OFF=--busco-offline; [ $REAL = 1 ] && [ ! -d "$LIN" ] && OFF=
  "$B/nucmer" --genome-dir syn -t "$TH" -p bus --busco-lineage "$LIN" $OFF --formats svg 2> bus.log
  if [ $? = 0 ] && [ -s bus/busco/pairs.tsv ] && [ -s bus/busco/core_syntenic.tsv ] && grep -q "BUSCO 核心基因" bus/report.html \
     && [ -s bus/plots/busco_synteny.svg ]; then
    ok "nucmer --busco-lineage: BUSCO on 3 genomes, tables, figure and report section"
  else bad "nucmer --busco-lineage"; tail -5 bus.log; fi
  if [ $REAL = 0 ]; then
    awk -F'\t' 'NR > 1 && $5 < 90 { bad = 1 } END { exit bad }' bus/busco/pairs.tsv \
      && ok "BUSCOs single-copy in both genomes collinear (>= 90% per pair)" || { bad "collinear BUSCOs"; cat bus/busco/pairs.tsv; }
  fi
  # existing results, no BUSCO run, same tables
  "$B/nucmer" --genome-dir syn -t "$TH" -p bus2 --busco-results "$W/bus/busco/runs" --formats svg 2> bus2.log
  if [ $? = 0 ] && cmp -s bus/busco/pairs.tsv bus2/busco/pairs.tsv && ! grep -q "BUSCO: .* -m genome" bus2.log; then
    ok "nucmer --busco-results (existing BUSCO results, same tables)"
  else bad "--busco-results"; tail -3 bus2.log; fi
  "$B/mumsyn" plot -o bus --busco-min-overlap 0.9 --formats svg 2> bus3.log && [ -s bus/busco/synteny.json ] \
    && ok "mumsyn plot reuses the BUSCO results" || bad "mumsyn plot with BUSCO"
else
  echo "  SKIP  busco not in the PATH (set BUSCO_LINEAGE to a dataset to run BUSCO on the test genomes)"
fi

echo "== 9. differences between the alignment methods (mumsyn diff)"
python3 "$SRC/diff_stats_test.py" "$B/mumsyn" && ok "statistics and a constructed two-method comparison (unit tests)" \
  || bad "diff unit tests"
# the 7 methods of section 5: compared at the end of the run
if [ -s allm/diff/diff_pairs.tsv ] && [ $(tail -n +2 allm/diff/diff_pairs.tsv | wc -l) = 126 ] \
   && [ $(tail -n +2 allm/diff/diff_blocks.tsv | wc -l) = 63 ] && grep -q "方法间差异" allm/report.html \
   && [ -s allm/diff/report.html ] && [ -s allm/diff/diff_matrix.svg ]; then
  ok "7 methods x 3 pairs x 2 directions compared at the end of the run (21 method pairs)"
else bad "diff of the 7 methods"; ls allm/diff 2> /dev/null; fi
python3 - <<'EOF4' && ok "same-engine methods agree (mummer vs mummer+minimap2 >= 95% same mapping)" || bad "agreement of the methods"
import csv
rows = list(csv.DictReader(open('allm/diff/diff_pairs.tsv'), delimiter='\t'))
bad = [r for r in rows if {r['method_1'], r['method_2']} == {'mummer', 'mummer+minimap2'} and float(r['concordance']) < 0.95]
ok = all(0 <= float(r['jaccard']) <= 1 and 0 <= float(r['p_coverage']) <= 1 for r in rows)
raise SystemExit(1 if bad or not ok else 0)
EOF4
"$B/mumsyn" diff -o allm --methods minimap2,lastz --diff-samples 5000 --diff-seed 7 2> diff2.log \
  && [ $(tail -n +2 allm/diff/diff_pairs.tsv | wc -l) = 6 ] && ok "mumsyn diff --methods (2 of the 7 methods)" \
  || { bad "mumsyn diff --methods"; tail -3 diff2.log; }

echo "== 10. genome-specific sequence, new genes and repeats (mumsyn unique)"
python3 "$SRC/unique_test.py" "$B/mumsyn" > unique_test.log && ok "parsing, gaps, intervals, classes (unit tests)" \
  || { bad "unique unit tests"; grep FAIL unique_test.log; }
python3 "$SRC/gen_unique_genomes.py" uq > /dev/null || exit 1
if command -v miniprot > /dev/null; then NP=; MPN=; else NP=--no-protein; MPN=" (miniprot not installed: no protein check)"; fi
"$B/nucmer" --genome-dir uq/genomes -t "$TH" -p un --aligner minimap2 --gff uq/gff --repeats uq/repeats \
  --formats svg 2> un.log
if [ $? = 0 ]; then
  python3 "$SRC/unique_truth_check.py" uq/truth.tsv un/unique $NP > un.check \
    && ok "minimap2: 137 gene classes, repeat families, de novo family, novel sequence = the truth$MPN" \
    || { bad "unique vs the truth (minimap2)"; grep FAIL un.check; }
  grep -q "独有序列" un/report.html && [ -s un/plots/unique_composition.svg ] && [ -s un/plots/unique_genes.svg ] \
    && [ -s un/plots/unique_map.svg ] && [ -s un/plots/unique_repeats.svg ] && [ -s un/unique/A.specific_genes.gff3 ] \
    && [ -s un/unique/A.specific_genes.faa ] && [ -s un/unique/A.private.bed ] \
    && ok "report section, 4 figures, specific genes GFF3 / proteins, private regions BED" \
    || bad "unique report, figures or tables"
else bad "nucmer --gff --repeats"; tail -3 un.log; fi
"$B/nucmer" --genome-dir uq/genomes -t "$TH" -p un2 --gff uq/gff --repeats uq/repeats --no-protein-check \
  --formats svg 2> un2.log && python3 "$SRC/unique_truth_check.py" uq/truth.tsv un2/unique --no-protein > un2.check \
  && ok "mummer engine, --no-protein-check: results = the truth (protein homologs counted as specific)" \
  || { bad "unique (mummer engine)"; grep FAIL un2.check; tail -3 un2.log; }
cp un2/unique/gene_classes.tsv un2.classes.tsv 2> /dev/null
"$B/mumsyn" unique -o un2 -t "$TH" --repeats softmask --no-denovo-repeats --no-protein-check --formats svg 2> un3.log
if [ $? = 0 ] && cmp -s un2.classes.tsv un2/unique/gene_classes.tsv && [ ! -e un2/unique/A.denovo_repeats.tsv ] \
   && python3 -c "
import json, sys
u = json.load(open('un2/unique/unique.json'))
g = u['repeats']['genomes']
sys.exit(0 if all(g[x]['source'] == 'softmask' for x in 'ABC') and 23000 < g['A']['novel_repeat_bp'] < 24100
         and g['B']['private_repeat_bp'] == 0 else 1)"; then
  ok "mumsyn unique: soft-masked repeats, gene annotations of the earlier run kept"
else bad "mumsyn unique --repeats softmask"; tail -3 un3.log; fi
"$B/mumsyn" plot -o un2 --no-unique --formats svg 2> /dev/null && ! grep -q "独有序列" un2/report.html \
  && ok "mumsyn plot --no-unique" || bad "--no-unique"
# the 7 alignment methods of section 5 (no annotation): one result per method, compared
if [ -d allm ]; then
  "$B/mumsyn" unique -o allm -t "$TH" --no-diff --formats svg 2> un4.log
  if [ $? = 0 ] && [ $(tail -n +2 allm/unique_methods.tsv | wc -l) = 21 ] && grep -q "独有序列（各方法）" allm/report.html \
     && [ $(ls allm/*/unique/composition.tsv | wc -l) = 7 ]; then
    ok "mumsyn unique on the 7 methods of section 5 (per-method results, comparison table)"
  else bad "mumsyn unique on 7 methods"; tail -3 un4.log; fi
fi

echo "== 11. dot plots (mumsyn dotplot, nucmer --dotplot)"
python3 "$SRC/dotplot_test.py" "$B/mumsyn" > dotplot_test.log && ok "axes, clipping, regions, layout, delta / PAF (unit tests)" \
  || { bad "dot plot unit tests"; grep FAIL dotplot_test.log; }
"$B/nucmer" -t "$TH" -p dp_mm --dotplot --dotplot-opts "--formats svg" syn/A.fa syn/C.fa 2> dp_mm.log \
  && [ -s dp_mm.delta ] && grep -q ">Chr1<" dp_mm.dotplot.svg && grep -q "opposite strand" dp_mm.dotplot.svg \
  && grep -q "identity (%)" dp_mm.dotplot.svg && grep -q "windows along A" dp_mm.dotplot.svg && [ -s dp_mm.dotplot.html ] \
  && ok "nucmer --dotplot (mummer engine): inversions, local identity panel, alignment tooltips, interactive HTML" \
  || { bad "nucmer --dotplot"; tail -3 dp_mm.log; }
if command -v node > /dev/null && [ -s dp_mm.dotplot.html ]; then
  node "$SRC/dotplot_html_test.js" dp_mm.dotplot.html dp_html "Chr1:1-100k" "c1a" > dp_html.log 2>&1 \
    && ok "interactive HTML (node): zoom, pan, tooltips, region, side panel, vector PDF / SVG / PNG of the view" \
    || { bad "interactive HTML"; grep -v "^ok" dp_html.log | tail -5; }
  grep -q '"fasta":{"x":"[^"]*A.fa","y":"[^"]*C.fa"}' dp_mm.dotplot.html \
    && ok "interactive HTML: FASTA files of the axes recorded (sequence extraction)" || bad "FASTA files in the page"
  node "$SRC/dotplot_seq_test.js" "$SRC/../scripts/dotplot_view.js" > dp_seq.log 2>&1 \
    && ok "sequence extraction (node): FASTA index and ranges (plain, gzip, irregular, CRLF), axis ranges, base alignment" \
    || { bad "sequence functions"; grep -v "^ok" dp_seq.log | tail -5; }
  if command -v qpdf > /dev/null; then qpdf --check dp_html.pdf > /dev/null 2>&1 && ok "PDF of the view passes qpdf --check" || bad "qpdf --check"; fi
else echo "  SKIP  node not in the PATH: interactive HTML page not exercised"; fi
if "$B/nucmer" --aligner minimap2 -t "$TH" -p dp_m2 --paf dp_m2.paf --dotplot \
     --dotplot-opts "--dot-color identity --ref-region Chr1:1-100k --formats svg" syn/A.fa syn/C.fa 2> dp_m2.log; then
  grep -q "identity" dp_m2.dotplot.svg && grep -q "Chr1:1-100k" dp_m2.dotplot.svg && ! grep -q ">c3<" dp_m2.dotplot.svg \
    && ok "nucmer --aligner minimap2 --dotplot --dotplot-opts: identity colors, zoom, other axis restricted" \
    || bad "minimap2 --dotplot options"
  "$B/mumsyn" dotplot dp_m2.paf -p dp_paf --ref-name A --qry-name C --formats svg 2> /dev/null \
    && grep -q "A vs C" dp_paf.svg && ok "mumsyn dotplot on PAF" || bad "mumsyn dotplot PAF"
else echo "  SKIP  minimap2 engine not built"; fi
python3 - <<'PYEOF' || exit 1
import random
random.seed(5)
comp = str.maketrans("ACGT", "TGCA")
seqs, name = {}, None
for l in open("syn/C.fa"):
    if l.startswith(">"):
        name = l[1:].split()[0]
        seqs[name] = []
    else:
        seqs[name].append(l.strip())
out, k = [], 0
for n, parts in seqs.items():
    s = "".join(parts)
    for p in range(0, len(s), 120000):
        piece = s[p:p + 120000]
        if len(piece) > 30000:
            k += 1
            out.append(("ctg%d" % k, piece if random.random() < 0.5 else piece.translate(comp)[::-1]))
random.shuffle(out)
with open("Cfrag.fa", "w") as f:
    for n, s in out:
        f.write(">%s\n%s\n" % (n, s))
PYEOF
"$B/nucmer" -t "$TH" -p dp_frag syn/A.fa Cfrag.fa 2> /dev/null
"$B/mumsyn" dotplot dp_frag.delta --dot-layout auto --delta-filter "-1 -l 5000" --formats svg -p dp_lay 2> dp_lay.log
python3 - <<'PYEOF' && ok "contigs ordered and oriented along the reference (--dot-layout auto, --delta-filter)" \
  || { bad "contig layout"; tail -3 dp_lay.log; }
import re, sys
s = open("dp_lay.svg").read()
segs = []
for d in re.findall(r'<path d="([^"]+)"', s):
    for x0, y0, x1, y1 in re.findall(r"M([\d.]+) ([\d.]+)L([\d.]+) ([\d.]+)", d):
        x0, y0, x1, y1 = map(float, (x0, y0, x1, y1))
        segs.append((abs(x1 - x0), (x1 - x0) * (y0 - y1) > 0))   # SVG y down: up-right = positive slope
tot = sum(l for l, _ in segs)
fwd = sum(l for l, f in segs if f)
sys.exit(0 if tot > 0 and fwd / tot > 0.8 and "(-)" in s else 1)
PYEOF
if [ -d syn/out ]; then
  "$B/mumsyn" dotplot -o syn/out --pairs C:A --grid --dot-blocks --dot-color identity --formats svg 2> dp_run.log \
    && [ -s syn/out/plots/dotplot_C__A.svg ] && [ -s syn/out/plots/dotplot_C__A.html ] && [ -s syn/out/plots/dotplot_grid.svg ] \
    && grep -q 'stroke-dasharray="3 2"' syn/out/plots/dotplot_C__A.svg \
    && ok "mumsyn dotplot -o RUN: swapped pair, synteny blocks, grid" || { bad "mumsyn dotplot -o"; tail -3 dp_run.log; }
  "$B/mumsyn" dotplot -o syn/out --ref-region Chr9 --formats svg 2> /dev/null && ! ls syn/out/plots/dotplot_zoom_* > /dev/null 2>&1 \
    && ok "regions missing from the genomes: pairs skipped" || bad "missing regions"
fi

echo "== 12. graphical interface (mumsyn-gui)"
if [ -x "$B/mumsyn-gui" ]; then
  "$B/nucmer" --features > feat.txt 2>&1 && grep -q "^engines: mummer lastz" feat.txt && grep -q "^gpu: " feat.txt \
    && ok "nucmer --features: $(sed -n 's/^engines: //p' feat.txt)" || bad "nucmer --features"
  python3 "$SRC/gui_server_test.py" "$B/mumsyn-gui" > gui_server.log 2>&1 \
    && ok "server: $(grep -c '^ok' gui_server.log) checks (paths, FASTA, commands, jobs, results, web server)" \
    || { bad "server tests"; grep '^FAIL' gui_server.log | head -5; }
  chrome=$(command -v google-chrome || command -v google-chrome-stable || command -v chromium || command -v chromium-browser || true)
  nodev=$(node -e 'process.stdout.write(String(process.versions.node.split(".")[0]))' 2>/dev/null || echo 0)
  if [ -n "$chrome" ] && [ "$nodev" -ge 22 ]; then
    python3 "$SRC/gen_synteny_genomes.py" multi gui_g 0.2 > /dev/null
    # alignment files for the import page
    (cd gui_g && "$B/nucmer" -t "$TH" --sam-long A_vs_C.sam A.fa C.fa && "$B/nucmer" -t "$TH" --sam-long B_vs_C.sam B.fa C.fa) > /dev/null 2>&1
    port=$((20000 + RANDOM % 20000))
    # BLAST+: the one installed, else the stand-in of the tests (gpu_tests/blast_stub)
    PATH="$PATH:$SRC/blast_stub:$B" "$B/mumsyn-gui" --no-browser --port $port --token selftest --workdir "$W/gui_work" \
      --state-dir "$W/gui_state" > gui_srv.log 2>&1 &
    gpid=$!
    for i in $(seq 1 50); do grep -q "http://" gui_srv.log 2>/dev/null && break; sleep 0.2; done
    url=$(grep -o 'http://[^ ]*' gui_srv.log | head -1)
    # a second start opens the running interface
    "$B/mumsyn-gui" --no-browser --port $((port + 1)) --state-dir "$W/gui_state" > gui_srv2.log 2>&1 \
      && grep -q "已经在运行：$url" gui_srv2.log && ok "one interface per user: a second start points to the running one" \
      || bad "second start: $(cat gui_srv2.log)"
    timeout 1200 node "$SRC/gui_e2e_test.js" "$url" "$W/gui_g" "$W/gui_shots" "$chrome" > gui_e2e.log 2>&1 \
      && ok "interface in headless Chrome: $(grep -c '^ok' gui_e2e.log) checks (files, jobs, results, dot plot PDF, synteny regions, batch extraction, drop, settings)" \
      || { bad "interface in Chrome"; grep '^FAIL' gui_e2e.log | head -5; }
    # the interactive dot plot of the pair job: served by the interface, then as a local file
    files=$(curl -s -H "X-Token: selftest" "${url%%\?*}api/jobs" 2> /dev/null | python3 -c "
import json, sys
for j in json.load(sys.stdin):
    if j['kind'] == 'pair' and j['status'] == 'done' and j['title'] == 'A vs C':
        print(j['files'] + j['name'] + '.dotplot.html', j['outdir'] + '/' + j['name'] + '.dotplot.html'); break" 2> /dev/null)
    if [ -n "$files" ]; then
      set -- $files
      MUMSYN="$B/mumsyn" timeout 1200 node "$SRC/dotplot_view_e2e.js" "${url%%/\?*}$1" "$2" "$W/gui_g/A.fa" "$W/gui_g/C.fa" "$W/view_shots" "$chrome" > view_e2e.log 2>&1 \
        && ok "dot plot page in Chrome: $(grep -c '^ok' view_e2e.log) checks (zoom, overview, region, alignment, sequences checked base by base, base alignment; server and local files; a page holding 300 of 3,000 alignments: zoomed views read from the file; a session saved, drawn by mumsyn dotplot --session, loaded back)" \
        || { bad "dot plot page in Chrome"; grep '^FAIL' view_e2e.log | head -5; }
    else
      bad "dot plot page: no finished pair job"
    fi
    kill $gpid 2> /dev/null; wait $gpid 2> /dev/null
    grep -q "已退出" gui_srv.log && ok "interface stopped cleanly" || bad "interface stop"
  else
    echo "  (no Chrome or Node 22: interface not driven in a browser)"
  fi
else
  bad "missing $B/mumsyn-gui"
fi

echo "== 13. alignment files of other programs (mumsyn import)"
python3 "$SRC/gen_synteny_genomes.py" multi imp_g 0.2 > /dev/null
python3 "$SRC/import_test.py" "$B" imp_g imp_w > import.log 2>&1 \
  && ok "import: $(grep -c '^ok' import.log) checks (SAM, BAM, PAF, MAF, BLAST read back as the delta file; synteny blocks; FASTA files; errors; dotplot)" \
  || { bad "import"; grep '^FAIL\|Error\|error' import.log | head -5; }

echo "== 14. syntenic regions (mumsyn extract, the synteny region page of the interface)"
python3 "$SRC/gen_synteny_genomes.py" multi ext_g 0.2 > /dev/null
python3 "$SRC/extract_test.py" "$B" ext_g ext_w > extract.log 2>&1 \
  && ok "extract: $(grep -c '^ok' extract.log) checks (counterparts of inversions, translocations and blocks; sequences base by base; through a third genome; interface and web API)" \
  || { bad "extract"; grep '^FAIL\|Error\|error' extract.log | head -5; }

echo "== 15. GPU on Windows / WSL 2 (emulated GPU engine, installer, CUDA build)"
bash "$SRC/gpu_windows_test.sh" "$B" ext_g/A.fa ext_g/C.fa gw_w > gpu_windows.log 2>&1 \
  && ok "GPU constraints of Windows: $(grep -c '^ok' gpu_windows.log) checks (kernel time limit, small memory, failing device, gpu-test; same alignments as the CPU)" \
  || { bad "GPU constraints of Windows"; grep '^FAIL' gpu_windows.log | head -5; }
bash "$SRC/install_gpu_test.sh" "$SRC/.." > install_gpu.log 2>&1 \
  && ok "installer, GPU part: $(grep -c '^ok' install_gpu.log) checks (CUDA for the GPU and driver in WSL, no Linux driver, architectures, host compiler, no GPU)" \
  || { bad "installer, GPU part"; grep '^FAIL' install_gpu.log | head -5; }
bash "$SRC/cuda_compile_check.sh" > cuda_compile.log 2>&1; rc=$?
if [ $rc = 77 ]; then echo "  skip  CUDA source check (no clang++)"
elif [ $rc = 0 ]; then ok "CUDA engine compiled with clang: device code for $(grep -c '^ok   device' cuda_compile.log) GPU generations, host code"
else bad "CUDA engine compile check"; grep -A5 '^FAIL' cuda_compile.log | head -12; fi
bash "$SRC/cuda_build_check.sh" "$SRC/.." cuda_build ext_g/A.fa ext_g/C.fa > cuda_build.log 2>&1; rc=$?
if [ $rc = 77 ]; then echo "  skip  CUDA build check (no clang++)"
elif [ $rc = 0 ]; then ok "CUDA build (stand-in toolkit): configure --enable-cuda, nvcc options, nucmer --gpu-info, --gpu without a device"
else bad "CUDA build check"; grep '^FAIL' cuda_build.log | head -5; fi

echo "== 16. batch extraction of syntenic regions (mumsyn extract --regions, the batch panel of the interface)"
python3 "$SRC/extract_batch_test.py" "$B" ext_g ext_w > extract_batch.log 2>&1 \
  && ok "batch extraction: $(grep -c '^ok' extract_batch.log) checks (BED, GFF3, GTF, lists; sequences base by base; every alignment column against the delta files, also through a third genome; options; interface and web API)" \
  || { bad "batch extraction"; grep '^FAIL' extract_batch.log | head -5; }

echo "== 17. BLAST (mumsyn blast, the BLAST page of the interface)"
python3 "$SRC/blast_test.py" "$B" ext_g ext_w > blast.log 2>&1 \
  && ok "BLAST with the stand-in of BLAST+: $(grep -c '^ok' blast.log) checks (DNA / RNA queries, databases made once, options, loci of exons, every HSP against the query and the genome; interface and web API)" \
  || { bad "BLAST (stand-in)"; grep '^FAIL' blast.log | head -5; }
if command -v blastn > /dev/null && command -v makeblastdb > /dev/null; then
  BLAST_REAL=1 python3 "$SRC/blast_test.py" "$B" ext_g ext_w > blast_real.log 2>&1 \
    && ok "BLAST with NCBI BLAST+ $(blastn -version 2> /dev/null | head -1 | sed 's/^blastn: *//'): $(grep -c '^ok' blast_real.log) checks" \
    || { bad "BLAST (NCBI BLAST+)"; grep '^FAIL' blast_real.log | head -5; }
else
  echo "  skip  NCBI BLAST+ not installed: checked with the stand-in only"
fi

echo "== 18. Windows installer (GenoAstra-Setup.exe)"
python3 "$SRC/win_setup_test.py" "$SRC/.." win_setup > win_setup.log 2>&1 \
  && ok "Windows installer: $(grep -c '^ok' win_setup.log) checks (PowerShell 5.1 syntax of the wizard and the uninstaller, unpacking, dependencies as root, build, uninstall$(grep -q '^skip GenoAstra-Setup' win_setup.log && echo '; .exe not built: no clang / lld' || echo '; the .exe: GUI program, imports, resources, embedded files'))" \
  || { bad "Windows installer"; grep '^FAIL' win_setup.log | head -5; }

echo "== 19. start of the interface under WSL (the shortcut GenoAstra)"
python3 "$SRC/wsl_launch_test.py" "$B" wsl_launch > wsl_launch.log 2>&1 \
  && ok "start under WSL: $(grep -c '^ok' wsl_launch.log) checks (Windows folders with Chinese names whatever the code page, login environment, browser opened once Windows reaches the interface, second start, a start while another one is starting, a hung interface replaced, errors explained in Chinese and logged, --check)" \
  || { bad "start under WSL"; grep '^FAIL' wsl_launch.log | head -5; }

echo "== 20. standalone viewer (GenoAstra-Viewer.html: one file opened in a browser on Windows, macOS or Linux)"
nodev=$(node -e 'process.stdout.write(String(process.versions.node.split(".")[0]))' 2>/dev/null || echo 0)
if [ "$nodev" -ge 18 ]; then
  node "$SRC/viewer_core_test.js" "$B" ext_g viewer_core > viewer_core.log 2>&1 \
    && ok "viewer, its core in Node.js: $(grep -c '^ok' viewer_core.log) checks (gzip and bgzip in JavaScript against zlib; PAF, delta, SAM, BAM, BLAST tables, compressed or not, read as the same alignments; dot plot data equal to mumsyn dotplot, also for more alignments than a page holds; zoomed views equal to a scan of all the alignments; sessions drawn by mumsyn dotplot --session; positions mapped as by mumsyn extract; counterparts of regions; ZIP files)" \
    || { bad "viewer core"; grep '^FAIL' viewer_core.log | head -5; }
  chrome=$(command -v google-chrome || command -v google-chrome-stable || command -v chromium || command -v chromium-browser || true)
  if [ -n "$chrome" ] && [ "$nodev" -ge 22 ]; then
    node "$SRC/viewer_e2e.js" "$B" ext_g viewer_e2e "$chrome" > viewer_e2e.log 2>&1 \
      && ok "viewer in Chrome, opened as a file: $(grep -c '^ok' viewer_e2e.log) checks (import, dropped files, renamed genomes, zoom from mouse, Firefox and trackpads, regions and alignments extracted base by base, base alignment, PDF / SVG / PNG, batch extraction and its downloads, sequences dialog, example data, 400,000 alignments and their zoomed views, narrow window, browsers without <dialog>)" \
      || { bad "viewer in Chrome"; grep '^FAIL' viewer_e2e.log | head -5; }
  else
    echo "  skip  viewer in a browser: no Chrome / Chromium, or Node.js older than 22"
  fi
else
  echo "  skip  viewer: its tests need Node.js 18 or newer"
fi

echo "== 21. the interface on a server (mumsyn-gui --server: ssh, the files of the server in the viewer)"
if [ "$nodev" -ge 18 ]; then
  chrome=$(command -v google-chrome || command -v google-chrome-stable || command -v chromium || command -v chromium-browser || true)
  [ -n "$chrome" ] && [ "$nodev" -ge 22 ] || chrome=-
  node "$SRC/server_view_e2e.js" "$B" ext_g server_view "$chrome" > server_view.log 2>&1 \
    && ok "interface on a server: $(grep -c '^ok' server_view.log) checks (the ssh command and addresses; access token, host names; pieces of files compressed on the way; sequences of FASTA files (.fai, plain, gzip) read by the server; state folder for the user only$([ "$chrome" != - ] && echo "; in Chrome through http://localhost: files of the server listed and opened, dot plot, batch extraction base by base, a job opened in the viewer"); --background, --stop, --host 0.0.0.0)" \
    || { bad "interface on a server"; grep '^FAIL' server_view.log | head -5; }
  [ "$chrome" = - ] && echo "  skip  the viewer of the server in a browser: no Chrome / Chromium, or Node.js older than 22"
else
  echo "  skip  interface on a server: its test needs Node.js 18 or newer"
fi

echo "== 22. run records, simulated pairs and benchmarks, index cache, breakpoints, region status, divergence loci"
python3 "$SRC/records_test.py" "$B" records "$TH" > records.log 2>&1 \
  && ok "$(grep -c '^ok' records.log) checks (mumsyn simulate; run_manifest.json with the checksums of the inputs, run_steps.tsv with time and memory; reuse and re-alignment; --index-cache; breakpoint intervals against the simulated truth; precision, status and flank anchors of extracted regions; mumsyn bench; divergence loci of two methods)" \
  || { bad "run records, benchmarks, breakpoints"; grep '^FAIL\|Error' records.log | head -5; }

echo "== 23. gpu26: alignment kernels, output order, on-demand router, scheduling, profile, A/B script, CPU pinning"
ROOT=$(cd "$SRC/.." && pwd)
if command -v g++ > /dev/null && [ "$(uname -m)" = x86_64 ] && \
   printf '#include <barrier>\nint main() { std::barrier<> b(1); b.arrive_and_wait(); }\n' | g++ -std=c++20 -x c++ -fsyntax-only - 2> /dev/null; then
  if g++ -std=c++20 -O2 -pthread -DMGPU_HOST_SIMT -I"$ROOT/include" "$SRC/dp_simt_test.cc" "$ROOT/src/tigr/sw_align.cc" \
       "$ROOT/src/tigr/tigrinc.cc" -o dp_simt_test > dp_simt_build.log 2>&1; then
    ./dp_simt_test 36 11 > dp_simt.log 2>&1 \
      && ok "alignment kernels run by groups of 32, 64 and 128 threads (barriers and warp shuffles, threads in random order) against the CPU aligner: $(tail -1 dp_simt.log | sed 's/^ok: //')" \
      || { bad "alignment kernels run by groups of threads"; grep FAIL dp_simt.log | head -5; }
  else
    bad "build of gpu_tests/dp_simt_test.cc"; tail -5 dp_simt_build.log
  fi
else
  echo "  skip  alignment kernels run by groups of threads: needs g++ with C++20 <barrier> (GCC 11 or newer) on x86-64"
fi
python3 "$SRC/gen_test_genomes.py" g26 1500000 0.03 7 > /dev/null 2>&1
nq=$(grep -c '^>' g26.qry.fa)
"$B/nucmer" -t 1 -p g26_t1 g26.ref.fa g26.qry.fa 2> /dev/null && "$B/nucmer" -t "$TH" -p g26_tn g26.ref.fa g26.qry.fa 2> /dev/null \
  && MUMMER_ORDERED_MEM=0 "$B/nucmer" -t "$TH" -p g26_spill g26.ref.fa g26.qry.fa 2> /dev/null \
  && "$B/nucmer" -t "$TH" --unordered -p g26_un g26.ref.fa g26.qry.fa 2> /dev/null \
  && cmp -s g26_t1.delta g26_tn.delta && cmp -s g26_t1.delta g26_spill.delta \
  && [ "$(python3 "$SRC/norm_delta.py" g26_un.delta | md5sum)" = "$(python3 "$SRC/norm_delta.py" g26_t1.delta | md5sum)" ] \
  && ok "output in the order of the query file ($nq sequences): -t 1 and -t $TH give the same bytes, also through the temporary file; --unordered the same records" \
  || bad "output in the order of the query file"
ref1=$(md5sum < g26_t1.delta)
g26fail=""
for v in "v0|--gpu-dp-kernel v0" "v1|--gpu-dp-kernel v1" "v2|--gpu-dp-kernel v2" "v2 small on-chip|--gpu-dp-kernel v2" \
         "route cpu|--gpu-route cpu" "route auto|--gpu-route auto" "schedule work, 3 devices|--gpu-schedule work --gpu-devices 0,1,2" \
         "auto + work + v2|--gpu-route auto --gpu-schedule work --gpu-dp-kernel v2"; do
  name=${v%%|*}; opt=${v#*|}
  envs=""; [ "$name" = "v2 small on-chip" ] && envs="MUMMER_GPU_EMU_ONCHIP=small"
  env $envs "$B/nucmer" --gpu-emulate --gpu-check --gpu-stats -t "$TH" $opt -p g26_gpu g26.ref.fa g26.qry.fa 2> g26_gpu.err
  cf=$(grep -o "check failures [0-9]*" g26_gpu.err | awk '{print $3}')
  if [ "$(md5sum < g26_gpu.delta)" != "$ref1" ] || [ "$cf" != 0 ]; then g26fail="$g26fail $name"; fi
done
[ -z "$g26fail" ] && ok "emulated GPU with --gpu-check: kernels v0, v1, v2 (also with an on-chip capacity of 8 nodes), router cpu and auto, scheduling by work on 3 devices: the bytes of the CPU output, no check failure" \
  || bad "emulated GPU variants:$g26fail"
"$B/nucmer" --gpu-emulate -t "$TH" --profile g26_prof -p g26_prof g26.ref.fa g26.qry.fa 2> /dev/null
if [ -s g26_prof.records.tsv ] && [ "$(grep -vc '^#' g26_prof.records.tsv)" = "$nq" ] && [ -s g26_prof.dp_classes.tsv ] \
   && [ -s g26_prof.devices.tsv ] && grep -q "longest sequences" g26_prof.summary.txt && cmp -s g26_prof.delta g26_t1.delta; then
  ok "--profile: records.tsv ($nq sequences), dp_classes.tsv, devices.tsv, summary.txt; same output"
else
  bad "--profile tables"
fi
python3 "$SRC/gpu_ab_bench.py" -o g26_ab --ref g26.ref.fa --qry g26.qry.fa --variant v0="$B/nucmer --gpu-emulate --gpu-dp-kernel v0" \
  --variant v1="$B/nucmer --gpu-emulate" --common "-t $TH --gpu-stats" --rounds 2 --warmup 1 --baseline "$B/nucmer -t $TH" \
  --check > g26_ab.log 2>&1 && grep -q "baseline: yes" g26_ab.log \
  && ok "A/B acceptance script (gpu_ab_bench.py): warm-up, rounds in alternate order, record signatures equal to the CPU baseline, --gpu-check runs" \
  || { bad "A/B acceptance script"; tail -5 g26_ab.log; }
python3 - "$ROOT/scripts/mumsyn.py" > g26_pin.log 2>&1 <<'PYEOF' && ok "CPU pinning of the GPU jobs of mumsyn: CPUs next to each GPU, shared ones split, --cpu-sets, PCI address of nucmer --gpu-info" || { bad "CPU pinning of mumsyn"; cat g26_pin.log; }
import importlib.util, os, sys
spec = importlib.util.spec_from_file_location("mumsyn", sys.argv[1]); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
os.sched_getaffinity = lambda pid: set(range(192))
loc = {0: list(range(24, 48)) + list(range(120, 144)), 1: list(range(48, 72)) + list(range(144, 168))}
assert m.plan_cpu_pinning(["0", "1"], "auto", None, local=loc) == {"0": "24-47,120-143", "1": "48-71,144-167"}
assert m.plan_cpu_pinning(["0", "1"], "auto", None, local={0: list(range(48)), 1: list(range(48))}) == {"0": "0-23", "1": "24-47"}
assert m.plan_cpu_pinning(["0", "1"], "none", "24-39;48-63") == {"0": "24-39", "1": "48-63"}
assert m.plan_cpu_pinning(["0", "1"], "none", None, local=loc) == {}
assert m.plan_cpu_pinning(["0", "1"], "auto", None, local={0: [1, 2]}) == {}
info = "GPU0: NVIDIA RTX A6000 | cc 8.6 | pci 0000:3B:00.0 | memory 48677 MiB | free 48000 MiB | kernels ok\n"
assert m.parse_gpu_info(info)["devices"][0]["pci"] == "0000:3B:00.0"
assert m.parse_cpu_list("0-3,8,10-11") == [0, 1, 2, 3, 8, 10, 11] and m.format_cpu_list([0, 1, 2, 3, 8, 10, 11]) == "0-3,8,10-11"
print("ok")
PYEOF

echo "passed $pass, failed $fail"
[ $fail = 0 ]
