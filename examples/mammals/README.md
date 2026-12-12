# Chromosome synteny across five mammals

[中文教程](README.zh-CN.md) · [Full SVG](synteny.svg) · [Human chromosome 2](chr2.svg) · [Block coordinates](tables/blocks.tsv) · [Counts](tables/summary.tsv)

Which parts of human chromosome 2 line up with two separate chromosomes in chimpanzee? How does the pattern change when you follow the human track down to mouse? These figures use nucleotide alignments computed by GenoAstra 4.0.1-gpu26. No gene models or precomputed chain files are needed.

![Chromosome tracks for macaque, gorilla, chimpanzee, human and mouse linked by nucleotide synteny blocks](synteny.svg)

## Reading the plot

Each bar is one chromosome. All five tracks use the same scale. Ribbons join adjacent rows only. The four comparisons are independent pairwise alignments, so a continuous color across five rows need not represent a single orthologous locus. Each ribbon spans the outer endpoints of a chain of alignments and can include gaps. Its width does not measure the number of genes, percent identity or bases aligned.

The first row assigns a color to each macaque chromosome. GenoAstra propagates the predominant overlapping color from each row to the next. Gray indicates a block with no color to inherit. Outlines mark reverse orientation relative to the displayed assemblies. The outer two tracks are reordered by synteny to reduce crossings. No chromosomes are reverse complemented for display.

### A closer look at human chromosome 2

![Synteny from gorilla 2A and 2B through chimpanzee 2A and 2B to human chromosome 2](chr2.svg)

Six blocks link human chromosome 2 to chimpanzee 2A and two link it to 2B. For example, one block spans human chr2 positions 113,669,985–242,105,657 and chimpanzee chr2B positions 51,439–128,729,229. In the full view, hg38 chr2 has 21 blocks linked to mouse chromosomes 1, 2, 5, 6, 11, 12 and 17. The detail view uses the same primate blocks as the overview, with a new two-color key starting on gorilla 2A and 2B. Follow links through chimpanzee. There is no direct human–gorilla alignment in this example. This view alone cannot identify a fusion breakpoint.

## Replot from the saved tables

Run from the root of the source checkout with Python 3.9 or later. Only the standard library and GenoAstra's [plotting module](../../scripts/mumsyn.py) are needed to replot the checked-in tables.

```bash
python3 examples/mammals/plot.py --out mammal-plots
```

Open `mammal-plots/synteny.svg` or `mammal-plots/chr2.svg` in a browser and hover over a ribbon for coordinates. The `jcvi/` folder contains BED markers, anchors, sequence IDs and layout for optional use with JCVI. These markers denote block ends, not annotated genes. The example calls GenoAstra's `plot_karyotype` with centered tracks, an extended palette and abbreviated labels. The SVG formatting step keeps the native ribbon paths intact.

## Assemblies and results

The overview spans 112 chromosomes and 645 blocks. The 16 blocks in the detail view are a subset of those 645.

The assembly links below point to the UCSC Genome Browser downloads. For each assembly the script checks the compressed FASTA's MD5 against the value recorded from UCSC's `md5sum.txt`. The analysis covers all named autosomes and X. It excludes Y, mitochondrial sequences, unplaced and unlocalized scaffolds and alternate loci. See the [chromosome lengths](tables/chromosomes.tsv) and the [exact commands, FASTA MD5 and uncompressed coordinate PAF SHA-256](tables/provenance.tsv).

| Species | Assembly | UCSC | Chromosomes | Length (bp) |
|---|---|---:|---:|---:|
| Human (*Homo sapiens*) | GRCh38 | [hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/) | 23 | 3,031,042,417 |
| Chimpanzee (*Pan troglodytes*) | Clint_PTRv2 | [panTro6](https://hgdownload.soe.ucsc.edu/goldenPath/panTro6/bigZips/) | 24 | 2,806,264,745 |
| Gorilla (*Gorilla gorilla gorilla*) | Kamilah_GGO_v0 | [gorGor6](https://hgdownload.soe.ucsc.edu/goldenPath/gorGor6/bigZips/) | 24 | 2,757,155,739 |
| Rhesus macaque (*Macaca mulatta*) | Mmul_10 | [rheMac10](https://hgdownload.soe.ucsc.edu/goldenPath/rheMac10/bigZips/) | 21 | 2,842,222,659 |
| Mouse (*Mus musculus*) | GRCm39 | [mm39](https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/) | 20 | 2,631,958,877 |

| Target | Query | Primary | Retained | Blocks | Forward | Reverse |
|---|---|---:|---:|---:|---:|---:|
| gorGor6 | rheMac10 | 72,866 | 30,101 | 124 | 63 | 61 |
| panTro6 | gorGor6 | 13,431 | 9,730 | 109 | 72 | 37 |
| hg38 | panTro6 | 10,952 | 8,132 | 88 | 63 | 25 |
| hg38 | mm39 | 153,304 | 65,558 | 324 | 164 | 160 |

“Primary” counts alignments of query tiles. “Retained” counts alignments after mapping quality and length filters, before chaining. Forward and reverse refer to retained blocks. The human–mouse and primate comparisons use different settings. Counts are for reproducing the display, not a quantitative measure of evolutionary distance or genome-wide coverage.

## Recompute from FASTA

Use Linux x86-64 with SSE4.1, Python 3.11 or later, `curl`, GNU Make, a C++17 compiler, Perl and zlib development headers. Start in the source root. The CPU example builds GenoAstra's `nucmer` with its bundled minimap2. No GPU or separate minimap2 installation is needed. Allow space for about 5 GB of compressed downloads plus extracted chromosomes, query tiles and temporary alignments. The loop below runs sequentially and retains intermediate files. Use separate working directories if parallelizing.

With workflow access, you can also open [Five-genome synteny example](https://github.com/Wzhennan-icmm/GenoAstra/actions/workflows/mammals.yml) and choose **Run workflow**. Download `mammal-synteny` for the SVGs, tables and JCVI inputs.

```bash
# Use the generated configure files and parser shipped with this checkout.
touch aclocal.m4 configure config.h.in Makefile.in src/umd/nucmer_cmdline.hpp
bash configure --enable-minimap2 --disable-shared CFLAGS='-O2 -g0' CXXFLAGS='-O2 -g0 -DNDEBUG'
make -j4 nucmer
python3 scripts/genoastra.py --version
root="$PWD"
mkdir -p mammal-work
cd mammal-work
for pair in hg38-mm39 hg38-panTro6 panTro6-gorGor6 gorGor6-rheMac10
do
  python3 "$root/examples/mammals/align.py" "$pair" --nucmer "$root/nucmer" --threads 4 || exit 1
done
python3 "$root/examples/mammals/blocks.py" results --out tables
python3 "$root/examples/mammals/plot.py" --tables tables --out plots
```

### What the scripts do

1. [align.py](align.py) indexes the full selected target and splits the query into consecutive, non-overlapping tiles, including the last partial tile of each chromosome. In each primate pair, both assemblies keep their original FASTA letters. In the human–mouse comparison, lowercase a/c/g/t in both assemblies are changed to N. The run uses `--primary-only` per query tile. One tile can yield multiple alignments. Matches crossing tile boundaries can split. This procedure does not enforce a reciprocal one-to-one mapping.
2. The script restores chromosome coordinates using the tile offset on the forward query sequence on both strands. It saves the 12 required PAF fields (zero-based, half-open), the exact command and chromosome lengths. The compact PAF omits the CIGAR and is intended for plotting.
3. [blocks.py](blocks.py) filters the PAF, reads it with GenoAstra's `read_paf`, then calls `build_blocks` separately for each chromosome pair and orientation. [plot.py](plot.py) renders the retained chains and exports JCVI input.

| Target → query | Preset | Query tile | Extra engine options |
|---|---|---|---|
| hg38 → panTro6 | `asm10` | 1 Mb | `-k 19 -w 75 -f 12 -g 5000 -r 500,10000` |
| panTro6 → gorGor6 | `asm10` | 1 Mb | `-k 19 -w 75 -f 12 -g 5000 -r 500,10000` |
| gorGor6 → rheMac10 | `asm20` | 1 Mb | `-k 19 -w 75 -f 12 -g 5000 -r 500,10000` |
| hg38 → mm39 | `asm20` | 2 kb | `-k 14 -w 15 -f 75 -g 1000 -r 200,1000 -m 35 -s 120 -A 2 -B 4 -O 8,24 -E 2,1` |

All comparisons require MAPQ ≥20 (excluding the unavailable value 255), a maximum gap of 1 Mb on both sides and a block span ≥1 Mb on each side. For primate pairs, individual alignments must span ≥20 kb on both sides. Each block needs at least three alignments and ≥500 kb of summed target span. For human–mouse, the corresponding thresholds are 250 bp, 10 alignments and 10,000 bp. For the sparser human–mouse anchors, the example calls `build_blocks` twice. The first pass requires ≥2 alignments, a span of ≥1 kb on both sides and a maximum gap of 100 kb. The second pass chains at least three of these local blocks. Final support, aligned length and identity are computed from the original alignments.

The distinction between alignment and block span matters most in this row. For the 324 human–mouse blocks the supporting alignments sum to 35.82 Mb on the human side, while their outer block spans sum to 1,518.16 Mb. Neither sum is unique coverage. The ribbons show large-scale order inferred from conserved segments.

In [blocks.tsv](tables/blocks.tsv), `r, rs, re` are the target chromosome, start and end. `q, qs, qe` describe the query. Both use **one-based inclusive** coordinates with start ≤ end. The relative direction is stored in `strand`. `n` counts supporting alignments. `aligned` sums their target spans and may count overlaps. `idy` is the target-span-weighted mean PAF identity (%), not the identity of the full ribbon span.

### Run provenance

The [primate jobs](https://github.com/Wzhennan-icmm/GenoAstra/actions/runs/48991969657) and [human–mouse job](https://github.com/Wzhennan-icmm/GenoAstra/actions/runs/48993066611) used the same GenoAstra source as [v4.0.1-gpu26](https://github.com/Wzhennan-icmm/GenoAstra/releases/tag/v4.0.1-gpu26). Two exploratory human–mouse runs with longer tiles were excluded. The 1 Mb trial had no records at MAPQ ≥20 and a [50 kb trial](https://github.com/Wzhennan-icmm/GenoAstra/actions/runs/48992571008) had too few to form megabase-scale blocks with the original filters. The tables in this directory are sufficient for redrawing both plots after the temporary workflow artifacts expire.
