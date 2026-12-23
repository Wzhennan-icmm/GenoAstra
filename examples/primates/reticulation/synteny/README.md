# Nine-genome synteny in Papio and Nomascus

[Case 3](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Reticulate-primate-evolution) · [PDF](results/synteny.pdf) · [SVG](results/synteny.svg) · [Blocks](results/blocks.tsv.gz) · [Exact markers](results/anchors.tsv.gz) · [Checksums](results/SHA256SUMS)

This example extends the GenoAstra primate analysis to fragmented assemblies. It uses an exact-marker intersection across nine whole assemblies, GenoAstra's collinear chaining algorithm and SVG engine, and a plotting script tailored to this panel. The tree, D and network analyses in the [parent directory](../README.md) use separate window filters.

## Input data

One assembly per species. We included both focal triplets and three relatives used in the allele-sharing contrasts. All nine compressed FASTAs matched the original inventory. [Source table](../results/tables/provenance.tsv) lists the URLs, accessions and expected hashes. Assembly and specimen substitutions in the phylogenetic tests are kept separate from the structure plot.

| Code | Species | Assembly | Role in the analysis |
|---|---|---|---|
| Panu | *Papio anubis* | GCA_008728515.2 | Baboon chromosome reference |
| Purs | *Papio ursinus* | GCA_963574515.1 | Southern trio |
| Pkin | *Papio kindae* | GCA_963573405.1 | Southern trio |
| Pcyn | *Papio cynocephalus* | GCA_062065600.1 | Southern trio, specimen 1002 |
| Nleu | *Nomascus leucogenys* | GCF_040113115.1 | Gibbon chromosome reference |
| Nsik | *Nomascus siki* | GCA_023783065.1 | Crested gibbon trio, KIZ-2021_17 |
| Nann | *Nomascus annamensis* | GCA_963574525.1 | Buff-cheeked relative |
| Ngab | *Nomascus gabriellae* | GCA_963574555.1 | Crested gibbon trio |
| Ncon | *Nomascus concolor* | GCA_963574845.1 | Crested gibbon trio |

## Verify and redraw

Run these commands from the repository root. The verification uses Python 3.10 or later and the standard library. Export to PNG and PDF uses CairoSVG and system fonts. Changing a font or renderer can affect file hashes. Check the distributed files before rendering.

```bash
cd examples/primates/reticulation/synteny
(cd results && sha256sum -c SHA256SUMS)
python3 verify.py
python3 plot.py
python3 -m pip install cairosvg
python3 export.py
```

## Recompute from the assemblies

Use a clean checkout on x86-64 Linux with GCC, zlib headers, curl, sha256sum and Python. The source downloads total approximately 8 GB. The transient sorted indexes and joint file require several GB of local storage. Each download is verified against its recorded SHA-256 before analysis. Each call to `index.sh` removes the local compressed download after successful indexing. The intermediate binary layout is little-endian. The published tables are portable.

```bash
cd examples/primates/reticulation/synteny
g++ -O3 -std=c++17 scan.cpp -lz -o scan
g++ -O3 -std=c++17 join.cpp -o join
python3 test_join.py
for s in Panu Purs Pkin Pcyn Nleu Nsik Nann Ngab Ncon; do bash index.sh "$s"; done
./join index/Panu.idx index/Purs.idx index/Pkin.idx index/Pcyn.idx index/Nleu.idx index/Nsik.idx index/Nann.idx index/Ngab.idx index/Ncon.idx
python3 chain.py
python3 plot.py
python3 verify.py
```

The recomputation writes the tables and SVG to `results/`. Re-render the PNG and PDF as above. To compare recomputed compressed tables, compare the decompressed content because gzip timestamps vary.

## Marker and block definitions

1. The scanner reads every FASTA record. Ambiguous bases and record boundaries reset the 21-base window. The smaller of the two strand encodings defines the canonical sequence. A deterministic 64-bit mixer selects approximately 1 in 128 keys. We compare the full 42-bit keys and discard every key with multiple occurrences in any assembly.
2. The joint intersection contains 3,054,761 markers. Restricting the two reference records to autosomes retains 3,033,702. Olive baboon chromosome 20 has two records, 20A and 20B. They remain separate. Reference choice determines the order and ascertainment.
3. Traverse the olive baboon coordinates. Break a run at a sequence or relative strand change, an order violation, a step exceeding 1,500 bp or a spread in consecutive start distances exceeding 100 bp across the nine species. Skip a new marker when starts advance by only 1–20 bp in every assembly. Other overlapping steps start a new run. Require at least six disjoint markers and at least 5,000 bp from the first marker start through the last marker end on each native sequence.
4. For each candidate and each of the other eight tracks, run [GenoAstra build_blocks](../../../../scripts/mumsyn.py) against the olive baboon with `max_gap=1500`, `min_block=5000`, `min_alns=6` and `lookback=1`. Require one chain containing every marker on each projection. These are the same markers in all assemblies. Direct comparisons between all 36 pairs are unnecessary for this definition. Prefer higher marker counts and then earlier reference coordinates if intervals overlap on any track. All 26,850 validated candidates survived this step.

The table contains 241,650 native intervals and 448,857 distinct markers. All coordinates are 1-based and inclusive. Marker positions are the smaller native coordinates of the 21-mers, including on reverse strands. A minus sign denotes orientation relative to the olive baboon. Marker spans include intervening sequence. They measure neither nucleotide identity nor proof of one-to-one orthology.

Increasing the minimum span in all nine assemblies to 10, 15 and 20 kb retains 2,504, 337 and 64 blocks, respectively, in the final table. The stricter cutoffs are sensitivity filters on the same markers.

## Figure construction and interpretation

**A. Autosomal distribution.** All anchors qualify in all nine assemblies. The two displayed assemblies provide chromosome coordinates. In each chromosome pair and relative direction, adjacent blocks are grouped by increasing olive baboon position. A group breaks when the gibbon order is inconsistent, a gap exceeds 3 Mb or the absolute difference between the two gaps exceeds 1 Mb. We show groups of at least five blocks. The 170 groups contain 26,689 of the 26,850 blocks. Display envelopes connect the outer endpoints of the group and include gaps. Their widths are unsuitable for estimating base coverage. No blocks are glued across contigs for the nine-species analysis.

The first track follows chromosome number. We order gibbon chromosomes by the median relative location of their blocks along the first track. A prime denotes a gibbon chromosome reversed for display because a majority of its retained blocks have negative orientation. Both rows use a common bp scale. Ribbons use the color of the olive baboon chromosome. The [layout](results/layout.tsv) and [ribbon membership](results/ribbons.tsv) give the display transformations and the block IDs used in each group.

**B. Nine native sequences.** Starting with blocks retained in A, group by all nine sequence identifiers and relative directions. Within each group, start a new region if order changes in any assembly or successive block boundaries are more than 40 kb apart on any track. Among regions with at least three blocks, select the greatest sum of per-block minimum spans across tracks. Break ties with the lowest starting block ID. This intentionally highlights a well-supported region. Its density is not representative of the whole genome. The selection uses no gene-flow statistic.

The selected interval includes five blocks (2394–2398) and 88 markers. White ticks mark the center of each 21-mer. Each row shows one native sequence at the same physical scale. Rows with a minus sign are reversed for display. The [detail table](results/detail.tsv) preserves accession versions, native intervals and strand. Block colors in B distinguish intervals locally. They carry no ancestry assignment.

## Scope

Conserved sequence is easier to retain across the two genera. Fragmented assemblies, unplaced copies, divergence, repetitive DNA and stringent all-track filters can interrupt a block. An uncolored region alone cannot identify a deletion or inversion. These are marker-defined syntenic intervals. The tree comparisons, D tests and conditional MSci fits address different questions with different data subsets. The map cannot identify a donor or recipient.

[Autosome lengths](results/chromosomes.tsv) · [Per-genome totals](results/totals.tsv) · [Plotting code](plot.py) · [Independent table checks](verify.py)
