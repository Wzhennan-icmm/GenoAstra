# Genome-wide synteny in papionins and gibbons

[Case 3](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Reticulate-primate-evolution#genome-synteny) · [Vector PDF](results/multi.pdf) · [Editable SVG](results/multi.svg) · [Nucleotide coordinates](results/segments.tsv) · [Source assemblies](panel.tsv) · [Output hashes](results/SHA256SUMS)

GenoAstra draws one path through nine native chromosome tracks for each shared block. The map reuses the [Case 2 workflow](../../multispecies/) and the [60-taxon maximum-likelihood tree](../../conflict/results/trees/sixty/concat.nwk). The tree determines display order only. The structural panel has different sampling and inference targets from the [allele-sharing and network tests](../README.md).

![Shared chromosome blocks across five papionins and four gibbons](results/multi.png)

## Taxa and sequence sets

The map retains the two original chromosome references, adds a second *Papio* species, a gelada and two macaques, and samples all four gibbon genera. The other seven species in the [earlier close-relative comparison](../synteny/) had scaffold or contig assemblies in that panel. We used the chromosome assemblies of *Papio papio* and *Theropithecus gelada* in place of the contig versions of these species used in the network study. This figure cannot localize introgressed tracts in the original individuals.

| Species | Assembly | Records | Track length (Mb) | Primary nuclear assembly represented |
|---|---|---:|---:|---:|
| *Papio anubis* | [GCA_008728515.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_008728515.2/) | 23 | 2741.6 | 95.5% |
| *Papio papio* | [GCA_028645565.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_028645565.1/) | 21 | 2443.9 | 84.0% |
| *Theropithecus gelada* | [GCA_028533075.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_028533075.1/) | 21 | 2568.4 | 89.2% |
| *Macaca mulatta* | [GCF_049350105.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_049350105.2/) | 22 | 3115.1 | 100.0% |
| *Macaca nemestrina* | [GCF_043159975.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_043159975.1/) | 22 | 3060.6 | 98.2% |
| *Nomascus leucogenys* | [GCF_040113115.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_040113115.1/) | 27 | 2971.3 | 96.8% |
| *Hoolock leuconedys* | [GCA_047372625.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_047372625.1/) | 19 | 2760.6 | 100.0% |
| *Symphalangus syndactylus* | [GCF_028878055.3](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_028878055.3/) | 26 | 3262.9 | 100.0% |
| *Hylobates pileatus* | [GCA_021498465.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_021498465.1/) | 22 | 2825.5 | 99.1% |

The 203 records sum to 25,749,940,611 bp. We include chromosome and linkage-group sequences in the primary nuclear assembly, including sex chromosomes when available. Olive baboon chromosome 20 is represented by two separately placed records, VSMJ02000020.1 and VSMJ02000021.1. These correspond to 20A and 20B in the FASTA headers. No other unlocalized or unplaced records are displayed. The 22 labels beginning with LG refer to the deposited linkage groups of *Hylobates pileatus*. We retain the submitted names and numbering for each species. The proportion above divides the plotted length by the length of all primary nuclear records in the assembly report. It differs from the colored block spans shown on the figure.

## Verify and redraw

Use Python 3.10 or later in a fresh environment. From the repository root on the `examples/primate-55` branch, run the following commands. Only the PNG and PDF export requires CairoSVG and system fonts.

```bash
d=examples/primates/reticulation/chromosomes
(cd "$d/results" && sha256sum -c SHA256SUMS)
python3 "$d/verify.py" "$d/results"
python3 -m pip install cairosvg
python3 examples/primates/multispecies/plot_multi.py \
  --tree examples/primates/conflict/results/trees/sixty/concat.nwk \
  --data "$d/results" --out "$d/results" --names "$d/names.tsv" \
  --display-clade Nleu Hleu Ssyn Hpil \
  --title "Genome-wide synteny in papionins and gibbons"
(cd "$d" && python3 export.py)
```

The independent verifier checks that all 36 pairs are present, all retained marker sets have the expected strand and order in every species, coordinates remain within the original sequence bounds and no plotted intervals overlap within a track. It also compares the table to the physical positions used for drawing and checks that each SVG ribbon has two continuous sides crossing all eight inter-track spaces.

## Recompute from the NCBI assemblies

Use 64-bit Linux with GCC, OpenMP, zlib development headers, curl, Python, NumPy and CairoSVG. Allow at least 16 GB RAM and 20 GB of temporary storage. The sequence downloads total about 8 GB. Keep working files separate from the archived results. The commands below reuse an empty working directory. NCBI download hashes for the published run are in [checksums.tsv](results/checksums.tsv).

```bash
root=$PWD
d="$root/examples/primates/reticulation/chromosomes"
m="$root/examples/primates/multispecies"
python3 -m pip install numpy cairosvg
work=$(mktemp -d)
cd "$work"
ln -s "$root/scripts" scripts
g++ -O3 -std=c++17 -fopenmp "$m/markers.cpp" -lz -o markers21
for code in Panu Ppap Tgel Mmul Mnem Nleu Hleu Ssyn Hpil; do
    python3 "$d/index.py" "$code" || exit 1
done
bash "$d/combine.sh"
cmp results/checksums.tsv "$d/results/checksums.tsv"
bash "$d/draw.sh"
python3 "$d/verify.py" results
cmp results/segments.tsv "$d/results/segments.tsv"
```

The indexer compares the FASTA and assembly report to NCBI's MD5 files and checks every selected record length. It overwrites its own transient files in the work directory on the next iteration. For a parallel run, use a separate working directory for each species and collect the per-species files in a single `index/` before chaining. Gzip timestamps, font metrics and PDF metadata can change across systems. Compare the coordinate tables when reproducing the analysis.

## Inference

1. Sample canonical 21-mers by sequence at 1/128. Each must occur once within the selected chromosome set of its species. Ambiguous bases reset the scanner. In each of the 36 comparisons, construct strand-consistent runs in 25 kb bins using at least three markers spanning at least 1 kb on both axes.
2. Chain runs using GenoAstra `build_blocks` with maximum gap 500 kb, minimum span 100 kb, at least three runs and lookback 24. The [pair table](results/pairs.tsv) gives the number of exact matches, runs and chains. The chain spans are available in [links.tsv](results/links.tsv).
3. Intersect sampled unique markers across all nine assemblies. For the joint step, retain keys whose mixed 64-bit value has its lowest 11 bits zero. This reproducible 1/2,048 sample of sequence keys limits the size of the all-species evidence table. The dense pairwise comparisons remain at 1/128. Require each marker to fall within compatible intervals of the same chain on both axes with matching relative strand in **all 36 comparisons**. Containment within a chain envelope does not guarantee alignment of the intervening sequence.
4. Group by the nine sequence IDs and relative orientations. Require strict order in every assembly, at least five non-overlapping markers, a minimum span of 100 kb on every track, a maximum threefold ratio of longest to shortest span and consecutive marker starts no more than 500 kb apart. Resolve overlaps by marker count, minimum span and marker key. [Sensitivity analyses](results/sensitivity.tsv) vary the last distance to 250 kb and 1 Mb.
5. Draw all accepted blocks without filtering on species-tree support, allele sharing or visual appearance. The color key is *P. anubis*. GenoAstra orders each successive track by the weighted locations of corresponding intervals on the preceding track. A prime marks a reversal for display. The physical coordinate scale is common to all nine rows.

[Chromosome lengths](results/chromosomes.tsv) · [All common marker positions and pair support](results/evidence.tsv.gz) · [Block boundaries](results/blocks.tsv) · [Display order](results/layout.tsv) · [All plotted paths and coordinates](results/displayed.tsv) · [Coverage](results/summary.tsv) · [Tree](results/display_tree.nwk)

Coordinates are 1-based and inclusive in the input orientation. Marker strands in the evidence table refer to the canonical sequence. Segment strands refer to *P. anubis*. Coverage is the union of retained spans divided by the track length, including gaps between anchors. Sparse or empty regions can arise from assembly gaps, low marker density or failure in any of the nine lineages. A display reversal alone provides no evidence of a biological inversion.
