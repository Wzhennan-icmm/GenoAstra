# Primate phylogeny and collinearity

Run from the GenoAstra checkout after anchors.py and fit.py.

```sh
python3 examples/primates/atlas.py --data collected --panel examples/primates/archive.tsv --result result --out atlas
```

[Atlas](atlas.svg) pairs 55 inferred tips with the panel. IQ-TREE GTR+G4 UFBoot 1000   •   256 loci. Display root at the Strepsirrhini–Haplorhini split. Branch labels retain the input split support (%) and the display root adds no independent support value. Species outside the tree follow the last tip.

[Summary](summary.tsv) and [autosomes](autosomes.tsv) count distinct candidate windows retained in GenoAstra blocks. Rates use all self-filtered Hsap windows on the corresponding chromosomes as denominators. These rates quantify sparse anchor recovery. The human row measures self-chaining. Assembly fragmentation, divergence, filtering and reference ascertainment affect all comparisons.

[Chromosome 1](chr1.svg) shows one sampling cell per human window on the GRCh38 grid. Adjacent cells of the same color may belong to separate blocks. Shade alternates only when successive chained anchors change query sequence. Use [block coordinates](chr1_blocks.tsv) for exact boundaries, sequence IDs and member keys. Coordinates are 1-based inclusive. Block spans include unobserved gaps and do not measure aligned sequence length.
