# Primate phylogenomics and shared synteny

[Case study](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Primate-phylogenomics) · [Shared blocks](atlas/figures/multi.pdf) · [Chain diagnostics](results/report/stability.pdf) · [Data bundle](results/PrimateMultispecies.zip)

## Reuse the evidence

Run these commands at the repository root on the `examples/primate-55` branch with Python 3 and NumPy. No assembly download is needed for this section. Use a fresh directory for each audit.

```bash
d=examples/primates/multispecies
(cd "$d/atlas" && sha256sum -c SHA256SUMS)
(cd "$d/results" && sha256sum -c SHA256SUMS)
python3 "$d/plot_multi.py" --data "$d/atlas/multi" --out redraw
cmp redraw/multi.svg "$d/atlas/figures/multi.svg"
python3 "$d/plot_matrix.py" --data "$d/atlas/multi" --out redraw
mkdir audit
unzip -q "$d/results/PrimateMultispecies.zip" -d audit
a=audit/PrimateMultispecies
(cd "$a" && sha256sum -c SHA256SUMS)
python3 "$d/diagnostics.py" "$a/data" audit/check
python3 "$d/plot_chains.py" audit/check
for f in summary.tsv clades.tsv mixing.tsv modes.tsv pairs.tsv focal.tsv stability.svg; do
    cmp "audit/check/$f" "$d/results/report/$f"
done
```

The ZIP contains alignments in concatenated FASTA and multilocus PHYLIP formats, species codes, columns, control files, 44 compressed trajectories of rooted topologies, modal trees, ML trees, diagnostic tables, map data, figures and case scripts. Use the scripts in this repository, which import GenoAstra and the earlier case. The original alignments and traces of the baseline panels are archived in [PrimateValidation.zip](../validation/results/PrimateValidation.zip). Genome FASTAs are available via [the accession list](../panel.tsv). A trajectory in the archive contains topologies only. Estimation of branch lengths, population parameters and diagnostics for those parameters would require separate samples.

To refit a single panel with BPP 4.8.7 and IQ-TREE 2.0.7, work on a copy. Each BPP control file expects its panel one directory above the run directory. To avoid reusing previous traces, use only the specified input files.

```bash
g=joint216
mkdir -p "audit/fit/$g/A01_1"
cp "$a/data/$g"/{alignment.fa,loci.phy,imap.txt} "audit/fit/$g/"
cp "$a/data/$g/A01_1/bpp.ctl" "audit/fit/$g/A01_1/"
python3 "$d/../validation/likelihood.py" "$g" "audit/fit/$g"
(cd "audit/fit/$g/A01_1" && bpp --cfile bpp.ctl)
```

## Experimental design

| Analysis | Taxa | Candidate loci | Chains × retained draws per panel |
| --- | ---: | --- | --- |
| Full sample | 55 | 72, 144, 216 | 2 × 5,000 |
| Map consistency check | 55 | 151 of the 216 | 2 × 5,000 |
| Gibbons with human | 12 | 220, 440, 660 | 4 × 20,000 |
| Papionini | 11 | 160, 320, 480 | 4 × 20,000 |
| New World monkeys with human | 12 | 144, 288, 432 | 4 × 20,000 |

Within each series the same ranked sample was extended. Panels are dependent and not independent replicates. The 151-locus subset is a post hoc filter. It keeps both the taxon list and the alignment columns for each retained locus. Selection was blind to the inferred trees. Some loci overlap across series. Do not add the row totals to count unique loci.

- The source pool has 42,534 autosomal windows after a distance filter and synteny checks. Each 3 kb query has one accepted projection per observed taxon under the mapping filters, with support from human self-mapping and chains in ≥12 of the other 24 chromosome-scale assemblies. The central 900 bp supply candidate orthologous sequence. A unique filtered hit cannot rule out hidden paralogy. The nested 55-species sample uses the first 72, 144 and 216 loci in the 384-window order. There are at least 42 callable species per locus, with ≥70% occupancy per retained column. Within each smaller panel all taxa and columns must be complete. The inter-window start distance is at least 2.8 Mb on each human chromosome.
- IQ-TREE used GTR+G4, 1,000 ultrafast bootstraps and seed 41399. BPP A01 used one sequence per observed species at each locus, JC69, a strict clock and independent locus rate variation. The burn-in was 2,000 iterations for the 55-species panels, 5,000 for gibbons and 4,000 for the other two groups. Every second iteration was sampled. See the archived controls for priors, starts, seeds and threads. The 72-locus controls used one thread. Larger 55-species panels used three. Starting trees and seeds are reused across sizes. Runs within one size have distinct seeds. Results can depend on the build and hardware.
- We verified the smallest alignments against the previous release byte for byte. The baseline ML fits and the first two BPP chains at the smallest count in each series were reused. We ran 36 new chains. The other two group chains at the smallest size were run at the same length as the rest of the series. Earlier longer sensitivity runs are excluded from the matched comparison.
- The same sequence columns underlie ML and BPP within each panel. The models differ. The unrooted ML tree is free to choose different arrangements from the rooted MSC tree. No migration, intralocus recombination or relaxed clock was fitted in these 13 panels.

## Interpret the tables

- [summary.tsv](results/report/summary.tsv) reports maxima over all chain pairs. Mode RF is the symmetric difference between unrooted internal splits in the two modal trees. TV is half the sum of absolute differences of frequencies over all sampled rooted topologies. Both can be zero when two chains are stuck in the same tree. Different modes can be nearly tied. See [modes](results/report/modes.tsv) and [pairs](results/report/pairs.tsv).
- [clades.tsv](results/report/clades.tsv) lists rooted clades seen in ≥1% of at least one chain and all focal clades. PP columns are empirical frequencies in individual chains. A dash means the corresponding split is absent from the ML tree. The clade names in [focal.tsv](results/report/focal.tsv) are shorthand for the exact sets of tips listed alongside them. The labels ending in `_first` indicate a clade containing the other three gibbon genera. Check genus monophyly and the root separately.
- The largest frequency range and the largest absolute change between halves are taken over clades reaching 5% in any chain. The two maxima can involve different clades. For the same indicators we report ordinary split R-hat using the between- and within-half variances of the binary clade indicator. A constant indicator across all chains has no estimable R-hat (`NA`). Different constant halves give `inf`. The maximum excludes undefined indicators. Inspect the switches and longest runs in [mixing.tsv](results/report/mixing.tsv). No individual check demonstrates convergence. The chains were never pooled.
- [reference.tsv](results/report/reference.tsv) compares the ML estimate and each BPP mode separately against two full ML panels and [Kuderna et al.](https://doi.org/10.1126/science.abn7829) Data S4. The table uses 42 exact matches and a reduced set of 31 after excluding assembly accessions linked to the same project. The 384-window reference includes the nested set. Tree agreement does not establish biological accuracy.
- The AU tables use 10,000 site resamples under GTR+G4. The tests are nominal and conditional on specific constraints. For instance, each constrained gibbon tree joins Hoolock and Symphalangus. An unrestricted topology was added whenever it differed. AU tests assess the concatenated ML candidates only.

## The chromosome map

Each of the 937 blocks has exactly one interval on each of the 12 tracks. [segments.tsv](atlas/multi/segments.tsv) uses one-based closed coordinates in assembly orientation. [layout.tsv](atlas/figures/layout.tsv) records display reversals. [evidence.tsv.gz](atlas/multi/evidence.tsv.gz) records every common marker, including those removed. The symbols in marker coordinates refer to the canonical 21-mer. Interval signs are relative to the human track. Human labels supply a common color key.

The C++ scanner samples canonical 21-mers at a deterministic hash fraction of 1/128. Markers must occur once per scanned chromosome set. All 66 pairs were compared directly. Collinear runs in 25 kb bins on the first axis require at least three markers and 1 kb of span. GenoAstra chains these with a 500 kb gap cap, three runs, 100 kb minimum span and lookback 24. A common marker needs compatible chain intervals on both axes and the correct strand for all 66 pairs. The multiway step uses chromosome, relative orientation, monotonic order in all 12 assemblies, ≥5 non-overlapping markers, ≥100 kb span per track and a maximum threefold length ratio. Candidate conflicts are resolved by marker count, then minimum span and marker key. Gaps between successive retained markers may not exceed 500 kb in any genome. See [sensitivity.tsv](atlas/multi/sensitivity.tsv) for two alternative caps. The diagram represents an intersection over mapped chromosomes. Local gaps and unshared sequence are not drawn as ribbons.

For the [spatial audit](results/report/spatial.tsv), the 900 bp human interval must lie wholly in a shared block. We then compared the midpoint of the aligned portion of each 3 kb query with the corresponding target interval and orientation. Missing mappings are counted separately from disagreements. [Exceptions](results/report/exceptions.tsv) can arise from local inversions, assembly fragmentation, duplicated sequence or errors. The 151-locus check requires concordance across all 12 chromosome tracks. It does not guarantee orthology in the remaining 43 species.

## Rebuild the experiment

Use Linux, Python 3 with NumPy, minimap2 2.26, IQ-TREE 2.0.7, BPP 4.8.7, curl, a C++17 compiler with OpenMP, zlib headers and librsvg. The scripts were run on Ubuntu 24.04. The command below transfers large public assemblies, processes 55 reference-window mappings and scans 12 assemblies again. Set `ASSEMBLIES` to an absolute local mirror with the structure `level/accession/filename` from the accession list if available. With that mirror, `OFFLINE=1` selects the stored assembly digests for the window mapper. The published reference tree is downloaded separately and verified by SHA-256.

```bash
bash examples/primates/multispecies/run.sh ../primate-multispecies-work
```

The full script runs tasks sequentially across panels. During production the panels ran in parallel. The scripts use the earlier validated baseline and check the input alignment and control identities. For a new baseline fit, see [the preceding analysis](../validation/). The case branch carries no general-purpose compute workflows.
