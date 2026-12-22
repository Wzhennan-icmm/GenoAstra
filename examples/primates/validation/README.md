# Reassessing 55 primate genomes with GenoAstra

This directory contains a second, coordinate-disjoint sample of primate loci and a chromosome-scale comparison of 12 assemblies. Use the matching checkout of the [example branch](https://github.com/Wzhennan-icmm/GenoAstra/tree/examples/primate-55) for a complete rerun. The [case study](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Primate-phylogenomics) discusses the biological results.

## Verify the saved run

From the repository root, verify the files, unpack the archive into a new working directory and check the extracted sequences, tree traces and likelihood reports.

```bash
v=examples/primates/validation
(cd "$v/results" && sha256sum -c SHA256SUMS)
scratch=$(mktemp -d)
unzip -q "$v/results/PrimateValidation.zip" -d "$scratch"
(cd "$scratch/PrimateValidation" && sha256sum -c SHA256SUMS)
cat "$v/results/comparison/topology.tsv"
cat "$v/results/comparison/methods.tsv"
```

The ZIP includes the example-specific Python files for inspection. They import GenoAstra from `scripts/` and share code, manifests and the previous results in `examples/primates/`. Run the checked-out versions from this repository. All coordinates are 1-based and inclusive.

## Reproduce individual steps

Redraw the chromosome atlas from saved blocks without downloading the genomes. IQ-TREE and BPP are unnecessary for this step.

```bash
python3 "$v/plot_genomes.py" --data "$v/results/wga" --out "$scratch/plots" \
  --tree examples/primates/results/current/all/tree.nwk
rsvg-convert -f pdf "$scratch/plots/primates.svg" -o "$scratch/plots/primates.pdf"
```

To repeat one pair of likelihood and coalescent fits from the extracted data, prepare an empty directory for that panel. The BPP binary must be on PATH.

```bash
g=backbone
mkdir "$scratch/refit"
cp "$scratch/PrimateValidation/data/$g"/{alignment.fa,loci.phy,imap.txt,loci.tsv} "$scratch/refit/"
python3 "$v/likelihood.py" "$g" "$scratch/refit"
python3 "$v/msc.py" "$g" "$scratch/refit" --bpp bpp
```

Compare unrooted splits and inspect the two chains separately. Identical seeds need not give identical numerical results across CPUs and builds.

## Rerun from the assemblies

The reference environment used Ubuntu 24.04, Bash, Python 3.12, NumPy, curl, minimap2 2.26, IQ-TREE 2.0.7, BPP 4.8.7 and librsvg. The repository supplies GenoAstra 4.0.1-gpu27. The CPU workflow uses up to four IQ-TREE threads or two concurrent single-thread BPP chains per panel. Allow several hours and sufficient memory for one full mammalian minimap2 index. The sequential script reads 77 compressed assemblies including repeated downloads and retains intermediate tables.

```bash
bash examples/primates/validation/run.sh ../primate-validation-work
```

The work path must be new. The scripts check assembly MD5 against NCBI and the selection manifest. Set `ASSEMBLIES` to an absolute directory with `level/accession/filename` subpaths to reuse files. The benchmark and assembly reports still require network access. The [BPP release](https://github.com/bpp/bpp/releases/tag/v4.8.7) Linux x86-64 tarball used here has SHA256 `577306b8dafa80114d09e61f460633dd567eff9c67d5f878bbc7ae9d74cf69f2`. The run fails on missing tips, duplicate input files, unexpected checksums, inconsistent alignments or incomplete posterior output. The published run distributed independent mapping and inference jobs across runners.

## Read the results

| Files under `results/` | Interpretation |
| --- | --- |
| `inputs/`, `data/mapping.tsv`, `data/previous.tsv` | Selected accession versions, source metadata, mapping diagnostics and overlap with the earlier 256-window sample. |
| `data/summary.tsv`, `data/*/{loci,taxa}.tsv` | Counts, per-species recovery, human window coordinates and alignment boundaries. A centre spans 900 reference bases before trimming. The nearest earlier start is measured between 3 kb window starts. |
| `data/*/tree.nwk`, `data/*/ml.json` | Unrooted concatenation estimates. Internal labels are UFBoot percentages. The root in a rendered tree is arbitrary. |
| `data/*/A01_*/`, `data/*/clades.tsv` | Control files, most frequent rooted trees and chain-specific clade diagnostics. The archive includes retained tree draws. A constant indicator has no estimable ESS. |
| `extra/{papionini,gibbon,platyrrhini}/` | Two further A01 chains per group from alternative starts, each with burn-in 10,000 and 50,000 retained trees (32,000 in Platyrrhini). Compare them with the original 20,000-draw fits. The comparison files distinguish these panels with the suffix `_long`. |
| `comparison/{topology,discordance,taxa}.tsv` | Shared unrooted splits, unweighted RF, normalized RF and exact taxon overlap. RF counts splits unique to either tree. |
| `extra/backbone/` | GTR with independently varying branch rates. Each of two A01 chains uses 5,000 burn-in iterations and 10,000 retained trees. The label is `backbone_relaxed`. |
| `comparison/{divergence,pairwise}.tsv` | Raw pairwise mismatch fractions on shared A/C/G/T sites. The comparison excludes gaps in either tip. |
| `comparison/{support,splits55,methods}.tsv` | ML support, posterior frequencies of **unrooted** splits and cross-method distances. The two chain modes are separate. |
| `comparison/across_runs.tsv` | Rooted clade frequencies for four chains per panel when any frequency is ≥0.01. The backbone sensitivity changes the model. The other sensitivity fits change seed, start and run length. The final column gives the maximum minus minimum frequency. |
| `AU/{prior,fresh}/tests.tsv` | IQ-TREE AU tests for alternative local relationships. Pair columns identify the two units joined in each constrained search. The unconstrained optimum is included if distinct. |
| `neighbours/{neighbours,logL}.tsv` | Resampling frequencies and per-window scores for alternative resolutions of selected internal edges on the original 256-window tree. |
| `wga/`, `figures/` | Chromosome assignments, approximate anchors, chained blocks, plotted subset, axis orientations, atlas and native GenoAstra pairwise plots. |

### Sampling and support

The initial study used the first 36 kb of each human autosomal grid cell. Three other 27 kb segments were screened per eligible 140 kb cell. `fresh.py` reuses `../anchors.py` for mapping, filtering, projection and chaining. `select_loci.py` excludes starts within 40 kb of any previously analyzed window. A candidate must be in a block in the human self-map and in at least 12 of 24 other chromosome-scale assemblies. An individual sequence may pass the mapping filter even when its own scaffold cannot support a chain. A block does not establish one-to-one orthology.

The 384-window tree and the nested 72-window panel favor occupancy, with inverse recovery weights capped at six. The five smaller panels select complete cases independently of the 384-window selection. They may share windows. Selection cycles through chromosomes, requires at least 2.8 Mb between selected starts on a chromosome and never ranks by the desired topology. The matched fits read the same retained bases. The likelihood script checks this before fitting GTR+G4. The primary BPP A01 analysis uses a multispecies coalescent, one sequence per represented species and locus, variable rates among loci, and independent starts. The primary model is JC69 with a strict clock. Both the substitution and the genealogical models differ between methods. The nine-species backbone was also fitted with a GTR substitution model and the independent gamma rate example from the [BPP manual](https://bpp.github.io/bpp-manual/bpp-4-manual/), `clock = 2 10 100 5 iid G`. This sensitivity check changes both assumptions at once. No relaxed-clock fit was made on the full 55-species panel.

For `neighbours.py`, inspect a previous split if its UFBoot was below 100%, if absent from the historical tree or if absent from any of the three previous sensitivity trees. On the new 384-window alignment, IQ-TREE scores the previous topology and its two nearest-neighbour interchanges at each such edge. The rest of the topology is fixed. Sum site log likelihoods within windows and sample 384 windows with replacement 10,000 times (seed 41263). Separately drop one chromosome at a time. Ties share weight. These frequencies are conditional on the candidate set and fitted parameters. There is no fresh tree search per resample. AU tests use sites and describe a different, group-specific comparison.

The external comparator is [Kuderna et al. (2023)](https://doi.org/10.1126/science.abn7829), Data S4, obtained from a [versioned public copy](https://raw.githubusercontent.com/ecgenomics/agingprimates/1c33fa8f2fa39bbcd62aa14963df23c108271d7f/inputs/science.abn7829_data_s4.nex.tree). The code checks SHA256 before pruning. Exact binomial matching excludes unmatched species. Removing exact accessions in [PRJEB67744](https://www.ncbi.nlm.nih.gov/bioproject/1031930) is a sensitivity analysis. It cannot guarantee independent samples.

The file `figures/replicated.nwk` contracts any branch that is absent or has UFBoot below 95% in either the original 256-window tree or the new 384-window tree. This descriptive filter does not use BPP, the literature tree or the 72-window subset. `figures/recovery.tsv` records the number of recovered windows for each species and human chromosome.

Chromosome plots cover the assembled nuclear chromosomes in each assembly report, including sex chromosomes when available. Whole chromosomes are searched in non-overlapping 100 kb human tiles. PAF chains approximate homology. `figures/links.tsv` reports union spans per displayed chromosome pair, including internal gaps. Spans for different partners can overlap. Fields named `aligned` and `idy` in the GenoAstra block format describe reference anchor spans and approximate scores here. Do not interpret them as base-level identity, gap-free alignment length, or structural variant calls.
