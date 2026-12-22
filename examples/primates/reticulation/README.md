# Testing reticulate histories in Papio and Nomascus

[Case 3](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Reticulate-primate-evolution) · [Input inventory](assemblies.tsv) · [Actual downloads and hashes](results/tables/provenance.tsv) · [Results](results) · [Case 2](../conflict)

Here the observational unit is an assembly at an autosomal window. The analysis asks whether allowing a cycle predicts quartet frequencies on unseen chromosomes and whether exchanging one assembly changes that conclusion. It does not estimate population admixture proportions. See the Wiki for the biological interpretation.

## Reproduce

Use the revision linked from the Wiki. Run the commands below at the repository root on 64-bit Linux. Each command creates a **new** directory. The first two paths require no external genome downloads.

```bash
bash examples/primates/reticulation/run.sh audit ../audit03
python3 -m venv ../env03
source ../env03/bin/activate
python3 -m pip install numpy==1.26.4
bash examples/primates/reticulation/run.sh sites ../sites03
# Repeat gene trees and network fitting from the published sequence matrices
bash examples/primates/reticulation/run.sh trees ../trees03
# Alternatively start from the whole-genome FASTA files
bash examples/primates/reticulation/run.sh full ../full03
```

- **audit** uses Python 3.12, Bash, sha256sum, unzip and the bundled GenoAstra code. It validates all checksums, regenerates all network score tables and SVGs from raw predictions and chromosome counts, and compares them byte for byte.
- **sites** adds NumPy and recomputes the site-level analyses from the two full matrices. It checks the saved tables. The inventory-only sensitivity analysis requires the original mapping stage for re-selection.
- **trees** also requires IQ-TREE 2.0.7, Julia 1.11.9 with the pinned environment in [results/julia](results/julia), librsvg2-bin and DejaVu Sans. It fits 12,159 single-window trees or records uninformative loci, calculates quartet frequencies, fits networks and recreates the plots. Log files and candidate alternatives remain in `fits/`. The one-host script runs shards sequentially, with four concurrent single-thread IQ-TREE processes per shard. The reference computation scheduled 12 gene-tree shards and 10 Julia batches independently. Expect differences across IQ-TREE builds and hardware, especially for short or tied edges and near-equivalent networks.
- **full** adds curl, minimap2 2.26-r1175 and internet access to NCBI. Allow at least 60 GB of free space for compressed genome downloads and scratch files, and sufficient RAM to index one 3 Gb genome. The archived workflow kept each target in a separate working directory. The script checks NCBI MD5 values, the inventory hashes and explicit exceptions, and compares both mapping and filtering reports with the saved outputs. A changed source file needs review before use. Run without ASSEMBLIES or OFFLINE set. The project contains sparse sequences and supports, never complete genomes.

### From FASTA to a locus

1. [map.py](map.py) calls [the projection routines](../anchors.py) and the [GenoAstra block builder](../../../scripts/mumsyn.py). References are *Papio anubis* Panubis1.1 and *Nomascus leucogenys* ASM4011311v1. On each numbered chromosome start at offset 80 kb, step 160 kb and examine ten adjacent 3 kb tiles. Choose the first highest-scoring unambiguous tile with at least 2,250 uppercase bases counting the central 900 twice. Do not use allele sharing for selection.
2. Map each reference tile to each assembly with minimap2 `-x asm20 -k15 -w16 -I8G -t3 -N20 -p0.55 -c --cs=long`. Discard queries with multiple reported alignments spanning at least 60% of the tile at 70% identity or more. Require MAPQ 40–254, at least 75% identity, both ends within 300 bp of the tile edges and at most 90 missing positions in the central 900 bp. The self hit must be exact in the central span at the source position. Chain with `build_blocks(anchors,600000,200000,3)`. Reported secondary hits and fragmented assemblies limit orthology inference.
3. [prep.py](prep.py) requires the self chain, chains in at least two other assemblies and a passing mapping in every assembly. Keep only human-autosome projections at least 10 kb from earlier intervals (19,272 distinct human starts across the earlier experiments). This controls overlap in projected coordinates, without ensuring independence or removing linked selection. Retain at least 650 columns with A/C/G/T in all assemblies. A block in every taxon is not required. Each taxon contributes one assembly base. In the primary matrices, all controls affect the callable mask and broad gene-tree inference, then only the chosen tips enter each quartet.
4. [matched.py](matched.py) independently selects windows from the exact file matches only. This excludes the six different files and both public controls **before** checking coverage. The smaller and larger panels share loci. Do not count them as separate replicates.

The compressed bundles [bab.zip](results/bab.zip) and [ape.zip](results/ape.zip) contain `data/` and `matched/` matrices, sequence identifiers, chromosome sizes, accession checks, filters and locus tables. Coordinates are 1-based closed. The anchor key is the 3 kb query start. `start1` and `end1` are its central span, `human_start1` and `human_end1` delimit the mapped query, and `concat_start1` and `concat_end1` index the masked alignment. Unpack `column_mask_hex` in big-endian bit order and take the first 900 bits. Treat 20A and 20B as separate reference sequences but one chromosome for resampling.

### Site patterns and tree constraints

[design.py](design.py) specifies the panels. [sites.py](sites.py) counts biallelic 2:2 patterns at complete sites. For ordered P1,P2,P3,O, D = (ABBA − BABA)/(ABBA + BABA). A negative sign indicates more P1–P3 matches. The original two guides follow Q28 and Q18 from Case 2. The labels do not establish that the first two tips are sisters. Use the alternative guides in [site_rotations.tsv](results/tables/site_rotations.tsv) when comparing possible histories.

- Compute the delete-one-chromosome jackknife SE and a two-sided sign test on chromosome ABBA − BABA totals. Dynamic programming enumerates sign exchanges exactly under independent blocks with sign symmetry conditional on magnitude. Holm families defined separately for all substitutions and transversions contain 50 outgroup tests, 180 within-genus rotations or 19 exact-inventory tests. The exploratory [relatives.py](relatives.py) families contain 68 tests per mask. The exploratory [external.py](external.py) scan extends five selected trios per group across 11 or 14 outgroups (125 contrasts per mask). Four additional unrooted contrasts compare affinities within two pairs using the same ABBA/BABA convention, with the fourth tip serving as a comparator. Outgroup changes are correlated sensitivity checks.
- [paired.tsv](results/tables/paired.tsv) reports alternate minus primary D with the same sampled chromosomes in both assemblies (20,000 percentile bootstrap draws, seed 72105). [controls.tsv](results/tables/controls.tsv) is identity by state at sites differing between olive and yellow exemplars. Its denominator excludes third states. A match fraction cannot be converted into ancestry.
- [genes.py](genes.py) runs the Case 2 HKY procedure with 1,000 SH-aLRT replicates, retained identical tips and a deterministic seed derived from each anchor. [quartets.py](quartets.py) counts each resolved quartet once per locus. Record unresolved or no-PI loci separately. The SH analysis contracts edges with support below 50%, missing support or length at most 10⁻⁶. Quartet 12 denotes 12|34, 13 denotes 13|24 and 14 denotes 14|23.
- A simple single-tree MSC predicts one most frequent resolution and equal alternatives in expectation, including the star boundary. For each candidate i, compare j−k two-sided and j−i and k−i for a positive excess. Use three times the smallest sign-test P capped at one. Take the **maximum** across the three guides, then Holm-adjust four focal tests separately for raw and filtered trees. For exploratory ingroup-only quartets, adjust 20 tests within each panel. This is a block symmetry and dominance diagnostic. It assumes chromosome sign exchangeability at the equality boundary and a conservative one-sided tail under dominance. Gene-tree error, linkage, ancient structure and ascertainment can violate those assumptions.

- [crosscheck.py](crosscheck.py) is an exploratory check on possible effects of short windows and other tips. At each locus only the four ordered bases enter the vote. Count the three 2:2 patterns and take one vote for a unique maximum, including one-informative-site windows. Discard ties and uninformative windows from the denominator. This removes dependence on a binary resolution of an uninformative quartet but increases conditioning on variable sites. [Four-tip totals](results/tables/four_tip.tsv) and [chromosome counts](results/tables/four_tip_chromosomes.tsv) accompany [12 related ML quartets](results/tables/neighborhood.tsv) that rotate northern baboons or substitute the sister gibbon species. Use separate Holm adjustments within each family and treatment. If NumPy is installed, audit mode rechecks these tables too.

### Networks and prediction

[networks.zip](results/networks.zip) holds `count/` with locus-indexed gene trees, chromosome counts, starting trees, quartet CFs, resampled chromosomes, job lists and `fits/` with SNaQ results, candidate networks, edges and predictions. [fit.jl](fit.jl) uses SNaQ 1.2.1 and PhyloNetworks 1.5.0. Within each dataset the best search at hmax = 0 initializes hmax = 1 and then 2. The limit is an upper bound. Use the achieved hybrid count. Searches use Nfail = 55 and 12 runs on full data, seven per chromosome fold and four per bootstrap. Seeds appear in [models.tsv](results/tables/models.tsv). The outgroup is used for display after fitting. If rerooting fails the original representation is preserved. A small cycle may be compatible with several directions and inheritance parameters.

[score.py](score.py) takes expected CFs at the fitted training parameters. For every resolved test quartet it scores the observed split with the natural logarithm of its predicted probability, floored at 10⁻¹². Sum over held-out chromosomes and quartets, divide by the number of resolved gene quartets and multiply by 1,000. `gain1` compares hmax 1 to 0 and `gain2` compares hmax 2 to 1. No test refit is allowed. Quartets share genes, so these descriptive score differences are not independent likelihood ratios. `trio` includes all quartets containing the three focal taxa, `external` fixes their fourth taxon to the last listed tip, and `rest` omits all focal-trio quartets.

Use the full genus and alternate-assembly panels for interpretation. `weak` and `switchsh` repeat those fits on collapsed trees. `outgroup` changes the fourth taxon to *Lophocebus aterrimus* or *Symphalangus syndactylus*. `olive` replaces the reference tip with Panubis1.0 **without remapping**. COP and DH79 replace the yellow tip as hybrid-labelled comparisons. `families` widens the outgroup sampling and changes the ingroup set for baboons. See [design.py](design.py) for each list. Each of the four main panels has 20 additional chromosome bootstrap fits. The cycle signature suppresses the root, collapses off-cycle subtrees and preserves the cyclic order up to rotation and reflection. It ignores edge lengths, hybrid orientation and order within pendant groups. The number of matching layouts is a coarse stability check.

[figures.py](figures.py) uses the GenoAstra SVG writer. The three network and sharing SVGs have PNG and PDF counterparts. Underlying tables are [outgroups](results/tables/outgroups.tsv), [cycle counts](results/tables/cycle_bootstrap.tsv), [scores](results/tables/cv.tsv) and [quartets](results/tables/quartets.tsv). The original tree and BPP diagnostics remain in [Case 2](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Primate-phylogenomics).

### BPP analysis

The optional BPP stage uses two sets of 100 loci per panel. Prerequisites are Linux, BPP 4.8.7 in PATH ([Linux binary](https://github.com/bpp/bpp/releases/download/v4.8.7/bpp-4.8.7-linux-x86_64.tar.gz), SHA256 577306b8dafa80114d09e61f460633dd567eff9c67d5f878bbc7ae9d74cf69f2) and a clean Python 3.12 virtual environment. From the repository root run

```bash
python3 -m pip install numpy==1.26.4 scipy==1.14.1 arviz==0.21.0 xarray==2024.11.0 pandas==2.2.3 matplotlib==3.9.3
bash examples/primates/reticulation/run-bpp.sh ../bpp03
```

[Selection and models](bpp.py) · [Diagnostics](diagnose.py) · [Control files, sequence inputs and reduced traces](results/bpp.zip) · [A01](results/tables/bpp_summary.tsv) · [Model diagnostics](results/tables/bpp_fits.tsv) · [Interval tests](results/tables/bpp_intervals.tsv)

For a single chain, unzip bpp.zip, choose a panel under `inputs/`, create a fresh subdirectory and copy a control there as `bpp.ctl`. For example, from the root of the unpacked archive run

```bash
mkdir inputs/white_A/run
cp inputs/white_A/C1.ctl inputs/white_A/run/bpp.ctl
(cd inputs/white_A/run && bpp --cfile bpp.ctl)
```

Order loci within each chromosome by SHA-256 of the anchor with the same group-specific prefix in all taxon draws. Sets A and B use the first and second groups of five windows on each baboon chromosome or four on each gibbon chromosome. We included invariant sites and used neither site patterns nor tree support for window selection. The two sets have no windows in common. They are subsamples of the matrices used by D and SNaQ and share assemblies. Loci are assumed free of intralocus recombination and independent across loci.

For each triplet run unconstrained A01 from all three rooted resolutions, fixed-tree A00 under the MSC and three A00 fits under MSci. The species order in [fits](results/tables/bpp_fits.tsv) is A,B,C with fixed guide ((A,B),C). The horizontal BPP edge H←T denotes a pulse C to B (`forward`) or B to C (`reverse`) in forward time. Both use a Beta(1,1) prior on φ. The additional `prior` run repeats forward with Beta(1,4). The four MSci starts have φ = 0.05, 0.25, 0.55 and 0.80. θ has inverse-gamma shape 3 and scale 0.004. Root τ has the same shape and scale 0.004 in baboons or 0.008 in gibbons. Each tip contributes one assembled sequence. Analyse the A01 topologies separately from parameters conditional on a fixed history.

Each of the four chains discards 15,000 steps and retains 80,000 draws without thinning. A01 removes the initial tree, then uses the Case 2 [mixing screen](../conflict/monitor.py). It checks agreement of rooted modal trees, a maximum clade-frequency gap and half-chain shift of 0.05, and for variable clades split R-hat below 1.01, bulk ESS at least 400 and changes in every chain. Concentrated or invariant topologies are distinguished from demonstrated mixing. In fixed histories, all scalars must have rank-normalized R-hat below 1.01, bulk ESS and tail ESS at least 400. Under the fixed MSC, total gene genealogy discordance is (2/3) exp[−2(τR−τS)/θS]. It does not include estimation error.

Interval evidence is conditional on one MSci history. For ε = 0.01 or 0.05 let p be the posterior fraction of draws with φ ≤ ε and q = 1 − (1 − ε)^b its prior probability under Beta(1,b). The Bayes factor for φ > ε against φ ≤ ε is (1−p) q / [p (1−q)]. The two hypotheses use the corresponding normalized restrictions of the same prior. This quantity does not compare a point null φ = 0 to an MSci model or rank directions. The candidate edges were informed by overlapping data. The comparisons are exploratory.

We withhold the ratio for failed scalar fits, constant interval indicators, indicator split R-hat ≥ 1.01, bulk ESS < 400, fewer than 20 estimated effective samples in the rarer tail or fewer than five recorded draws per side in any chain. We approximate the standard error of log BF as 1/sqrt(ESS × p × (1 − p)) using the binary indicator ESS. Reported values have Monte Carlo uncertainty even after screening. See [parameter summaries](results/tables/bpp_parameters.tsv), [per-chain topology counts](results/tables/bpp_chains.tsv) and [unthinned trace hashes](results/tables/bpp_manifest.tsv). The ZIP stores every sampled A01 topology after removing the starting tree, plus every 100th target draw from each scalar fit for inspection. Diagnostics always use the full unthinned traces, which can be regenerated with the supplied controls. The `jobname` is shared, so use a separate directory per chain.
