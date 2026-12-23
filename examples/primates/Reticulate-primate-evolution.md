## Case 3 · Reticulate evolution in baboons and crested gibbons

**Summary.** A network with one cycle predicted held-out quartet frequencies better than a tree for the focal crested gibbons in **6,642 windows**. The same cycle layout recurred in 19 of 20 chromosome resamples and in 16 of 20 after replacing the *Nomascus siki* assembly. In **5,517 baboon windows**, the first cycle improved prediction across *Papio* but had little effect on the southern trio. The data leave the direction of gene flow unresolved.

[Study design](#study-design) · [Phylogenetic results](#phylogenetic-results) · [Genome synteny](#genome-synteny) · [Interpretation](#interpretation-and-limitations) · [Reproducibility](#data-and-reproducibility) · [中文摘要](#中文摘要)

[Synteny PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/multi.pdf) · [Network PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/figures/networks.pdf) · [Assemblies](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/provenance.tsv) · [Data](https://github.com/Wzhennan-icmm/GenoAstra/tree/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results) · [Analysis code](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/README.md)

### Study design

We revisited two conflicts from [Case 2](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Primate-phylogenomics). The southern baboon comparison involved *Papio ursinus*, *P. kindae* and *P. cynocephalus*. The crested gibbon comparison involved *Nomascus siki*, *N. gabriellae* and *N. concolor*. We replaced the yellow baboon or the southern white-cheeked gibbon and repeated each comparison at the same callable sites. We also changed the outgroup and tested closely related species.

GenoAstra projected 3 kb tiles from *P. anubis* and *N. leucogenys*, chained anchors, selected callable columns and rendered the figures. We required a self chain and at least two comparison chains. The complete matrices retain 4,877,177 and 5,862,832 aligned bases, respectively. Each projected human interval is at least 10 kb from windows in the previous analyses. Windows are sparse, enriched for conserved mappable sequence and unsuitable for delimiting introgressed tracts. We resampled 20 or 25 autosomes, grouping 20A and 20B together.

<details>
<summary>Assembly selection, file checks and sensitivity to the source FASTA</summary>

We selected **38 assembly accessions from a 255-entry collection**. NCBI FASTA files matched 32 inventory files in byte count, MD5 and SHA-256, including every focal species and both hybrid-labelled assemblies. Six same-accession outgroup downloads differed (*Macaca mulatta*, both *Pongo*, both *Pan* and *Gorilla gorilla*). The reason for the file difference is unresolved. Requiring only the exact matches and rebuilding the matrices gave D = −0.0829 in 5,710 baboon windows and −0.1811 in 7,130 gibbon windows. The two analyses overlap in loci.

Two [PGDP](https://www.ncbi.nlm.nih.gov/bioproject/1031930) assemblies, [PD_0213](https://www.ncbi.nlm.nih.gov/biosample/SAMEA112482966) and [PD_0099](https://www.ncbi.nlm.nih.gov/biosample/SAMEA112482874), brought the total to **40 distinct assemblies**. The panels contain 21 and 20 tips, with human shared for coordinate checks. [Source files and checksums](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/provenance.tsv) · [Inventory-only sensitivity](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/matched.tsv)

</details>

### Phylogenetic results

#### Allele sharing after a specimen change

Patterson’s D is the normalized difference in discordant site counts, (ABBA − BABA)/(ABBA + BABA). A negative value indicates more P1–P3 sharing than P2–P3 sharing under the specified P1–P2 guide. That pattern is also expected if P1 and P3 are actually sisters.

[![D estimates and chromosome uncertainty across outgroups and assembly swaps](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/figures/sharing.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/figures/sharing.pdf)

**Figure 1. Allele sharing across outgroups.** Lines show ±1.96 chromosome jackknife standard errors. Circles at right use a separate sign-flip test with Holm correction over 50 contrasts per mask. All outgroups reuse the same ingroup sequences. [PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/figures/sharing.pdf) · [Counts](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/outgroups.tsv) · [Chromosomes](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/site_blocks.tsv) · [Paired differences](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/paired.tsv)

| Focal contrast, in P1 / P2 / P3 order | Assembly changed | ABBA / BABA | D | Adjusted P | Outgroups passing, all / transversions |
|---|---|---:|---:|---:|---:|
| *P. ursinus / P. kindae / P. cynocephalus* | 1002 | 1,530 / 1,826 | −0.0882 | 0.244 | 3 of 11 / 0 of 11 |
| Same, with a second yellow baboon | PD_0213 | 1,672 / 1,831 | −0.0454 | 0.942 | 0 of 11 / 0 of 11 |
| *N. siki / N. gabriellae / N. concolor* | KIZ-2021_17 | 1,675 / 2,409 | −0.1797 | 0.00000572 | 14 of 14 / 14 of 14 |
| Same, with a second southern white-cheeked gibbon | PD_0099 | 1,644 / 2,419 | −0.1907 | 0.00000298 | 14 of 14 / 14 of 14 |

Counts, D and adjusted P use *Theropithecus gelada* or *Hoolock leuconedys* and all substitutions. With 20,000 paired chromosome resamples, the change in D was **+0.0428** for the yellow baboon (95% percentile interval +0.0065 to +0.0775) and **−0.0110** for *N. siki* (−0.0460 to +0.0241). The baboon interval included zero with transversions alone. The substitution changes both specimen and assembly. These are sensitivity tests with one sequence per tip.

<details>
<summary>Allele sharing in close relatives and hybrid controls</summary>

**Southern baboons.** Comparing the yellow baboons directly, PD_0213 shared more alleles with *P. anubis* than 1002 did. With gelada as outgroup we counted 1,618 versus 1,137 sites (D = +0.175, adjusted P = 0.0033). With *Lophocebus aterrimus* the estimate was +0.133 (adjusted P = 0.0058). The signal also involved *P. hamadryas* and *P. papio* with gelada. Because [gelada may have exchanged genes with baboons](https://doi.org/10.1111/mec.17514), we extended the comparison to all 11 outgroups. The *P. anubis* contrast survived correction in all 11 with all substitutions (D = +0.130 to +0.175), including drill (+0.139) and rhesus macaque (+0.140). It passed in only one of 11 with transversions alone, although all estimates remained positive. A northern affinity in one yellow assembly can change the southern comparison. Local ancestry, population structure, reference choice and assembly differences remain possible explanations.

**Crested gibbons.** Replacing *N. siki* with *N. leucogenys* retained the *N. concolor* contrast against both *N. gabriellae* (D = −0.170) and *N. annamensis* (−0.151). When the two white-cheeked species were compared directly against *N. concolor*, D was +0.010 or +0.024 depending on the *N. siki* assembly (both adjusted P = 1). The excess extends to both white-cheeked species. It cannot by itself identify a recent, species-specific *siki–concolor* pulse.

A separate contrast distinguished the two buff-cheeked species. *N. annamensis* shared more alleles with *N. leucogenys* than *N. gabriellae* did (D = +0.0979, adjusted P = 0.0151 with *Hoolock* and +0.1030, adjusted P = 0.0102 with *Symphalangus*). This contrast passed with 14 of 14 outgroups using all substitutions and six of 14 with transversions. However, explicitly comparing the two white-cheeked species in the unrooted quartet (*gabriellae*, *annamensis*, *leucogenys*, *siki*) gave adjusted P = 0.474 or 0.349. There is insufficient evidence for an affinity unique to *N. leucogenys*. These are exploratory comparisons. [68 follow-up tests per mask](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/relatives.tsv) · [Alternative guides](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/site_rotations.tsv) · [Hybrid-labelled controls](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/controls.tsv) · [125 outgroup contrasts per mask](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/external.tsv) · [Four unrooted controls](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/unrooted.tsv)

</details>

#### Incomplete lineage sorting under a single tree

A simple multispecies coalescent (MSC) tree allows extensive incomplete lineage sorting (ILS). For each four-taxon tree, the expected discordant frequencies coincide and neither exceeds the concordant frequency. We tested both constraints under **each of the three resolutions** using chromosome blocks. We retained the largest of the three guide-specific P values before correcting the four focal comparisons within each treatment. This can detect two common resolutions and a rarer third even when the two leaders are similar.

| Panel | P1–P2 | P1–P3 | P2–P3 | Adjusted P | Resolved after SH filter | Filtered adjusted P |
|---|---:|---:|---:|---:|---:|---:|
| Southern baboons · 1002 | 1,941 | 1,881 | 1,694 | 0.00435 | 2,605 | 0.0257 |
| Southern baboons · PD_0213 | 1,921 | 1,860 | 1,735 | 0.0522 | 2,630 | 0.0974 |
| Crested gibbons · KIZ-2021_17 | 2,240 | 2,419 | 1,983 | 0.0000544 | 2,857 | 0.000409 |
| Crested gibbons · PD_0099 | 2,279 | 2,424 | 1,939 | 0.000223 | 2,854 | 0.000409 |

One baboon window lacked a parsimony-informative site. The SH filter collapses edges with SH-aLRT support below 50%, missing support or length at most 10⁻⁶. The counts above are from unfiltered trees. The two right columns use resolved quartets after contraction. Sign exchanges assume independent, sign-symmetric chromosome scores at the null boundary. The results diagnose a mismatch with the simple tree model. Gene-tree error and ancient population structure can also produce conflict.

<details>
<summary>Window votes, transversions and related quartets</summary>

As a check independent of the ML tree search, we let each window with a unique leading 2:2 site pattern vote once. We discarded ties. With all substitutions, the adjusted P values were 0.0049 and 0.0723 for the two yellow assemblies and 0.0049 and 0.00144 for the two *N. siki* assemblies. **None of the four transversion-only window votes passed correction.** This stricter check retains only 1,173–1,309 windows. It tests the full tree constraints, whereas Figure 1 tests a single guide using all discordant sites.

In an exploratory set of related quartets, all six combinations of a white-cheeked assembly, a buff-cheeked species, *N. concolor* and *Hoolock* deviated from a simple MSC tree after adjusting 12 tests. They also passed after weak edges were collapsed. These comparisons share loci and species.

[Quartet counts](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/quartets.tsv) · [Four-tip votes](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/four_tip.tsv) · [Related quartets](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/neighborhood.tsv) · [Test implementation](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/quartets.py)

</details>

#### Network prediction on held-out chromosomes

We fitted all 35 quartets of six *Papio* species and gelada, or all 15 quartets of five *Nomascus* species and *Hoolock*. SNaQ compared a tree with models allowing one or two reticulations. We fitted odd chromosomes, predicted even chromosomes with **all parameters fixed**, then reversed the split. The score is the change in natural log predictive probability per 1,000 resolved gene quartets. Larger is better. The focal subset contains all three target species and each possible fourth tip.

[![Fitted cycle neighborhoods and recurrence under chromosome resampling](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/figures/networks.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/figures/networks.pdf)

**Figure 2. Full-data fits with at most one cycle.** Spokes collapse attached subtrees. Layout recurrence counts matches among 20 chromosome bootstrap fits per panel, allowing rotation and reflection. This is a coarse stability measure. Neither the drawing nor a fitted inheritance parameter establishes the direction, timing or amount of introgression. [PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/figures/networks.pdf) · [Extended Newick and scores](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/models.tsv) · [Layouts](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/cycle_bootstrap.tsv)

| Focal set | All quartets, first cycle | Focal trio, first cycle | Focal trio, additional gain allowing a second cycle | Full layout recovered |
|---|---:|---:|---:|---:|
| *Papio* · 1002 | +0.734 | ≈0 | +0.636 | 5/20 |
| *Papio* · PD_0213 | +0.637 | ≈0 | +0.807 | 4/20 |
| *Nomascus* · KIZ-2021_17 | +0.362 | +0.311 | −0.002 | 19/20 |
| *Nomascus* · PD_0099 | +0.804 | +0.886 | ≈0 | 16/20 |

**Baboons.** In both one-cycle fits, the three southern species attach together. Allowing a second cycle improved the southern score in both folds with each yellow assembly. The improvement was uneven across chromosomes and one of the two training fits per assembly could not be rooted on gelada. These models motivate a more complex history. They do not establish two independent pulses.

**Crested gibbons.** The same five groups occur around the cycle for both assemblies. The two buff-cheeked species attach together. The two full-data fits retained one cycle even when a second was allowed. Both prediction folds favored one cycle over a tree for the focal subset. The exact layout changed after weak-edge contraction, and the resulting full-data fits could not be rooted on *Hoolock*. In an eight-tip analysis with three gibbon outgroups, the focal gain was +0.785.

[![Changes in prediction for each chromosome fold and panel](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/figures/validation.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/figures/validation.pdf)

**Figure 3. Held-out predictions.** Each comparison uses a tree fitted to the same panel and treatment. A fold is labeled by its test chromosomes. COP and DH79 are two hybrid-labelled assemblies substituted individually for *P. cynocephalus*. They are excluded from the primary species network. [PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/figures/validation.pdf) · [Fold scores](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/cv.tsv) · [Individual quartets](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/quartet_scores.tsv) · [Chromosomes](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/chr_scores.tsv)

<details>
<summary>Verification of all 375 training scores</summary>

**Numerical check.** Three of 375 training scores disagreed with those reconstructed from the exported quartet probabilities. We held the topology fixed and re-estimated parameters on the original training data for two gibbon bootstrap fits and the even-chromosome training fold of the eight-tip analysis. All 375 scores then agreed within 0.0001. The focal eight-tip gain changed from −5.821 to +0.785. The main-panel scores and cycle counts were unchanged. [Before](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/before_refit.tsv) · [After](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/training_checks.tsv)

</details>

#### BPP topology sampling and conditional introgression models

We drew two non-overlapping sets of 100 windows, five per baboon chromosome or four per gibbon chromosome. We selected windows by a hash of their coordinates, without consulting variability, D or gene trees. For each of nine ordered triplets we used BPP 4.8.7 with four chains for each of five analyses. The sets reuse genomes and are subsets of the D and network data. The BPP fits therefore provide a method comparison on overlapping data.

- **A01** explored all three rooted topologies without fixing a sister pair. Each chain started from one of the three resolutions.
- **A00 under the MSC** fixed ((X,Y),Z) to estimate population sizes and divergence times. We calculated the expected fraction of discordant genealogies under ILS from each draw.
- **A00 under MSci** allowed a pulse from Z to Y or from Y to Z under a uniform prior on the inheritance probability φ. We also fitted Z to Y with a Beta(1,4) prior.

[![Topologies, expected discordance and interval evidence in disjoint panels](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/figures/bpp.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/figures/bpp.pdf)

**Figure 4. Replication across windows.** X, Y and Z refer to the species codes on the left. The first and second entries refer to panels A and B. Pcyn and YC2 denote yellow baboons 1002 and PD_0213. Nsik and NS2 denote *N. siki* KIZ-2021_17 and PD_0099. The two alternate guide rows repeat the same A01 taxon sets with reordered tips and fresh seeds. In the last three column groups, a Bayes factor above one favors φ > 0.05 over φ ≤ 0.05 *within the indicated MSci history*. The ratio divides the posterior odds by the prior odds, with either side assigned the normalized restricted prior. It cannot establish a point null of no gene flow or identify a direction by comparing columns. [PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/figures/bpp.pdf) · [Species codes](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/provenance.tsv) · [A01 chains](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/bpp_chains.tsv) · [MSC and MSci](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/bpp_fits.tsv) · [Interval tests at 0.01 and 0.05](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/bpp_intervals.tsv)

**Convergence.** The first pass used 360 chains, each with 15,000 burn-in and 80,000 retained draws. Three A01 analyses and one MSci analysis failed a diagnostic. We replaced each with four new chains, each with 30,000 burn-in and 240,000 retained draws. After the reruns, **72/72 fixed histories passed**. The maximum R̂ for the rerun *siki* to *concolor* model fell from 1.0277 to 1.0055 and its minimum bulk ESS increased from 179 to 829. We report 106 of 108 interval factors. The 0.01 tests in the reverse alternative-guide fits for panel B of each genus lacked precision. Of 18 A01 fits, 13 met the mixing screen, three were concentrated and two were invariant. The last two classes provide limited information on mixing. We used rank-normalized R̂ < 1.01 and bulk and tail ESS ≥ 400 for scalar fits, plus checks on interval sampling. The topology screen compares chain modes, clade frequencies, half-chain shifts and mixing of variable clades. [First pass](https://github.com/Wzhennan-icmm/GenoAstra/tree/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/first_pass) · [Topology diagnostics](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/bpp_summary.tsv) · [Scalar diagnostics](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/bpp_parameters.tsv)

**Southern baboons.** With yellow baboon 1002, A01 favored *ursinus–cynocephalus* in A (mean frequency 0.64) and *ursinus–kindae* in B (0.97, concentrated). With PD_0213, both sets favored *ursinus–kindae* (0.66 and 0.99, the latter concentrated). Under a fixed *kindae–ursinus* guide, MSC median discordance was 58.5% and 48.1%. In the model allowing a yellow-to-chacma pulse, the interval factor was **4.60 in A and 0.20 in B**. Changing the yellow assembly gave **0.74 and 0.46**. With a *cynocephalus–ursinus* guide the alternative *kindae* pulse had stronger support in B. An apparent pulse can compensate for the choice of backbone.

**Crested gibbons.** All four primary and replacement A01 panels passed the topology screen. In A, *N. siki* grouped with *N. concolor* (mean frequencies 0.81 and 0.93). In B it grouped with *N. gabriellae* (0.80 and 0.60). Under the fixed *siki–gabriellae* guide, the original MSC median discordance was 61.6% and 55.1%. For the proposed *concolor* to *siki* pulse, the interval factor changed from 2.16 to 0.28 between panels. The reverse model with PD_0099 yielded 11.40 and 2.82. For *concolor* to *siki* in the original panel A, the posterior median φ shifted from 0.56 to 0.21 under the alternative prior. The supported sister pair changes with loci despite adequate within-panel mixing.

<details>
<summary>Conditional pulse models for closely related species</summary>

**Close-relative tests.** All-site D consistently distinguished the two yellow assemblies in their affinity to olive baboon. For the three-species guide ((*ursinus*, PD_0213), *anubis*), allowing an olive-to-yellow pulse yielded factors of 0.55 and 0.89. For ((*gabriellae*, *annamensis*), *leucogenys*), the proposed *leucogenys* to *annamensis* pulse yielded 0.19 and 0.06. The D screen and the three-tip pulse tests use different contrasts and locus counts. Neither observation warrants a species-specific arrow.

[Inputs and reduced traces](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/bpp.zip) · [Unthinned trace hashes](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/tables/bpp_manifest.tsv) · [BPP implementation](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/bpp.py) · [MSci model](https://doi.org/10.1093/sysbio/syaa001)

</details>

### Genome synteny

How do chromosome arrangements differ across the two groups? We compared **five papionins and four gibbons** using the same chromosome-scale layout as [Case 2](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Primate-phylogenomics#genome-synteny). Every ribbon connects the same block across all nine genomes. The map includes both *Papio* species with chromosome assemblies in the screen and representatives of all four gibbon genera.

[![Nine full genome tracks ordered by the Case 2 tree, with chromosome-scale ribbons connecting all five papionins and four gibbons](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/multi.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/multi.pdf)

**Figure 5. Genome-wide synteny in papionins and gibbons.** Each of the **474 ribbons** passes through nine tracks on a common physical scale. Colors identify the *Papio anubis* chromosome. The tree on the left gives the order of the species in the pruned 60-taxon maximum-likelihood tree. Chromosome labels follow each assembly. A prime (′) marks reversal for display. The values beside each species give the total non-overlapping block span and its percentage of the plotted track.

[Vector PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/multi.pdf) · [Editable SVG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/multi.svg) · [Full PNG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/multi.png) · [All 4,266 intervals](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/segments.tsv) · [Chromosome order](https://github.com/Wzhennan-icmm/GenoAstra/blob/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/layout.tsv) · [Display tree](https://github.com/Wzhennan-icmm/GenoAstra/blob/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/display_tree.nwk) · [Per-genome coverage](https://github.com/Wzhennan-icmm/GenoAstra/blob/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/summary.tsv)

**Follow the blue ribbons from chromosome 1.** All 27 blocks on olive baboon chromosome 1 map to chromosome 1 in both the Guinea baboon and the gelada. In the northern white-cheeked gibbon, the same blocks occur on chromosomes 12 (11 blocks), 24 (8), 5 (6) and 9 (2). In the eastern hoolock gibbon they span five chromosomes. The map shows how these intervals are distributed today. Assigning individual rearrangements to ancestral branches would require additional evidence.

The **4,266 intervals** span 74.7–90.7% of the plotted sequence per genome. Four Y chromosomes have no qualifying nine-way blocks and remain visible on the map.

**Scope of the comparison.** We retained *P. anubis* and *Nomascus leucogenys*, the two reference species used for window discovery. The other seven assemblies in the earlier comparison were at scaffold or contig level. We selected chromosome-scale relatives for this map, including chromosome-level versions of *P. papio* and *Theropithecus gelada*. The D, SNaQ and BPP analyses above retain their original species and samples. The ribbons show chromosome structure and cannot identify the direction or boundaries of gene flow.

<details>
<summary>Genome accessions and sequence coverage</summary>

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

The 203 chromosome and linkage-group records span 25.75 Gb. The last column divides displayed sequence length by the size of the primary nuclear assembly. Available sex chromosomes are included. We retained the two separately deposited parts of *P. anubis* chromosome 20 as 20A and 20B. LG01–LG22 are the deposited linkage groups of the pileated gibbon. The remaining unlocalized and unplaced sequences are excluded.

[Assembly manifest](https://github.com/Wzhennan-icmm/GenoAstra/blob/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/panel.tsv) · [Sequence accessions and lengths](https://github.com/Wzhennan-icmm/GenoAstra/blob/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/chromosomes.tsv) · [FASTA and report checksums](https://github.com/Wzhennan-icmm/GenoAstra/blob/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/checksums.tsv)

</details>

<details>
<summary>Shared-block criteria and sensitivity to marker spacing</summary>

GenoAstra evaluated all 36 species pairs. For each pair we sampled canonical 21-mers at 1/128, restricted them to unique occurrences in the chromosome sets and chained collinear runs. For the nine-way intersection, we used a deterministic subset at 1/2,048. Of 110,273 markers shared by the nine assemblies, 106,135 fell within strand-compatible chain intervals in all 36 comparisons.

Each block requires at least five non-overlapping markers in consistent order on every chromosome track, at least 100 kb of span per species and a maximum threefold length ratio. We allowed successive markers to be at most 500 kb apart on every track. After excluding overlapping intervals, the map retained 103,100 markers. All accepted blocks are drawn.

Changing the maximum step to 250 kb or 1 Mb yielded 846 and 361 blocks, respectively. Spans include intervening gaps. The percentage in the figure measures the union of block spans on a track. An uncolored interval may reflect divergence, assembly gaps or failure of the shared-block criteria in any one of the nine species.

[Pairwise evidence](https://github.com/Wzhennan-icmm/GenoAstra/blob/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/pairs.tsv) · [Shared markers](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/evidence.tsv.gz) · [Block boundaries](https://github.com/Wzhennan-icmm/GenoAstra/blob/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/blocks.tsv) · [Spacing sensitivity](https://github.com/Wzhennan-icmm/GenoAstra/blob/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/sensitivity.tsv) · [Coordinates used in the SVG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/displayed.tsv)

</details>

### Interpretation and limitations

*Nomascus* has a repeatable departure from a single tree at the clade level, while its local sister pair and conditional pulse evidence vary. For *Papio*, both the yellow baboon sampled and the number of permitted cycles affect which part of the history is recovered. A second cycle merits testing in geographically replicated samples. The analyses do not establish which lineage contributed genetic material to another.

Population studies already document geographically structured gene flow in baboons ([Rogers et al., 2019](https://doi.org/10.1126/sciadv.aau6947), [Sørensen et al., 2023](https://doi.org/10.1126/science.abn8153)) and gene flow among *Nomascus* species ([Wang et al., 2026](https://doi.org/10.1016/j.jgg.2025.07.004)). The contribution here is a reproducible test of **which relationships survive a specimen change and predict additional chromosomes**. The genomes lack the population replication needed to reconstruct a uniquely directed history or establish superior phylogenetic accuracy.

### Data and reproducibility

#### Verify the archived results

```bash
git clone --single-branch --branch examples/primate-55 https://github.com/Wzhennan-icmm/GenoAstra.git
cd GenoAstra
git checkout f8972c58c65eaccd9dcb94d0390f5d9086e72b15
bash examples/primates/reticulation/run.sh audit ../audit03
```

The audit verifies file hashes and rebuilds the prediction tables and SVGs. [Full commands and filters](https://github.com/Wzhennan-icmm/GenoAstra/blob/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/README.md) · [Baboon matrices](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/bab.zip) · [Gibbon matrices](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/ape.zip) · [Gene trees and network fits](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/networks.zip) · [SHA-256](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/f8972c58c65eaccd9dcb94d0390f5d9086e72b15/examples/primates/reticulation/results/SHA256SUMS)

#### Reproduce the analyses

Mapping used minimap2 2.26. IQ-TREE 2.0.7 estimated the window trees under HKY. Julia 1.11.9 ran [SNaQ 1.2.1](https://juliaphylo.github.io/SNaQ.jl/dev/lib/public/) with PhyloNetworks 1.5.0. The approach follows [Solís-Lemus and Ané](https://doi.org/10.1371/journal.pgen.1005896). See [Allman et al.](https://doi.org/10.1007/s11538-024-01339-4) for limits on identifying cycles and inheritance parameters. Earlier BPP convergence and conditional pulse fits are reported in [Case 2](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Primate-phylogenomics).

#### Verify and redraw Figure 5

From the repository root in the checkout above, switch to the archived chromosome analysis. The following commands verify the figure and redraw it from the published native intervals.

```bash
git checkout c7013f6186b0f370753cbff75c742d905ed84533
d=examples/primates/reticulation/chromosomes
(cd "$d/results" && sha256sum -c SHA256SUMS)
python3 "$d/verify.py" "$d/results"
python3 examples/primates/multispecies/plot_multi.py \
  --tree examples/primates/conflict/results/trees/sixty/concat.nwk \
  --data "$d/results" --out "$d/results" --names "$d/names.tsv" \
  --display-clade Nleu Hleu Ssyn Hpil \
  --title "Genome-wide synteny in papionins and gibbons"
```

The verifier checks 474 complete paths and 4,266 native intervals. The [full protocol](https://github.com/Wzhennan-icmm/GenoAstra/blob/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/README.md) includes sequence downloads, chaining and vector export. [SHA-256](https://github.com/Wzhennan-icmm/GenoAstra/blob/c7013f6186b0f370753cbff75c742d905ed84533/examples/primates/reticulation/chromosomes/results/SHA256SUMS)

### 中文摘要

在冠长臂猿中，单环模型对留出染色体上的四元组频率预测更好，更换南白颊长臂猿组装后仍能观察到这一优势。在狒狒中，第一个环主要改善了南部三个物种以外的预测。72 个固定历史模型均通过参数诊断，部分物种的姐妹群关系仍随位点选择而改变。图 5 展示 5 种狒狒族物种与 4 种长臂猿的全基因组共线性。474 个区块贯穿全部九条轨道，覆盖各轨道长度的 74.7% 至 90.7%。共线性图单独选用染色体级近缘物种，基因流检验仍使用原有样本。

---

[All applications](https://github.com/Wzhennan-icmm/GenoAstra/wiki) · [Case 1 · Rice](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Rice-phylogenomics) · [Case 2 · Primates](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Primate-phylogenomics) · [Case 3 · Reticulate evolution](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Reticulate-primate-evolution)
