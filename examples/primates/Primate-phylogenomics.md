## Primate phylogenomics · 55 种灵长类的系统发生与全基因组共线性

**Does sampling more loci stabilize the species tree?** In 55 primates, tripling the sample from 72 to 216 loci increased agreement between the IQ-TREE estimate and an earlier, non-overlapping 256-window tree from **46 to 51 of 52 splits**. The two BPP chains on 216 loci shared **no complete rooted topology** among 5,000 retained trees per chain. The largest difference in clade frequency rose from 52.58 to 65.54 percentage points. We retain the chains separately.

[Data, trees and scripts · ZIP](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/PrimateMultispecies.zip) · [BPP diagnostics](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/report/summary.tsv) · [216-locus ML tree](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/data/joint216/tree.nwk) · [12-genome map · PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/atlas/figures/multi.pdf) · [Reproduction guide](https://github.com/Wzhennan-icmm/GenoAstra/tree/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies)

**中文摘要**　将位点数从 72 增至 216，IQ-TREE 与原 256 位点树的一致分支从 46 个增至 51 个。BPP 两条链最常见的树更接近，但链间分歧仍然明显，不能认定整棵物种树已经收敛。共线性主图中，每个物种只占一行，每条色带贯穿全部 12 个代表物种。图中 937 个共享区块来自 298 条命名核染色体及连锁群。

### A single synteny map for 12 primate genomes

[![One chromosome track per genome. Each colored ribbon follows a shared block across all twelve primates.](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/figures/multi.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/figures/multi.pdf)

**Figure 1.** Each of the **937 ribbons** traces one block across all 12 genomes. The left tree orders the tracks by the 384-window ML estimate. Branch lengths are omitted. All tracks use the same physical scale. A prime (′) marks a chromosome reversed for display. Colors identify human chromosomes. The numbers at left give the union of block spans and its fraction of the named nuclear chromosomes in that assembly. Spans include gaps between anchors.

**Follow chromosome 2.** Of its 75 orange blocks, 41 map to chromosome 12 and 34 to chromosome 13 in the chimpanzee assembly. The same two sets map to chromosomes 12 and 11 in the Sumatran orangutan. In the northern white-cheeked gibbon the 75 blocks reach five chromosomes (14, 17, 19, 20 and 22). These chromosome labels are specific to the assemblies. The diagram alone cannot assign a rearrangement to a lineage.

[Vector PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/figures/multi.pdf) · [Editable SVG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/figures/multi.svg) · [Full PNG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/figures/multi.png) · [11,244 intervals](https://github.com/Wzhennan-icmm/GenoAstra/blob/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/multi/segments.tsv) · [Chromosome order](https://github.com/Wzhennan-icmm/GenoAstra/blob/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/figures/layout.tsv) · [Assembly accessions and span](https://github.com/Wzhennan-icmm/GenoAstra/blob/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/figures/summary.tsv)

We chose chromosome-scale assemblies from distinct branches of the 55-species tree. The 12 representatives have the same unrooted topology in the 256- and 384-window ML trees. Scaffold-level tarsier and galago assemblies remain in the phylogenetic analysis. Each ribbon must pass through all 12 tracks, so an empty region can reflect the filtering rule, low marker density or an assembly gap. It does not establish a deletion.

<details>
<summary>How the shared blocks were constructed</summary>

The scan covered **298** named nuclear chromosomes and linkage groups, including available sex chromosomes. We excluded unplaced scaffolds and mitochondria. Each genome was scanned for canonical 21-mers using the same deterministic 1-in-128 hash sample. We retained a word only when it occurred once within the scanned chromosomes of that genome. GenoAstra chained collinear runs of these markers in all 66 genome pairs. Of 48,937 markers shared by all 12 assemblies, 44,315 fell within compatible chain intervals on both axes, with consistent strand, for every pair.

We grouped markers by the chromosome and orientation in every genome. Blocks had to preserve order, contain at least five non-overlapping markers, span at least 100 kb on every track and have a maximum to minimum span ratio ≤3. Consecutive markers could be at most 500 kb apart on any track. After excluding interval overlaps on every track, 40,193 markers remained in the 937 blocks. The union of spans covered 40.1–48.2% of the scanned length per assembly. These fractions measure physical spans. Nucleotide identity was not estimated from the spans. The tree was used only at display time.

Changing the maximum step to 250 kb or 1 Mb yielded 1,275 or 742 blocks. The corresponding spans in human were 0.97 and 1.49 Gb, compared with 1.29 Gb at 500 kb. Block counts depend on fragmentation.

[Gap sensitivity](https://github.com/Wzhennan-icmm/GenoAstra/blob/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/multi/sensitivity.tsv) · [Marker evidence](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/multi/evidence.tsv.gz) · [Block boundaries](https://github.com/Wzhennan-icmm/GenoAstra/blob/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/multi/blocks.tsv) · [66 comparisons, PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/figures/matrix.pdf) · [Pairwise support](https://github.com/Wzhennan-icmm/GenoAstra/blob/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/multi/pairs.tsv)

</details>

### Replication across two non-overlapping locus samples

[![New IQ-TREE tree, branch support, agreement with the earlier tree and taxon recovery by autosome](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/stability.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/stability.pdf)

**Figure 2.** The 256- and 384-window estimates share 50 of 52 splits, with 47 supported at ≥95% in both. Numbers give UFBoot percentages for the 384-window estimate. Green marks splits recovered with at least 95% support in both ML trees. Amber marks shared splits below that threshold in at least one tree. Orange marks splits absent from the earlier estimate. The heat map gives the fraction of selected loci recovered per human autosome. The rightmost columns give counts across the 384-window panel and its 72-window subset.

[PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/stability.pdf) · [SVG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/stability.svg) · [Per-species recovery](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/recovery.tsv) · [All splits](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/comparison/splits55.tsv) · [Per-locus coordinates](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/data/all/loci.tsv)

The 384-window tree joins *N. concolor* to the *N. leucogenys*–*N. siki* pair (50%). The 256-window tree joined *N. gabriellae* instead (54%). *Aotus* moved from the *Cebus*–*Saimiri* branch (71%) to the marmoset and tamarin branch (62%). The two trees have RF = 4. The [contracted tree](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/replicated.nwk) retains only those splits supported at ≥95% in both full ML panels. Its multifurcations indicate uncertainty. This filter does not use the literature tree or the BPP chains.

| 55 species | Windows | Alignment columns | Parsimony-informative sites | Minimum shared bases per species pair |
| --- | ---: | ---: | ---: | ---: |
| First sample | 256 | 229,197 | 54,562 | 56,510 |
| Second sample | 384 | 343,199 | 74,624 | 136,912 |
| Smallest matched subset | 72 | 64,652 | 11,996 | 55,630 |

[Earlier 256-window tree](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/results/current/all/tree.nwk) · [New panel summaries](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/data/summary.tsv) · [Overlap with previous loci](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/data/previous.tsv)

### Comparison with a published species tree

[Kuderna et al. (2023)](https://doi.org/10.1126/science.abn7829) sampled 233 primate species and used about 3,500 ultraconserved elements with flanks. We matched exact binomials to [Data S4](https://raw.githubusercontent.com/ecgenomics/agingprimates/1c33fa8f2fa39bbcd62aa14963df23c108271d7f/inputs/science.abn7829_data_s4.nex.tree), pruned each tree to the same leaves, suppressed degree-two vertices and compared nontrivial unrooted splits. Robinson–Foulds distance (RF) counts splits present in only one of the two trees.

| Estimate | Shared splits, 42 species | RF | Shared splits, 31 species | RF |
| --- | ---: | ---: | ---: | ---: |
| Historical composite | 34/39 | 10 | 25/28 | 6 |
| First 256 windows | 39/39 | 0 | 28/28 | 0 |
| 256 windows, historical accessions | 39/39 | 0 | 28/28 | 0 |
| New 384 windows | 38/39 | 2 | 28/28 | 0 |
| Nested 72 windows | 36/39 | 6 | 28/28 | 0 |
| Nested 144 windows | 36/39 | 6 | 28/28 | 0 |
| Nested 216 windows | 38/39 | 2 | 28/28 | 0 |
| Map-filtered 151 windows | 36/39 | 6 | 28/28 | 0 |

Only 42 of 55 names matched. The excluded 13 include *Aotus nancymaae*, *Hoolock leuconedys* and *Symphalangus syndactylus*. This comparison cannot resolve their placement. Eleven matching accessions belong to [PRJEB67744](https://www.ncbi.nlm.nih.gov/bioproject/1031930), an assembly project linked to that study. The 31-taxon comparison removes those accessions. Other samples and reference biases may still be shared.

Among the 42 common tips, the 216-window estimate groups *N. concolor* with *N. siki*. Data S4 instead groups *N. gabriellae* with *N. siki*. This is the only differing split after pruning. The 384-window sample increased the minimum pairwise overlap 2.42-fold but lost one matching split within *Nomascus*. More sequence did not improve agreement at every node. These comparisons measure reproducibility and concordance. They provide no evidence for greater accuracy than the published study.

[Taxon matches and exclusions](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/comparison/taxa.tsv) · [Baseline distances](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/comparison/topology.tsv) · [Baseline conflicts](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/comparison/discordance.tsv) · [New ML and BPP comparisons](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/report/reference.tsv) · [Differing splits](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/report/differences.tsv)

### Does increasing the locus count stabilize BPP?

We extended the same ranked sample, keeping the initial 72 loci and then adding 72 at each step. The sample order was fixed before fitting trees. All sizes use the same 55 species, the same two starting trees and the same number of saved trees. We also selected **151 of the 216 loci** by a stricter location and strand check across 12 genomes. This last row changes locus composition and count together.

| Loci | Alignment columns | ML splits ≥95% | ML RF to 256 | BPP mode RF | Max. clade gap | Max. half shift | Tree TV | Switches by chain |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 72 | 64,652 | 43 | 12 | 6 | 0.526 | 0.948 | 0.973 | 79 / 44 |
| 144 | 129,142 | 45 | 6 | 6 | 0.651 | 0.962 | 1.000 | 16 / 34 |
| 216 | 193,463 | 46 | 2 | 4 | 0.655 | 0.671 | 1.000 | 27 / 25 |
| 151 of 216 | 135,498 | 46 | 8 | 12 | 0.576 | 0.957 | 0.885 | 31 / 34 |

**Reading the table.** RF compares unrooted splits. The BPP modes are the most frequently sampled rooted trees in two runs, compared after unrooting. The clade gap is the largest between-chain range for a rooted clade observed in ≥5% of any chain. Half shift is the largest absolute change in frequency between the first and second halves of a chain. Tree TV is the total variation distance between empirical distributions of rooted topologies. TV of 1 means the samples share no complete tree. Each switch counts a change in topology between consecutive retained draws.

**Where did the chains disagree?** At 216 loci the clade containing *Nomascus gabriellae*, *N. leucogenys* and *N. siki* occurred in 34.46% and 100% of the two chains. *Papio kindae* and *P. ursinus* grouped together in 11.66% and 59.54%. A large gap can persist even when the modal trees have become more similar. The maximum ordinary split R-hat for binary clade indicators fell from 4.56 to 2.34 to 1.54. An indicator that is constant across all draws has no estimable R-hat. We found insufficient evidence of mixing and did not compute a pooled posterior tree.

**Stricter location check.** Of 216 human windows, 169 fell wholly inside a 12-way interval. The other 11 assemblies supplied 1,840 callable projections for these 169 windows. Of these, 1,839 agreed in location and strand. The query starting at GRCh38 chr6 position 146,027,001 mapped to scaffold `VSMJ02008181.1` in *P. anubis*, outside the named chromosome track. Another 17 windows had missing projections. The strict subset retained the 151 windows with all 12 placements confirmed, across 21 human autosomes. The two modes differed by RF = 12. The maximum clade gap was 0.576 and the maximum half shift was 0.957. Stricter filtering did not restore agreement.

[Selection order](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/data/order.tsv) · [Spatial audit](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/report/spatial.tsv) · [Exceptions](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/report/exceptions.tsv) · [55-species splits](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/report/splits55.tsv) · [Modes and switch counts](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/report/modes.tsv) · [Per-chain frequencies](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/report/clades.tsv) · [Chain halves](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/report/mixing.tsv)

### What changes within the difficult clades?

[![Largest chain differences and clade frequencies at three sample sizes, with one additional 55-species location check](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/report/stability.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/report/stability.pdf)

**Figure 3.** Panel A gives the maximum difference in clade frequency at each sample size. The two right-hand columns give the largest pairwise mode RF and tree TV. Panel B follows one clade per group. Each point is the empirical frequency from a single chain. All four chains in each group retained 20,000 trees apiece.

[PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/report/stability.pdf) · [SVG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/report/stability.svg) · [Focal clades](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/report/focal.tsv) · [Chain pairs](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/report/pairs.tsv)

| Group | Loci | Largest clade gap, by size | Maximum mode RF, by size | Topology switches at the largest size |
| --- | --- | --- | --- | --- |
| Gibbons with human | 220 → 440 → 660 | 0.207 → 0.498 → 0.360 | 0 → 2 → 2 | 87 / 45 / 142 / 138 |
| Papionini | 160 → 320 → 480 | 0.146 → 0.534 → 0.439 | 0 → 2 → 2 | 144 / 132 / 136 / 177 |
| New World monkeys with human | 144 → 288 → 432 | 0.483 → 0.610 → 0.000 | 2 → 0 → 0 | 0 / 0 / 0 / 0 |

**Gibbons.** At 660 loci all four chains contained *N. concolor*, *N. leucogenys* and *N. siki* as a clade in every retained tree. Its ML support rose from 70% to 96% and remained at 96%. Relationships among genera remained sensitive to the analysis. The frequency of *Symphalangus* with *Nomascus* ranged from 0.450 to 0.810 despite 96% ML support. The 256- and 384-window trees place *Nomascus* first among the four genera, as in [Shao et al.](https://doi.org/10.1126/science.abn6919). [Wang et al.](https://doi.org/10.1016/j.cell.2025.10.016) place *Hylobates* first and pair *Hoolock* with *Symphalangus*.

**Baboons.** *P. anubis* and *P. hamadryas* appeared together in every draw at all three sample sizes in the Papionini analysis. In the south, ML changed from *P. cynocephalus* plus *P. ursinus* at 160 loci to *P. kindae* plus *P. ursinus* at 320 and 480 loci. At 480 loci the latter clade had 80% ML support and individual chain frequencies of 0.748–0.947. The two corresponding constrained trees remained compatible with the data (AU p = 0.177 and 0.437). [Evidence of gene flow](https://doi.org/10.1126/science.abn8153) warrants caution in interpreting a single bifurcating tree.

**New World monkeys.** Support for *Aotus* with *Cebus* and *Saimiri* rose from 74% to 94% to 96% in the group ML analysis. At 288 loci, all four BPP modes agreed, but two chains never changed topology and the largest clade gap was 0.610. At 432 loci, four different starting trees yielded the same retained topology, also matching the unrooted ML tree. All 80,000 draws had that topology. This is reproducibility across starts. With no post-burn-in switches, the traces cannot distinguish a concentrated posterior from poor exploration. Both alternative ML candidates had nominal AU p < 0.05 (0.0352 and 0.0212). The 384-window analysis of all 55 species placed *Aotus* differently. The result is specific to this group and locus sample.

**Alternative ML topologies.** IQ-TREE used 10,000 site resamples per approximately unbiased (AU) test. The p-values are nominal and conditional on the candidates. The constrained gibbon alternatives all fix *Hoolock* with *Symphalangus*. The test cannot isolate the effect of the first divergence alone. The AU results assess concatenated sequence likelihoods. They do not diagnose MCMC convergence.

[Baseline tests](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/au/1/tests.tsv) · [Doubled sample](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/au/2/tests.tsv) · [Tripled sample](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/au/3/tests.tsv)

### Inference and reproducibility

**Locus choice.** We retained the 55 original species from a 255-entry inventory and verified the public assembly FASTAs by MD5. We screened 57,143 new 3 kb queries from human autosomes, excluding starts within 40 kb of any of 1,541 earlier starts. Each candidate had to occur in a human self-alignment block and in GenoAstra chains in ≥12 of 24 other chromosome-scale assemblies. Of 42,534 candidates, 13,704 were callable in ≥42 taxa. We sampled across chromosomes with a minimum 2.8 Mb between starts, favoring coverage of poorly represented taxa in the full panel. Selection used no topology scores.

**Alignment.** We projected the central 900 bp of each uniquely retained mapping to human coordinates and omitted insertions relative to human. Full panels retained columns called in ≥70% of species. Group panels required complete data. A taxon could contribute a filtered hit from a short scaffold. This procedure selects conserved, mappable candidate orthologous regions. It does not prove one-to-one orthology across 55 species.

**Model and diagnostics.** IQ-TREE 2.0.7 fitted GTR+G4 with 1,000 ultrafast bootstraps. BPP 4.8.7 used A01 with fixed species assignments, one sequence per observed taxon and locus, JC69, a strict clock and variable locus rates. The full panel used 2,000 burn-in iterations, gibbons 5,000 and the other groups 4,000. We retained every second draw. The two full-panel starts used the historical and 256-window trees. We checked baseline alignments byte for byte and reused eight matching baseline chains. We ran 36 new chains. The 760,000 retained trees exclude the initial state. The diagnostics cover topology sampling only.

**Limits.** More loci can concentrate parameter distributions within a topology and make transitions between alternative trees difficult ([Flouri et al. 2018](https://doi.org/10.1093/molbev/msy147)). The observed chain disagreements cannot by themselves distinguish incomplete lineage sorting, introgression, model misspecification or sampling error. No migration model was fitted. The [BPP manual](https://bpp.github.io/bpp-manual/bpp-4-manual/) describes the clock and substitution assumptions. Use the [contracted ML tree](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/replicated.nwk) to summarize replicated splits.

**Reproduce the figures.** GenoAstra 4.0.1-gpu27 supplies the chaining, chromosome layout, SVG drawing and tree comparison routines. The case scripts implement the shared-marker intersection and trace checks. Window mapping used minimap2 2.26. With Python and NumPy installed, verify the archived files and redraw the two new figures from the repository root.

```bash
git clone --single-branch -b examples/primate-55 https://github.com/Wzhennan-icmm/GenoAstra.git
cd GenoAstra
git checkout 74a15df6248bf434148a615a2aac25b90f6261e4
d=examples/primates/multispecies
(cd "$d/atlas" && sha256sum -c SHA256SUMS)
(cd "$d/results" && sha256sum -c SHA256SUMS)
python3 "$d/plot_multi.py" --data "$d/atlas/multi" --out redraw
cp "$d/results/report/"{summary,focal}.tsv redraw/
python3 "$d/plot_chains.py" redraw
```

[Run guide](https://github.com/Wzhennan-icmm/GenoAstra/tree/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies) · [Assembly list](https://github.com/Wzhennan-icmm/GenoAstra/blob/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results/panel.tsv) · [Archive and checksums](https://github.com/Wzhennan-icmm/GenoAstra/tree/74a15df6248bf434148a615a2aac25b90f6261e4/examples/primates/multispecies/results) · [Earlier analysis and sensitivity tests](https://github.com/Wzhennan-icmm/GenoAstra/blob/2a89cda36151eea0cc7e07afd6cc3eebb8699c7b/examples/primates/Primate-phylogenomics.md) · [Writing guide](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Writing-a-case-study)
