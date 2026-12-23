## Case 2 · Primate phylogenomics

**Summary.** Across 60 primate genomes, ASTRAL and concatenated maximum likelihood (ML) agreed on **55 of 57 internal splits**. The two differences involved *Macaca* and *Nomascus*. In southern baboons, two disjoint locus sets favored different sister pairs even when local BPP chains mixed well. Neither treatment of population size resolved poor mixing in the 55-species BPP analysis.

[Study design](#study-design) · [Phylogenetic results](#phylogenetic-results) · [Genome synteny](#genome-synteny) · [Interpretation](#interpretation-and-limitations) · [Reproducibility](#data-and-reproducibility) · [中文摘要](#中文摘要)

[Synteny PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/figures/multi.pdf) · [Tree PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/figures/tree.pdf) · [BPP diagnostics](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/global/comparison.tsv) · [Conservative tree](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/tables/scaffold55.nwk) · [Allele sharing](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/tables/concordant_tests.tsv) · [Data and code](https://github.com/Wzhennan-icmm/GenoAstra/tree/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict)

### Study design

We asked which branches persisted after changing the loci, the taxa or the inference method. We added five assemblies to the original 55 while retaining the same 384 windows. We analyzed a nested set of 216 loci in the original 55 species with BPP and used additional gibbon and papionin windows to examine the conflicting relationships.

GenoAstra projected the central 900 bp of uniquely retained 3 kb mappings onto GRCh38 and rendered the figures. Candidate windows had to be supported by synteny chains in at least 12 comparison assemblies. Held-out starts are ≥70 kb from 3,063 previous starts and ≥140 kb apart within a panel. The chromosome comparison used 12 representatives with chromosome-scale assemblies.

### Phylogenetic results

#### Branch support and concordance

[![ASTRAL tree with a numbered concordance table for each of 57 branches. Five additional genomes are shaded green.](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/figures/tree.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/figures/tree.pdf)

**Figure 1. ASTRAL species tree and branch concordance.** The panel adds *Papio papio*, *Theropithecus gelada*, *Nomascus annamensis*, *Macaca cyclopis* and *M. thibetana thibetana*. The numbers on the tree index the table. LPP is the ASTRAL local posterior probability and q₁ is its normalized quartet support. gCF and sCF summarize concordance among decisive gene trees and sites, respectively. ML gives ultrafast bootstrap support on the matching split. SH records whether ASTRAL retained the split after weak gene-tree edges were collapsed. A dash denotes an absent split.

[Editable SVG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/figures/tree.svg) · [Branch key](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/tables/branch_ids.tsv) · [ASTRAL Newick](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/trees/sixty/astral.nwk) · [ML Newick](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/trees/sixty/concat.nwk) · [All concordance factors](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/tables/concordance.tsv) · [Added accessions](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/data/sources.tsv)

We kept the original 343,199 columns across 384 loci and verified all 55 earlier sequences byte for byte. On the shared tips the expanded ASTRAL tree retained **52/52** earlier ASTRAL splits. ML retained **51/52**. Collapsing gene-tree branches with SH-aLRT below 50% or length ≤10⁻⁶ substitutions per site made the two 60-tip estimates agree at all 57 splits. The sensitivity to contraction matters because most windows are short.

<details>
<summary>Compare tree distances across seven panels</summary>

| Panel | Tips | Windows | Gene trees | Shared ASTRAL / ML splits | RF | RF after contraction vs ML |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original | 55 | 384 | 384 | 52/52 | 0 | 2 |
| Nested BPP panel | 55 | 216 | 216 | 50/52 | 4 | 4 |
| Expanded | 60 | 384 | 384 | 55/57 | 4 | 0 |
| Gibbons with human | 12 | 660 | 660 | 7/9 | 4 | 4 |
| Gibbons, held out | 12 | 10,404 | 10,402 | 8/9 | 2 | 2 |
| Papionins | 11 | 480 | 480 | 7/8 | 2 | 2 |
| Papionins, held out | 11 | 9,830 | 9,825 | 7/8 | 2 | 2 |

RF counts nontrivial unrooted splits present in one tree only. Seven test windows lacked parsimony-informative columns. One more gibbon gene tree became completely unresolved after contraction. The two clade-specific samples can overlap in genomic position. They are disjoint from windows used in the earlier analyses.

</details>

**Comparison with published work.** Among the 46 exact name matches to [Kuderna et al. (2023), Data S4](https://doi.org/10.1126/science.abn7829), the uncontracted ASTRAL estimate shared 42/43 splits. ML and contracted ASTRAL each shared 43/43. On the same 42 names as the earlier comparison, ML rose from 38/39 to 39/39 and uncontracted ASTRAL stayed at 38/39. All three recovered 28/28 on the earlier 31-species subset excluding 11 project-linked accessions. These comparisons measure agreement. The sampling overlap and omitted taxa prevent a claim of greater accuracy.

[Matched taxa](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/tables/matched.tsv) · [External benchmark](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/tables/benchmark.tsv) · [Dataset summaries](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/tables/datasets.tsv) · [Test splits](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/tables/replication_splits.tsv)

#### Allele sharing and incomplete lineage sorting

The neutral multispecies coalescent (MSC) predicts equal probabilities for the two discordant gene genealogies of a rooted triplet. We tested this symmetry in the site patterns and in inferred gene trees. Gene-tree error, ancestral structure, an incorrect guide tree and mapping bias can also generate or obscure asymmetry.

[![All 28 site-pattern tests, with chromosome jackknife uncertainty, guide sensitivity and transversion-only results.](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/figures/sharing.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/figures/sharing.pdf)

**Figure 2. Allele sharing under alternative guide trees.** For ((P1,P2),P3) and outgroup O, D = (ABBA − BABA)/(ABBA + BABA). Positive D indicates excess P2–P3 sharing. The bars are ±1.96 jackknife SE. P values come from two-sided sign flips of chromosome scores with Holm adjustment within each family. “All guides” applies Holm to the largest unadjusted P among three possible sister pairs. The outgroup or representative substitutions and transversion tests are separate sensitivity checks.

The smaller panels yielded **0/28** significant site tests. In the held-out windows, **8/28** passed under the specified guide and **3/28** passed the all-guide test. The raw and contracted gene-tree tests rejected symmetry in **6/28** and **5/28**, respectively. Tests on the same windows share information.

| Test and P1 / P2 / P3 | D | Adjusted P | All guides | Transversions | Gene trees, raw / collapsed |
| --- | ---: | ---: | ---: | ---: | ---: |
| Q02 · Hleu / Ssyn / Hmol | +0.0832 | 0.000103 | 0.000107 | 0.0198 | 0.00110 / 0.000206 |
| Q15 · Nleu / Nsik / Ngab | +0.0906 | 0.0258 | 0.0298 | 0.368 | 1 / 1 |
| Q18 · Nsik / Ngab / Ncon | −0.1613 | 0.000191 | 0.0298 | 0.000695 | 0.0000744 / 0.0000496 |
| Q28 · Purs / Pkin / Pcyn | −0.0983 | 0.00142 | 1 | 0.101 | 0.00443 / 0.0000596 |

- **Q02.** *Symphalangus syndactylus* and *Hylobates moloch* shared more derived states under the guide with *Hoolock leuconedys* and *S. syndactylus* as sisters. The same sign persisted with *H. agilis* in place of *H. moloch* (D = 0.0634, adjusted P = 0.000033).
- **Q18.** *Nomascus siki* and *N. concolor* showed excess sharing relative to the specified *N. siki*–*N. gabriellae* guide. The signal persisted with *S. syndactylus* replacing *H. moloch* as outgroup (D = −0.1483, adjusted P = 0.000110). The guide itself is uncertain. The signal identifies a conflict without assigning a donor or a recipient.
- **Q15 and Q28.** Q15 weakened with a different outgroup and lacked gene-tree support. The southern baboon result Q28 depended on the assumed sister pair. Among 9,825 raw gene trees, the counts were **3,418** for *P. ursinus*–*P. kindae*, **3,416** for *P. ursinus*–*P. cynocephalus* and **2,991** for *P. kindae*–*P. cynocephalus*. Two alternatives differ by just two trees.

The expanded 30-test family reused a subset of the held-out regions with additional taxa. Four tests passed under the specified guide and two passed the all-guide screen, both in *Nomascus*. None passed the separate transversion screen in this expanded family.

[Site counts and sensitivity](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/tables/sharing.tsv) · [Matched gene and site tests](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/tables/concordant_tests.tsv) · [All alternative guides](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/flow/replication/alternatives.tsv) · [Expanded tests](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/flow/expanded/primary.tsv) · [SVG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/figures/sharing.svg)

<details>
<summary>Expected discordance under the multispecies coalescent and conditional pulse models</summary>

Under a fixed three-species MSC without gene flow the total probability of either discordant genealogy is **(2/3) exp(−t)**, where t is the internal branch length in coalescent units. We evaluated this expression for each BPP A00 draw on the 660- or 480-window panels. The values below are chain means under a model. They are not measured genomic fractions attributable to incomplete lineage sorting.

| Sister pair | Third taxon | Expected discordance |
| --- | --- | ---: |
| Hoolock + Symphalangus | *Hylobates moloch* | 54.6–54.7% |
| *N. leucogenys* + *N. siki* | *N. gabriellae* | 32.8% |
| *P. kindae* + *P. ursinus* | *P. cynocephalus* | 61.0–61.1% |
| *P. cynocephalus* + *P. ursinus* | *P. kindae* | 64.0–64.1% |
| *N. siki* + *N. gabriellae* | *N. concolor* | 65.2–65.3% |
| *N. siki* + *N. concolor* | *N. gabriellae* | 55.2–55.5% |

**Conditional introgression models.** We fitted a pulse in each direction and changed the forward inheritance prior from Beta(1,1) to Beta(1,4). No initial pulse fit passed every scalar diagnostic. With four chains and 80,000 retained draws per chain, **8 of 12** passed. Four new 200,000-draw chains for each of the four failures brought the total to **11/12**. The *S. syndactylus* to *H. moloch* model remained below the ESS threshold and above the R-hat threshold. In a separate post hoc analysis of Q18, both MSC and four of six pulse fits passed. For a proposed *N. concolor* to *N. siki* pulse, changing the inheritance prior shifted the chain means of φ from 0.63–0.66 to 0.37–0.39. These fits condition on the proposed history. They do not compare its evidence with a no-flow model. A nonzero posterior mean under a continuous prior cannot establish introgression. We do not report a preferred direction or a genome-wide admixture fraction.

[Initial histories](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/models/initial/report/network.tsv) · [Four-chain fits](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/models/long/report/network.tsv) · [Longer retries](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/models/extra/report/network.tsv) · [Post hoc Q18 models](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/models/followup/report/network.tsv)

</details>

#### BPP convergence and replication

[![BPP chain gaps and half-chain shifts under matched parameter treatments and longer focal runs.](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/figures/diagnostics.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/figures/diagnostics.pdf)

**Figure 3. BPP topology diagnostics across chains and locus sets.** A01 estimated the species topology with assignments fixed. We evaluated each combination of loci and taxa separately. A pass requires the same rooted mode, between-chain frequency range and within-chain half shift ≤0.05, split R-hat <1.01, bulk ESS ≥400 and at least one transition in every chain for each monitored variable clade. A constant chain cannot establish mixing. These diagnostics address topology sampling.

We kept the earlier 216-locus alignment fixed. Each treatment crossed two starting trees with two SNL proposal probabilities (0.4 and 0.1). The two treatments used identical seeds, starts and inverse-gamma priors. Each chain discarded 5,000 iterations and retained 15,000 consecutive trees.

**Neither full-panel treatment passed.** Integrating θ reduced the gap for *P. kindae*–*P. ursinus* from 0.627 to 0.191. The largest discrepancy moved to the three southern baboons (0.703). The gibbon genera had the largest half shift and lowest ESS. Here, effective sample size (ESS) refers to a clade indicator.

<details>
<summary>Full-panel diagnostics by treatment and proposal probability</summary>

| Treatment | SNL | Chains | Switches per chain | Largest gap | Largest half shift | Max. split R-hat | Min. bulk ESS |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Sample θ | Both | 4 | 29–49 | 0.627 | 0.724 | 1.625 | 6.9 |
| Sample θ | 0.4 | 2 | 29–48 | 0.620 | 0.724 | 2.165 | 2.6 |
| Sample θ | 0.1 | 2 | 37–49 | 0.433 | 0.585 | 1.406 | 4.4 |
| Integrate θ | Both | 4 | 23–60 | 0.703 | 0.715 | 1.872 | 5.7 |
| Integrate θ | 0.4 | 2 | 23–60 | 0.300 | 0.654 | 1.528 | 3.7 |
| Integrate θ | 0.1 | 2 | 45–55 | 0.673 | 0.715 | 1.872 | 2.8 |

With explicit population sizes the *P. kindae*–*P. ursinus* clade appeared in 13.9% to 76.6% of draws across four chains. The two runs at SNL = 0.4 shared a modal tree but differed by 0.620 for the southern baboon clade. Changing the proposal mixture alone did not resolve the disagreement. We report chains separately.

</details>

**A conservative tree.** After reducing the expanded trees to 55 tips, **49 of 52** possible unrooted splits occurred in all nine estimates (three panels, each analyzed by ML and by ASTRAL before and after contraction). We retained **45/52** that also appeared in at least 95% of draws in **each** of eight BPP chains. The [multifurcating Newick](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/tables/scaffold55.nwk) is an intersection of observed splits. It carries no posterior support labels. A clade can persist in a chain that has mixed poorly.

The placement of *Aotus nancymaae* illustrates the filter. All eight full BPP chains placed it with *Cebus* and *Saimiri* in every retained draw. Eight of nine alternative estimates placed it with the sampled callitrichids. The scaffold leaves this relationship unresolved.

[Full diagnostic table](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/global/comparison.tsv) · [Per-clade frequencies, sampled θ](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/global/estimate/report/clades.tsv) · [Integrated θ](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/global/integrated/report/clades.tsv) · [Scaffold audit](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/tables/shared_splits.tsv)

#### Replication in smaller clades

For each of nine taxon sets we selected two non-overlapping panels of 88 complete loci across the autosomes. On the same data and starts, the median maximum clade-frequency gap across 18 panels fell from **0.124** with sampled θ to **0.090** with integrated θ at 40,000 draws, and to **0.058** after 200,000 integrated draws. At 200,000 draws, two panels passed, one was concentrated, two were invariant and 13 failed. With four new seeds and 800,000 draws per chain on the four focal taxon sets, **5 of 8** panels passed, up from **2 of the same 8** at 200,000. Every panel had four matching modal trees and a maximum clade gap ≤0.037. The largest half shifts for *Nomascus* (5) B, *Papio* (6) A and gibbon genera B were 0.082, 0.054 and 0.069. All exceeded the 0.05 limit. In **each of the four groups**, changing the 88 loci changed the modal tree. Even the two *Hylobates* panels that both passed differed by one unrooted split.

The three-taxon tests started from every possible rooted tree. Of 14 panels, nine passed, one was concentrated, two remained invariant and two failed the screen. Percentages below give the range of modal frequencies over four chains within each panel. The mode can have less than 50% support.

| Group | Panel A | Panel B | Interpretation |
| --- | --- | --- | --- |
| Northern *Papio* | Panu–Ppap, 73.9–76.4% | Panu–Ppap, 99.2–99.4% | Same pair. Set B was concentrated. |
| Southern *Papio* | Pcyn–Purs, 46.9–48.8% | Pkin–Purs, 56.2–58.3% | Both pass. The preferred pair changes. |
| Gibbon genera | Hleu–Nleu, 46.0–47.0% | Hleu–Nleu, 46.4–49.5% | Both pass. Neither has a majority. |
| *Hylobates* | Hklo–Hmol, 89.1–89.9% | Hklo–Hmol, 60.3–66.8% | Same pair. Set B fails the gap criterion. |
| *Nomascus* | Ncon–Ngab, 55.6–59.9% | Ngab–Nsik, 83.3–85.0% | Different pairs. Set A narrowly fails the half-shift criterion. |
| *Macaca* | Mmul–Mnem, 72.9–74.1% | Mmul–Mthi, 67.5–68.1% | Both pass. The preferred pair changes. |
| *Aotus* placement | Anan–Cimi, 100% | Anan–Cimi, 100% | Invariant. The four-taxon chains disagree over the root. |

**What the larger panels add.** In the held-out gibbon data, ASTRAL and ML support *Hoolock* + *Symphalangus* (LPP 0.9996, UFBoot 100, gCF 23.07%, sCF 36.77%). This pair agrees with [Wang et al. (2026)](https://doi.org/10.1016/j.cell.2025.10.016). The next divergence differs between estimators. In the papionin test, ASTRAL favors *P. cynocephalus* + *P. ursinus* (LPP 0.563, gCF 18.25%, sCF 35.14%), whereas ML favors *P. kindae* + *P. ursinus* (UFBoot 91, gCF 17.49%, sCF 36.47%). The histories reported by [Rogers et al. (2019)](https://doi.org/10.1126/sciadv.aau6947) motivate explicit tests of gene exchange. Our three-taxon fits cannot reconstruct that history.

[Local diagnostics](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/local/comparison.tsv) · [800k confirmation](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/local/extended/report/summary.tsv) · [Triplet chains](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/local/triplets/report/chains.tsv) · [Triplet clades](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/local/triplets/report/clades.tsv) · [SVG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/figures/diagnostics.svg)

### Genome synteny

[![One chromosome track per genome. Each colored ribbon follows a shared block across all twelve primates.](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/figures/multi.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1dd311813a42a293fa16937633b42f7e101d6d89/examples/primates/multispecies/atlas/figures/multi.pdf)

**Figure 4. Shared chromosome blocks across 12 primates.** Each of the **937 ribbons** traces one block across all 12 genomes. The left tree orders the tracks by the earlier 55-species, 384-window ML estimate. Branch lengths are omitted. All tracks use the same physical scale. A prime (′) marks a chromosome reversed for display. Colors identify human chromosomes. The numbers at left give the union of block spans and its fraction of the named nuclear chromosomes in that assembly. Spans include gaps between anchors.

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

### Interpretation and limitations

The agreement between estimators depends on the treatment of weak gene-tree branches. On short internodes, strong support for a species-tree split can coexist with disagreement among individual genes. A change in the preferred tree across well-mixed analyses is a separate issue from poor chain mixing.

The loci represent conserved, mappable sequence, with one sequence per assembly. Inference remains sensitive to gene-tree error, linkage, choice of reference and incomplete sampling within species. **[Case 3 · Reticulate evolution in baboons and crested gibbons](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Reticulate-primate-evolution)** follows Q28 and Q18 with 12,159 new windows, matched assembly substitutions and chromosome-level tests of SNaQ networks.

### Data and reproducibility

#### Verify the archived results

Run the following from a new working directory to check the archived data, trees and diagnostics. The checks use the published results and require no genome downloads.

```bash
git clone --single-branch --branch examples/primate-55 https://github.com/Wzhennan-icmm/GenoAstra.git
cd GenoAstra
git checkout 6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018
(cd examples/primates/conflict/results && sha256sum --quiet -c SHA256SUMS)
```

#### Reproduce the analyses

IQ-TREE 2.0.7 estimated HKY gene trees and GTR+G4 concatenations. [ASTRAL-III 5.7.8](https://github.com/smirarab/ASTRAL) used the gene trees. [Concordance factors](https://doi.org/10.1093/molbev/msaa106) use the raw gene trees and up to 200 sampled quartets per branch. [BPP 4.8.7](https://bpp.github.io/bpp-manual/bpp-4-manual/) used JC69, a strict clock and variable locus rates. Controls and diagnostics are provided for every fit, including failed screens. The permanent archive preserves every topology draw and every 50th scalar draw. The [full A00 draws](https://github.com/Wzhennan-icmm/GenoAstra/actions/runs/51108864195) have time-limited retention. The run guide includes a replay script.

[Run guide and archive manifest](https://github.com/Wzhennan-icmm/GenoAstra/tree/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict) · [Core data and controls · ZIP](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/PrimateConflict.zip) · [Holdout alignments and trees · ZIP](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/HoldoutTrees.zip) · [55-species runs · ZIP](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/FullPanel.zip) · [Trace manifest](https://github.com/Wzhennan-icmm/GenoAstra/blob/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/tables/traces.tsv) · [All files](https://github.com/Wzhennan-icmm/GenoAstra/tree/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results) · [SHA-256](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6b0d967eee0cd9d9d4ad8c1ba9ced58e8ed2b018/examples/primates/conflict/results/SHA256SUMS) · [Earlier 72–216 locus series and validation](https://github.com/Wzhennan-icmm/GenoAstra/blob/dd9d14fcdc4661c21364ec3370f2c88e0a302295/examples/primates/Primate-phylogenomics.md) · [Writing guide](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Writing-a-case-study)

### 中文摘要

在 60 个灵长类基因组中，ASTRAL 与串联最大似然树共有 55 个内部分支，另有 2 个分支存在分歧。针对原来 55 个物种和 216 个位点的 BPP 全树分析，两种 θ 处理均未通过收敛诊断。保守树保留了 52 个内部分支中的 45 个。南部狒狒两组局部分析均通过诊断，但支持的姐妹种不同。共线性图展示了 12 个代表物种共同支持的 937 个区块。

---

[All applications](https://github.com/Wzhennan-icmm/GenoAstra/wiki) · [Case 1 · Rice](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Rice-phylogenomics) · [Case 2 · Primates](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Primate-phylogenomics) · [Case 3 · Reticulate evolution](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Reticulate-primate-evolution)
