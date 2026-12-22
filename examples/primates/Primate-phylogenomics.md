## Primate phylogenomics · 55 种灵长类的系统发生与全基因组共线性

**How much of a 55-species tree survives a change of loci?** A new sample of 384 synteny-supported windows recovered **50 of 52** internal splits in our earlier 256-window tree. **47** had at least 95% ultrafast bootstrap support in both analyses. The two changes involve *Nomascus* and *Aotus*. The full 55-species BPP chains disagree, so the contracted tree below summarizes ML replication alone.

[Data and runs · ZIP](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/PrimateValidation.zip) · [Full ML tree](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/data/all/tree.nwk) · [Replicated splits only](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/replicated.nwk) · [Assembly accessions](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/inputs/assemblies.tsv) · [Code and dependencies](https://github.com/Wzhennan-icmm/GenoAstra/tree/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation)

**中文摘要**　重选 384 个与旧分析不重叠的窗口后，55 种灵长类的 52 个无根内部分支有 50 个复现，47 个在两轮最大似然分析中都达到 95% 支持率。冠长臂猿属内关系和夜猴的位置发生变化。55 种联合 BPP 的两条链未充分收敛。下方 12 物种图展示了以人类为参照的 11 组全染色体比较。

### Chromosome synteny in 12 representative genomes

[![Twelve-species phylogeny and 11 chromosomal comparisons. Each row links human chromosomes to a single primate assembly.](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/primates.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/primates.pdf)

**Figure 1.** The upper bar in each pair is GRCh38.p14. Follow a color to the chromosome it reaches in the lower bar. Each comparison uses the same physical scale. GenoAstra reordered target chromosomes and reversed some for display (′). Gray marks regions without a displayed block. The tree on the left orders the rows and omits branch lengths.

[PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/primates.pdf) · [SVG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/primates.svg) · [PNG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/primates.png) · [Displayed blocks](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/displayed_blocks.tsv.gz) · [Chromosome order](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/layout.tsv) · [Block counts](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/summary.tsv)

For example, the orange ribbons from human chromosome 2 reach chimpanzee chromosomes **12 and 13** in GCF_028858775.2. Their [block spans](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/links.tsv) cover 107.3 and 127.0 Mb of the human axis, respectively, after merging overlaps within each pair. These are assembly-specific labels. Compare the long ribbons in chimpanzee with the multiple chromosome partners in the white-cheeked gibbon. A crossing alone cannot identify a rearrangement or assign it to a lineage.

We sampled distinct branches of the tree with chromosome-scale assemblies, including great apes, a gibbon, Old World monkeys, New World monkeys and two lemur families. The tarsier and galago assemblies in this panel are scaffold-level. They remain in the tree. The 12-species subset has the same unrooted topology in both full ML trees (RF = 0).

| Lineage | Native GenoAstra karyotype plots, SVG |
| --- | --- |
| Great apes and gibbons | [Chimpanzee](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/native/Ptro.svg) · [Sumatran orangutan](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/native/Pabe.svg) · [White-cheeked gibbon](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/native/Nleu.svg) |
| Old World monkeys | [Rhesus macaque](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/native/Mmul.svg) · [Olive baboon](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/native/Panu.svg) · [Golden snub-nosed monkey](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/native/Rrox.svg) |
| New World monkeys | [Squirrel monkey](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/native/Sbol.svg) · [Common marmoset](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/native/Cjac.svg) · [Coppery titi](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/native/Pcup.svg) |
| Lemurs | [Ring-tailed lemur](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/native/Lcat.svg) · [Gray mouse lemur](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/native/Mmur.svg) |

### Which splits replicate?

[![New IQ-TREE tree, branch support, agreement with the earlier tree and taxon recovery by autosome](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/stability.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/stability.pdf)

**Figure 2.** Numbers give UFBoot percentages for the 384-window estimate. Green marks splits recovered with at least 95% support in both ML trees. Amber marks shared splits below that threshold in at least one tree. Orange marks splits absent from the earlier estimate. The heat map gives the fraction of selected loci recovered per human autosome. The rightmost columns give counts across the 384-window panel and its 72-window subset.

[PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/stability.pdf) · [SVG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/stability.svg) · [Per-species recovery](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/recovery.tsv) · [All splits](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/comparison/splits55.tsv) · [Per-locus coordinates](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/data/all/loci.tsv)

The new tree joins *N. concolor* to the *N. leucogenys*–*N. siki* pair (50%). The earlier tree joined *N. gabriellae* instead (54%). *Aotus* moved from the *Cebus*–*Saimiri* branch (71%) to the marmoset and tamarin branch (62%). The two trees have RF = 4. The [contracted tree](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/replicated.nwk) retains only those splits supported at ≥95% in both full ML panels. Its multifurcations indicate uncertainty. This filter does not use the literature tree or the BPP chains.

| 55 species | Windows | Alignment columns | Parsimony-informative sites | Minimum shared bases per species pair |
| --- | ---: | ---: | ---: | ---: |
| First sample | 256 | 229,197 | 54,562 | 56,510 |
| New sample | 384 | 343,199 | 74,624 | 136,912 |
| Subset for matched ML and BPP | 72 | 64,652 | 11,996 | 55,630 |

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

Only 42 of 55 names matched. The excluded 13 include *Aotus nancymaae*, *Hoolock leuconedys* and *Symphalangus syndactylus*. This comparison cannot resolve their placement. Eleven matching accessions belong to [PRJEB67744](https://www.ncbi.nlm.nih.gov/bioproject/1031930), an assembly project linked to that study. The 31-taxon comparison removes those accessions. Other samples and reference biases may still be shared.

The new and earlier ML analyses agree more closely with Data S4 than the historical composite does. The 384-window sample increased the minimum pairwise overlap 2.42-fold but lost one matching split within *Nomascus*. More sequence did not improve agreement at every node. These comparisons measure reproducibility and concordance. They provide no evidence for greater accuracy than the published study.

[Taxon matches and exclusions](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/comparison/taxa.tsv) · [Distances](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/comparison/topology.tsv) · [Conflicting splits](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/comparison/discordance.tsv)

### IQ-TREE and BPP on the same sequences

We checked the two alignment formats base by base. For 55 species, BPP used the nested 72-window panel with missing species allowed per locus. Five smaller panels used complete cases. Each has its own selection of loci. Each pair of BPP A01 chains started from different trees. We kept the chains separate and removed the initial pre-burn-in tree from each output.

RF values below compare the unrooted ML estimate with the most frequent tree from each BPP chain. The final column gives the largest difference between rooted clade frequencies for clades seen in at least 5% of either chain.

| Panel | Species | Loci | RF to BPP 1 | RF to BPP 2 | RF between modes | Max. frequency difference |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full taxon set | 55 | 72 | 8 | 14 | 6 | 0.526 |
| Backbone | 9 | 60 | 0 | 0 | 0 | 0.000 |
| Gibbons and human | 12 | 220 | 2 | 2 | 0 | 0.055 |
| Papionini | 11 | 160 | 2 | 2 | 0 | 0.139 |
| New World monkeys and human | 12 | 144 | 0 | 0 | 0 | 0.222 |
| Strepsirrhines | 11 | 72 | 0 | 0 | 0 | 0.012 |

**The full BPP run did not establish convergence.** Each 55-species chain retained 5,000 trees after 2,000 burn-in iterations. Its modal tree occurred in 13.08% or 25.22% of draws. The modes differed by three unrooted splits (RF = 6). The clade containing *Hylobates*, *Hoolock* and *Symphalangus* occurred in 100% and 47.42% of the two chains. The total variation distance between sampled topology distributions was 0.973. We report both chains without pooling. The 72-window ML estimate itself recovered only 46 of 52 splits from the first sample.

The nine-species backbone is more reproducible. Its six splits agree across ML, strict-clock BPP and a GTR relaxed-clock fit on the same 60 loci. Raw divergence reached 11.33% on this panel and 11.76% on the 55-species subset. The latter received only the strict-clock fit. The backbone result cannot establish convergence for the larger analysis.

For each smaller panel the initial chains retained 20,000 draws apiece. We also changed starting trees and seeds and increased sampling for gibbons and baboons (50,000 draws per chain) and New World monkeys (32,000). The [four-chain comparison](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/comparison/across_runs.tsv) reveals differences that a pair of matching modes can miss. See [pairwise divergence](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/comparison/divergence.tsv) and the [control files](https://github.com/Wzhennan-icmm/GenoAstra/tree/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/data).

[Method comparisons](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/comparison/methods.tsv) · [Unrooted split frequencies](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/comparison/support.tsv) · [55-species ML](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/data/joint/tree.nwk) · [BPP mode 1](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/data/joint/A01_1/map.nwk) · [BPP mode 2](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/data/joint/A01_2/map.nwk) · [Rooted clade diagnostics](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/data/joint/clades.tsv)

### Four difficult relationships

**Gibbons.** Both full ML trees place *Nomascus* first among the four sampled genera, as in the whole-genome analysis of [Shao et al. (2023)](https://doi.org/10.1126/science.abn6919). The 384-window UFBoot is 88%. [Wang et al. (2026)](https://doi.org/10.1016/j.cell.2025.10.016) place *Hylobates* first and pair *Hoolock* with *Symphalangus*. The two longer BPP chains on 220 gibbon loci also place *Hylobates* first but group *Symphalangus* with *Nomascus* (frequencies 0.725 and 0.672). The relationship among the four genera remains sensitive to the panel and model. Within *Nomascus*, the same chains favor the *N. concolor* placement (0.995 and 0.951), while its local window-resampling fraction is only 0.417 on the 384-window panel.

**Baboons.** *Papio anubis* and *P. hamadryas* form a pair in both full ML analyses (100% each), in 99.97% of local window resamples and after each chromosome deletion. The southern relationships are different. The 384-window tree pairs *P. kindae* with *P. ursinus* (100%). The 160-locus group analysis instead pairs *P. cynocephalus* with *P. ursinus* (ML 80%, longer BPP chains 0.831 and 0.835). Both constrained pairings remain plausible in the new AU test (p = 0.231 and 0.355). [Genome-wide evidence for reticulation in baboons](https://doi.org/10.1126/science.abn8153) cautions against a simple bifurcating interpretation.

**Night monkeys.** All three placements of *Aotus* survive the AU test on the earlier group alignment (p ≥ 0.306) and on the new one (p ≥ 0.163). On the same 144 loci both initial BPP modes join *Aotus* with *Cebus* and *Saimiri*, whereas both longer runs join it with the marmosets and tamarins. The frequency of the latter clade changed from 0.228 and 0.450 to 0.853 and 0.926. Starting trees, seeds and run lengths all changed. The best local arrangement on 384 windows wins only 48.52% of window resamples. [Earlier analyses](https://doi.org/10.1371/journal.pone.0201254) also found that the placement changed across data sets.

**Lemurs.** Indriidae and Cheirogaleidae group together in the full ML trees (98% and 100%), the 72-locus strepsirrhine ML tree (97%) and both group BPP modes. The two alternatives have AU p = 0.0279 and 0.0092 on the new panel. This result is compatible with [Everson et al. (2025)](https://doi.org/10.1038/s41467-025-62310-y) after pruning Lepilemuridae. We have no representatives of that family and cannot test its placement.

These tests answer different questions. IQ-TREE AU tests used site resampling on the group alignments, 10,000 replicates and three constrained placements. We added the unconstrained optimum when distinct. A constraint may fix several relationships at once. Values are nominal and exploratory. A large p-value leaves a candidate in contention.

Separately, we evaluated ten edges selected from the earlier tree. We fixed the rest of that tree, scored the two nearest-neighbour interchanges and the original arrangement on the 384 new windows, then resampled whole windows 10,000 times. We also dropped each of the 22 chromosomes in turn. Frequencies are conditional on these three alternatives and fixed likelihood estimates. They do not measure posterior probability.

[AU tests, earlier loci](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/AU/prior/tests.tsv) · [AU tests, new loci](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/AU/fresh/tests.tsv) · [Window resampling](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/neighbours/neighbours.tsv) · [Window log likelihoods](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/neighbours/logL.tsv)

### Reproduce the analysis

GenoAstra 4.0.1-gpu27 chains anchors, parses trees and BPP output, compares splits and draws the chromosome tracks. The case scripts use minimap2 2.26 for mapping, IQ-TREE 2.0.7 for likelihood inference and BPP 4.8.7 for the multispecies coalescent. The first commands verify the saved results and redraw Figure 1 without downloading genome assemblies.

```bash
git clone --single-branch -b examples/primate-55 https://github.com/Wzhennan-icmm/GenoAstra.git
cd GenoAstra
git checkout 1a18f52fcc0da6690039a78fb9aed8f310ddfa3b
v=examples/primates/validation
(cd "$v/results" && sha256sum -c SHA256SUMS)
python3 "$v/plot_genomes.py" --data "$v/results/wga" --out redraw
```

The [run guide](https://github.com/Wzhennan-icmm/GenoAstra/tree/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation) includes a single-panel refit. To repeat all steps on Linux with the dependencies installed, use a new working directory. This reads 77 compressed assemblies including repeated scans.

```bash
bash examples/primates/validation/run.sh ../primate-validation-work
```

**Locus selection.** We kept the 55 original taxa, one assembly per species from a 255-entry inventory, and retrieved the matching public FASTAs with MD5 verification. Of the 256 loci originally selected, the alternative assembly analysis reused 241 and the matched 96-window control reused 93. To test sensitivity to locus choice, we screened 57,143 other 3 kb windows on GRCh38 autosomes. We excluded starts within 40 kb of any of 1,541 earlier starts. A retained candidate had to occur in a human self-alignment block and in GenoAstra blocks in at least 12 of 24 other chromosome-scale assemblies. This left 42,534 candidates, of which 13,704 were callable in ≥42 species. We sampled across chromosomes with a 2.8 Mb minimum spacing, favoring coverage of poorly represented taxa. We did not rank windows by support for a topology.

**Alignment.** The central 900 bases were projected onto human coordinates. Insertions relative to human were omitted. The full panels retained columns with ≥70% occupancy. The group panels retained complete columns. A species could contribute a unique filtered mapping even if its own scaffold was too short to establish synteny. This strategy favors conserved, mappable sequence. It cannot establish single-copy orthology for every taxon.

**Inference.** We ran unconstrained GTR+G4 searches with 1,000 ultrafast bootstraps. BPP A01 used one sequence per observed species and locus, a JC69 substitution model and variable locus rates. The 55-species chains began at the historical and 256-window trees. The [BPP manual](https://bpp.github.io/bpp-manual/bpp-4-manual/) cautions against the simple clock and substitution assumptions at large divergences. We also fitted GTR with independent branch rates on the nine-species backbone. No migration model was fitted. Differences can reflect both substitution and genealogical models.

**Chromosome mapping.** This separate scan used every named nuclear chromosome or linkage group, including available sex chromosomes. We tiled GRCh38 chromosomes 1–22, X and Y at 100 kb, mapped each tile to each of the other 11 genomes, and kept at most one high-confidence primary chain per tile and genome. GenoAstra linked 292,144 of 300,118 anchors into 4,317 blocks, with a 500 kb maximum gap, at least two anchors and a minimum span of 100 kb per side. The atlas displays 2,672 blocks spanning ≥500 kb on both sides. Block spans may contain gaps. The scan uses approximate minimap2 seed chains without base-level alignment. Unplaced sequences and mitochondria are excluded.

[Checksums](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/SHA256SUMS) · [Mapping statistics](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/data/mapping.tsv) · [Genome anchors](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/wga/anchors.tsv.gz) · [All blocks](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/wga/blocks.tsv) · [Chromosome pairs](https://github.com/Wzhennan-icmm/GenoAstra/blob/1a18f52fcc0da6690039a78fb9aed8f310ddfa3b/examples/primates/validation/results/figures/links.tsv) · [Earlier case and network tests](https://github.com/Wzhennan-icmm/GenoAstra/blob/430df9b0060caafdbe331eb2fbd75cf5d9ef0fe0/examples/primates/Primate-phylogenomics.md) · [Writing guide](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Writing-a-case-study)
