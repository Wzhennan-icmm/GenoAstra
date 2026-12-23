## Case 1 · Rice phylogenomics

**Summary.** A single borderline window changed the inferred position of *Oryza glumipatula* in a small panel of 10 rice species and one outgroup. In a separate pool of 650 windows, the 180-locus synteny-screened tree recovered the split seen after including the borderline window. The split persisted in all 12 leave-one-chromosome-out analyses. Removing two loci during the final orthology audit preserved all eight internal splits. Some BPP chains showed limited mixing.

[Study design](#study-design) · [Phylogenetic results](#phylogenetic-results) · [Genome synteny](#genome-synteny) · [Interpretation](#interpretation-and-limitations) · [Reproducibility](#data-and-reproducibility) · [中文摘要](#中文摘要)

[Synteny PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-estuary.pdf) · [Tree PNG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/9635dc3825ca147abc974b34f86dbd875c16bb38/docs/wiki/rice/Rice-171.png) · [Data and trees](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/9635dc3825ca147abc974b34f86dbd875c16bb38/docs/wiki/rice/Rice-data.zip) · [Orthology guide](https://github.com/Wzhennan-icmm/GenoAstra/blob/main/ORTHOLOGY.md)

### Study design

We tested how the choice of candidate orthologs affects a species tree. GenoAstra projected windows from *Oryza sativa* Nipponbare, screened their flanking alignments and searched for competing copies. IQ-TREE estimated concatenated maximum-likelihood (ML) trees. BPP estimated species trees under the multispecies coalescent. We used *Leersia perrieri* as the outgroup.

We sampled 1,000 bp windows on *O. sativa* using seed 37 for the first 100 and 42037 for a second pool of 650. For the second sample, we excluded all original intervals, maintained at least 10 kb between sampled intervals in each genome and allowed no ambiguous bases. Window numbering restarts in each panel. The two windows numbered 57 have different coordinates.

Ten assemblies came from Ensembl Plants release 62. We obtained *O. longistaminata* W11 from NCBI. The baseline analysis used one assembly per species.

<details>
<summary>Assembly accessions and species codes</summary>

| ID | Species | Genome | Assembly accession |
|---|---|---|---|
| Osat | *Oryza sativa* Nipponbare | AA | GCA_001433935.1 |
| Oruf | *O. rufipogon* W1943 | AA | GCA_000817225.1 |
| Oniv | *O. nivara* IRGC100897 | AA | GCA_000576065.1 |
| Obar | *O. barthii* | AA | GCA_000182155.2 |
| Ogla | *O. glaberrima* CG14 | AA | GCA_000147395.1 |
| Oglu | *O. glumipatula* | AA | GCA_000576495.1 |
| Olon | *O. longistaminata* W11 | AA | GCA_009805545.1 |
| Omer | *O. meridionalis* | AA | GCA_000338895.2 |
| Opun | *O. punctata* | BB | GCA_000573905.1 |
| Obra | *O. brachyantha* | FF | GCA_000231095.2 |
| Lper | *Leersia perrieri* | Outgroup | GCA_000325765.3 |

</details>

### Phylogenetic results

#### Placement of *Oryza glumipatula*

The focal comparison involves six of the eleven taxa. **X** comprises *O. sativa* and *O. rufipogon* together with *O. nivara*. **Y** pairs *O. barthii* with *O. glaberrima*. **Z** is *O. glumipatula*.

| Topology | Relationship | Sister groups |
|---|---|---|
| A | `(X,(Y,Z))` | Y and Z |
| **B** | `((X,Y),Z)` | **X and Y** |
| C | `((X,Z),Y)` | X and Z |

The larger, synteny-screened sample favors **B**. The 171-locus maximum-likelihood tree places *O. glumipatula* sister to the combined X + Y clade. We used *Leersia perrieri* to root the display.

![Maximum-likelihood tree of ten Oryza species and Leersia perrieri inferred from 171 loci](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/9635dc3825ca147abc974b34f86dbd875c16bb38/docs/wiki/rice/Rice-171.png)

**Figure 1. Maximum-likelihood tree from 171 loci.** The highlighted branch unites X and Y. IQ-TREE recovered all eight internal splits of the 173-locus tree after removal of two loci. Labels give ultrafast bootstrap support (%). Branch lengths are schematic.

<details>
<summary>Rooted Newick tree without branch lengths or support values</summary>

```text
(((((((((Osat,Oruf),Oniv),(Obar,Ogla)),Oglu),Olon),Omer),Opun),Obra),Lper);
```

</details>

#### Sensitivity to a single window

In the original 100-window panel, `locus_0057` spans **chromosome 7, positions 6,950,949–6,951,948** in Nipponbare (1-based, inclusive). It passed the sequence and block checks. In *O. brachyantha*, GenoAstra counted **999 paired bases on the left and 2,545 on the right** within 50 kb. The rule required at least 1,000 on each side. Only the left side failed.

| Original panel | Loci | IQ-TREE focal split | BPP draws in class B |
|---|---:|---|---:|
| Two-sided flank requirement | 31 | A · 85% | 96.78% |
| Same loci plus window 57 | 32 | B · 88% | 99.22% |
| Synteny requirement without the flank cutoff | 34 | B · 92% | 99.63% |

IQ-TREE percentages are ultrafast bootstrap support for the inferred split. The BPP column gives the frequency of **class B** across four chains under a constrained outgroup, irrespective of the rest of the tree. A class frequency summarizes this local relationship across sampled trees. It can be higher than the frequency of any single complete tree.

Removing window 15 or 26 individually from the 31-locus panel also produced B in IQ-TREE. Several loci could therefore change this short internal branch. The one-base shortfall concerns **flanking evidence**. The extracted reference window still contains 1,000 bases. We excluded window 57 under the prespecified rule and report its addition only as a sensitivity test.

#### Replication across chromosomes

| Independent selection | Loci | IQ-TREE | Leave-one-chromosome-out trees with B |
|---|---:|---|---:|
| First 180 with unique interval projections | 180 | B · 53% | 7/12 |
| First 180 passing synteny screening across the pool | 180 | B · 99% | 12/12 |
| Subset also passing both flank checks | 173 | B · 99% | 12/12 |

Each refit omitted one reference chromosome. The refits share loci and measure sensitivity to chromosome choice. The two sets of 180 differ in composition. Within the first 180 projections alone, 51 passed synteny screening (B, 85%) and 47 also passed the flank check (B, 97%).

**BPP 4.8.8** used the multispecies coalescent (A01, JC69) with *L. perrieri* constrained as the outgroup for these comparisons. All sampled trees for the 180 synteny and 173 flanked panels fell in class B under the initial population-size prior. Without transitions among focal topologies, mixing could not be verified. Changing the θ prior from `IG(3, 0.002)` to `IG(3, 0.02)` yielded B frequencies of 97.10% and 95.10%, respectively. For the 31-locus panel, the frequency of B fell from 96.78% to 62.04% under the same prior change. Some chain diagnostics remained outside target ranges, so the frequencies warrant caution.

#### Whole-genome orthology audit

Filtering an alignment to one-to-one matches can hide competing copies. We replayed **all 750 candidates** with GenoAstra `--orthology auto` to test the screen used before multiple alignment. For every window, the software checked 11 self matches, 10 reference-to-query matches and 10 return matches, giving 23,250 query–genome comparisons. Four assemblies (Osat, Ogla, Olon and Obra) supplied extra records beyond their 12 chromosomes.

Across the full pool, the earlier `flanked` screen retained 178 windows and `auto` retained 176. For a controlled comparison, we started with the **173 loci already aligned** from the first 180 synteny-positive windows. The projecting alignments at window **292** in *O. longistaminata* and **320** in *O. rufipogon* lay inside block boundaries but did not belong to the accepted chains. Both had ample support on each flank.

We removed only those two partitions, preserving every other alignment column and adding no replacements. These exclusions reflect uncertain chain membership. They do not establish paralogy.

| Matched IQ-TREE analysis | Loci | Columns | Variable | Parsimony-informative | Focal split |
|---|---:|---:|---:|---:|---|
| Earlier flank screen | 173 | 183,715 | 38,350 | 9,763 | B · 99% |
| After automatic review | 171 | 181,453 | 37,781 | 9,630 | B · 100% |

IQ-TREE 2.0.7 used GTR+G, seed 37 and 1,000 ultrafast bootstrap replicates. All eight internal splits agreed (unrooted Robinson–Foulds distance 0). **BPP was not rerun on the 171 loci.**

<details>
<summary>Screening criteria, exclusions and competing placements in all 750 windows</summary>

1. Recover the expected placement on the correct strand, covering at least 80% of both the query and predicted interval.
2. Check for other placements covering at least 80% of the query. For divergent matches, lower the 80% identity cutoff to the weakest segment in the expected chain, down to a floor of 70%.
3. Require the projecting alignment itself to belong to a retained collinear chain. Check for at least 1,000 ordered paired bases on each side within 50 kb.
4. Exclude the whole window if any taxon fails. Preserve the original IDs so every exclusion can be traced.

| Primary decision in `auto` | Original 100 | Independent 650 |
|---|---:|---:|
| Competing placement | 30 | 179 |
| Expected match unsupported | 27 | 209 |
| No qualifying block | 9 | 77 |
| Projecting alignment outside the chain | 1 | 2 |
| Insufficient flanking support | 2 | 7 |
| **Retained** | **31** | **176** |

Of the 179 independent windows with competing hits, **32** had competitors only on extra records and **9** would have escaped a forward-only search. These groups can overlap. At window 259, a return search from *L. perrieri* found a competing placement on *O. sativa* chromosome 11 below 80% identity. Another taxon had already failed the expected-match check, so the reason changed while the window remained excluded.

</details>

### Genome synteny

The 11 assemblies contributed 132 nuclear chromosomes totaling 3,627,335,998 bp. Ten comparisons against Nipponbare and ten between adjacent rows shared one pair, giving 19 distinct comparisons. The one-to-one filtered alignments yielded **4,971 blocks** with a minimum span of 100 kb on both genomes and a maximum chaining gap of 250 kb.

[![Chromosome synteny across 11 assemblies, showing 882 ribbons in the Estuary palette](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-estuary.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-estuary.pdf)

**Figure 2. Chromosome synteny in the Estuary palette.** Rows represent assemblies and columns represent chromosome numbers. Between adjacent rows, blue (773 forward) and amber (14 reverse) connect chromosomes with the same number. Sea green (46 forward) and burgundy (49 reverse) connect different numbers. Matching numbers describe the labels on the assemblies and do not establish orthology.

The ten adjacent comparisons yielded 2,939 blocks. The plot shows the 882 blocks with at least 250 kb of summed aligned reference sequence, including 63 in reverse orientation. A block can span unaligned gaps. Reverse orientation alone does not establish an inversion.

[Full-size PNG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-estuary.png) · [Vector PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-estuary.pdf) · [Original figure](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/9635dc3825ca147abc974b34f86dbd875c16bb38/docs/wiki/rice/Rice-synteny.png) · [All six palettes](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-palettes.zip)

<details>
<summary>Compare the six ribbon palettes and regenerate Figure 2</summary>

![The same rice chromosome intervals in Estuary, Meadow, Dusk, Clay, Blue and vermilion, and Classic](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-gallery.png)

**Supplementary Figure S1. Ribbon palettes for identical intervals.** All six panels show chromosomes 1–6 from *O. rufipogon* through *O. glaberrima*. Follow a ribbon across panels to compare contrast where the blocks cross. The downloads show all 12 chromosomes in all 11 assemblies.

| Palette | Option for `--ribbon-palette` | Full figure | Vector figure |
| --- | --- | --- | --- |
| Estuary · 雾蓝与琥珀 | `estuary` | [PNG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-estuary.png) | [PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-estuary.pdf) |
| Meadow · 松绿与杏橙 | `meadow` | [PNG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-meadow.png) | [PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-meadow.pdf) |
| Dusk · 藤紫与月金 | `dusk` | [PNG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-dusk.png) | [PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-dusk.pdf) |
| Clay · 赭红与湖蓝 | `clay` | [PNG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-clay.png) | [PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-clay.pdf) |
| Blue & vermilion · 蓝与朱红 | `accessible` | [PNG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-accessible.png) | [PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-accessible.pdf) |
| Classic · 经典蓝橙 | `classic` | [PNG](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-classic.png) | [PDF](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-classic.pdf) |

**Change only the colors.** In the [palette preview build](https://github.com/Wzhennan-icmm/GenoAstra/tree/139912ae735c3f6b691db3315183fe5f062b7417), open **共线性区域** on Linux, Windows 11 (WSL2) or macOS. Choose a palette and export the current view as SVG. This keeps the original alignment and block files intact. The interactive view colors ribbons by orientation. Classic is the software default.

**Recreate Figure 2.** Download [Rice-palettes.zip](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/palettes/Rice-palettes.zip) for all six SVGs, six vector PDFs and the [drawing script](https://github.com/Wzhennan-icmm/GenoAstra/blob/6bd06ffaf241287a1a6474cc94df020407d901a4/docs/wiki/rice/rice_ribbons.py). Extract the bundle and place the unopened [Rice-data.zip](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/9635dc3825ca147abc974b34f86dbd875c16bb38/docs/wiki/rice/Rice-data.zip) beside the script. Run `python3 rice_ribbons.py` with Python 3.9 or later to regenerate the SVGs. The script uses the archived blocks and checks all 882 ribbon paths across palettes. Add `--publish` with `rsvg-convert` installed to render PNGs and PDFs.

For other data sets, `--color-by label --ribbon-palette estuary` uses the same four color classes in the command-line plotter. Run `genoastra plot` on a copy of the results with the original filtering and ordering options. It rebuilds the block tables and summary as well as the figure.

</details>

### Interpretation and limitations

The placement of *O. glumipatula* was sensitive to the composition of the small panel. In the independent sample, the same grouping persisted after chromosome omission and a stricter check on chain membership. The leave-one-chromosome-out results measure robustness to sampling. They cannot establish the true species history.

The model assumes no recombination within loci and free recombination among loci. The 10 kb spacing rule cannot guarantee independence. BPP frequencies depend on the population-size prior, and the 171-locus result rests on ML alone.

### Data and reproducibility

#### Verify the archived results

[**Rice-data.zip**](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/9635dc3825ca147abc974b34f86dbd875c16bb38/docs/wiki/rice/Rice-data.zip) contains 44 files (858,905 bytes compressed). The archive includes assembly accessions and source URLs, synteny blocks, both candidate tables, per-window decisions, IQ-TREE trees, BPP summaries and chain diagnostics. Download the original assemblies separately using the links in `assemblies/baseline_11.tsv`.

**Archive SHA-256**

```text
e5fafc115cbccf57f38f011d5cb8b17d50f448e8a32f01103880b554739c6445
```

After extracting the archive, run `sha256sum -c SHA256SUMS` from its root to verify the files. To inspect window 57, find `locus_0057` and `Obra` in `original/flanks.tsv`. For windows 292 and 320, compare `independent/changes.tsv` with `iqtree/auto.txt` and `iqtree/flanked.txt`.

#### Replay the orthology screen

Use a build with the [automatic orthology module](https://github.com/Wzhennan-icmm/GenoAstra/blob/1817b8f39adc9019cf67f6fc571a41edd530de77/ORTHOLOGY.md) and install NCBI BLAST+. Use the [input preparation scripts](https://github.com/Wzhennan-icmm/GenoAstra/tree/708f97aa94803c5a5d6bc8e95df2c3c7fe7527a4/bench) and [pairwise workflow](https://github.com/Wzhennan-icmm/GenoAstra/blob/54d3285406d9e01275905b454783cb94f0651582/.github/workflows/oryzeae-pairs.yml) to prepare the alignment directory `run` and full FASTAs under `input`. Keep the assembly IDs and record names unchanged.

To draw and screen the original panel, run this command from the analysis directory.

```bash
genoastra orthology -o run --tree-ref Osat --orthology auto \
  --loci 100 --locus-len 1000 --seed 37 --locus-min-gap 10000 --max-n-frac 0 \
  --min-block 100000 --block-gap 250000 --flank-bp 1000 --flank-radius 50000 \
  --orthology-fasta Osat=input/Osat.fa --orthology-fasta Ogla=input/Ogla.fa \
  --orthology-fasta Olon=input/Olon.fa --orthology-fasta Obra=input/Obra.fa \
  --output-dir run/original-auto -t 4
```

To replay the independent panel from the extracted archive, replace `--loci 100 --locus-len 1000 --seed 37` with `--candidates independent/candidates.tsv` and select a fresh output directory. For the original panel, use `--candidates original/candidates.tsv`. Use the full candidate table to recover the exclusions. The retained-only `loci.tsv` omits them. To resample from scratch, the [independent sampling workflow](https://github.com/Wzhennan-icmm/GenoAstra/blob/14a2e1e6c4e00f508ee7e189acd79cc823e6fe2a/.github/workflows/resample.yml) excludes every original window before drawing the new pool. Changing the seed alone cannot ensure that separation.

The command above ends with locus screening. The archived [BPP workflow](https://github.com/Wzhennan-icmm/GenoAstra/blob/3ad8f6736f371326903aebb5837f4d96d5c1779f/.github/workflows/resample-bpp.yml), [automatic audit](https://github.com/Wzhennan-icmm/GenoAstra/blob/13faec783356e657a8bfd649ef91ae889be92972/.github/workflows/auto_rice.yml) and [matched IQ-TREE analysis](https://github.com/Wzhennan-icmm/GenoAstra/blob/f5662e64fdab9e3988819ed5e76b71ac067bfcc4/sensitivity.py) document the downstream comparisons.

### 中文摘要

以 10 个稻属物种和外群 *Leersia perrieri* 为例，原始面板中第 57 号窗口一侧的共线支持距阈值仅差 1 bp，纳入该窗口会改变南美野生稻的位置。另取 650 个窗口后，共线性筛选得到的拓扑 B 在 12 次逐条去除染色体的分析中均得到支持。自动复核从 173 个已比对位点中剔除 2 个，余下 171 个位点的最大似然树保留了全部 8 个内部分支。BPP 对先验敏感，部分链的混合仍不充分。

---

[All applications](https://github.com/Wzhennan-icmm/GenoAstra/wiki) · [Case 1 · Rice](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Rice-phylogenomics) · [Case 2 · Primates](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Primate-phylogenomics) · [Case 3 · Reticulate evolution](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Reticulate-primate-evolution)
