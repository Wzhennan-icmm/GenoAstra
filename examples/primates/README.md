# Primate phylogenomics with GenoAstra · 灵长类系统发生与共线性

[Wiki](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Primate-phylogenomics) · [Atlas](results/current/atlas/atlas.png) · [Newick](results/current/all/tree.nwk) · [Chromosome 1](results/chr1/ribbons.png) · [Results ZIP](results/Primate55.zip) · [SHA256](results/SHA256SUMS)

The 55 species in the historical tree are the unit of replication. Each has its own nuclear assembly. The primary panel follows the 55 matching species in a 255-entry collection. The archive panel recovers all historical accessions, including 23 different accession strings. These panels share 32 accessions. The same biological specimen can have multiple accessions.

本案例按原项目的 55 个物种重建核基因组树和人类参考坐标上的共线性，两个组装面板均未使用同属替代物种。主面板取自 255 条候选记录。原版本对照恢复项目清单的 55 个登录号。原项目的逐位点比对、筛选坐标和链文件不齐全，此处报告重新取样和计算结果。具体差异与解读见 Wiki。

## Reproduction

Use the repository checkout for code. Inside the results ZIP the folders immediately below `Primate55/` correspond to `results/` in the checkout. The ZIP contains the fitted alignments and coalescent inputs. Download the larger single-anchor tables separately from this branch if needed. No genome FASTA is bundled.

```bash
git clone --branch examples/primate-55 --single-branch https://github.com/Wzhennan-icmm/GenoAstra.git
cd GenoAstra
(cd examples/primates/results && sha256sum -c SHA256SUMS)
# Set PATH so minimap2, iqtree2 or iqtree, and bpp are available.
bash examples/primates/reproduce.sh ../primate55-output
```

Use Linux, Bash, curl, Python 3.10+ with NumPy, minimap2 2.26, IQ-TREE 2.0.7 and BPP 4.8.7. The example uses the [GenoAstra 4.0.1-gpu27 source](https://github.com/Wzhennan-icmm/GenoAstra/tree/8928a561f1394b2f66756915b1d2c852d0bc9942). Run with assertions enabled. No GPU is required. The workflow ran in parallel on 4-vCPU Linux workers with 15–16 GiB available per worker. The single-machine script runs batches serially, uses a new scratch directory, and keeps its intermediate tables. Allow substantial CPU time and bandwidth. With no local cache it fetches 55 + 23 + 55 compressed genome files sequentially.

* Inputs and reconciliation are in [assemblies.tsv](assemblies.tsv), [panel.tsv](panel.tsv), [archive.tsv](archive.tsv) and [ncbi.tsv](ncbi.tsv). The chart's assembly label follows the source collection. Official NCBI assembly levels and report URLs are listed separately. Seven primary records carry a collection label of T2T. A size match alone cannot establish identity. All public FASTAs used for mapping passed NCBI MD5 checks. For Ptro, Ppan, Ggor, Pabe, Mmul and Mfas the collection's compressed byte count differed from NCBI. The reason remains unknown.
* Optional primary cache layout is `$ASSEMBLIES/<level>/<accession>/<NCBI filename>`. Checks remain active. On a mismatch, omit the cache and start in a fresh directory. Archive replacements come from public NCBI. Never run individual mapping scripts in a folder containing valuable files. All scratch names are relative to the working directory.
* [anchors.py](anchors.py) maps reference windows, projects gap-aware target bases onto the human centers and calls `mumsyn.Aln` and `mumsyn.build_blocks` from GenoAstra. [gather.py](gather.py) and [restrict.py](restrict.py) enforce each panel's Hsap self-test and rechain retained anchors. The 22 autosomes refer to GRCh38 coordinates. Search targets are the deposited whole assemblies. Chromosome names are never assumed to agree between species.
* [fit.py](fit.py) fits a concatenation tree without a topology constraint. The reference tree is read for name checks and split comparisons. GenoAstra parses trees, computes splits and renders trees. IQ-TREE supplies GTR+G4 likelihood and 1,000 ultrafast replicates. The additional JC69 neighbor-joining tree resamples loci 200 times. If the external executable fails or times out, the method column identifies the fallback. [paired.py](paired.py) controls for sampling by retaining the same 96 windows, taxa per window and base masks. [atlas.py](atlas.py) joins supports and structural counts by species.
* [coalescent.py](coalescent.py) runs BPP A01 with two starting trees and seeds per group. GenoAstra verifies the output and computes clades and diagnostics. Each verified initial record is excluded from the posterior frequency table. The gibbon A00 fit fixes the historical topology. Its parameters are conditional on that tree. Values of tau are in substitutions per site. The two chains are reported separately. [same_loci.py](same_loci.py) concatenates the exact BPP loci for a separate ML fit. [methods.tsv](results/methods.tsv) reports unrooted RF after SHA256 checks on all 10 input matrices.
* [quartets.py](quartets.py) computes all three orders for nine quartets with chromosome and locus jackknives. `reference` denotes the first tested order. [networks.py](networks.py) estimates one phi parameter per fixed network with two seeds on primary data. Neither the order label nor an empty boundary bin establishes introgression or its direction.
* [dense.py](dense.py) and [dense_report.py](dense_report.py) tile human chromosome 1 and validate block membership. [compare.py](compare.py) checks counts, taxon sets, tree splits, posterior sample counts and the paired controls. [package.py](package.py) builds the distribution from the stage directory using librsvg's rsvg-convert. It requires a checkout without an existing `results/` folder. The analysis script leaves the distribution in the checkout untouched.

## Reading the results · 结果索引

| Relative path under results | What to check |
| --- | --- |
| `RF.tsv`, `split_support.tsv` | Unrooted RF and split concordance. The historical column is binary. A dash means the split was absent. Numeric support uses the method in each summary. |
| `current/`, `archive/` | Assembly mappings, 55-tip trees, separate clade fits, alignments in ZIP, site-pattern tests and atlas. `all/tree.nwk` uses scientific names. |
| `matched/` | Refit using identical per-taxon masks. The discordance counts precede column filtering. |
| `coalescent.tsv`, `{current,archive}/msc/` | Separate chains, MAP trees with four-letter codes, posterior clade tables, control files, distribution across chromosomes, A00 summaries. Topology-only posterior traces are included in the ZIP. |
| `current/networks/` | Conditional estimates, BPP field names, HPDs, batch ESS and boundary diagnostics. The ZIP includes each phi trace. |
| `synteny.tsv`, `*/blocks.tsv.gz` | Hsap is excluded from totals. Coordinates are 1-based closed. Columns r, rs, re refer to human, q, qs, qe to the target. Strand is relative to the deposited sequence. n counts windows, aligned sums reference spans, idy is their length-weighted percent identity, keys lists member windows. |
| `chr1/` | Dense block coordinates and sequence IDs, 249 one-Mb cells per species with a shorter final cell, and selected ribbons. Tiles are assigned by window start. |

The reference anchor key is `chrN_start1`. The untrimmed 900 bp center occupies `start1+1050` through `start1+1949`. Insertions relative to human are omitted. Sparse-block recovery is sensitive to divergence, fragmentation, filtering and human ascertainment. A reverse block alone does not identify an inversion. Locus recovery does not establish neutrality, orthology or absence of recombination. The two resolutions use different filters for block span and gap. Their counts must be reported separately.

中文读图时请先区分三种分母。联合树比较的是 52 个无根内部二分支，共线性按除人外的 54 个查询汇总，BPP 后验值按每条链保留的后验记录计算，ESS 另列。负向共线性块只表示相对方向，零块也可能来自组装碎片化或参考偏倚。任何单个 D 值、φ 均值或分支支持度都不能直接证明基因交流方向。
