## Primate phylogenomics · 55 种灵长类的系统发生与共线性

[下载结果包 · ZIP](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/Primate55.zip)　[55 种核基因组树 · Newick](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/current/all/tree.nwk)　[物种与登录号](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/inputs/assemblies.tsv)　[复现脚本与说明](https://github.com/Wzhennan-icmm/GenoAstra/tree/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates)　[SHA256](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/SHA256SUMS)

**55 个物种全部进入联合树。** 以 GRCh38 的 22 条常染色体为参考，从每个物种自己的核基因组中恢复可比较区域。主分析使用 256 个窗口、229,197 个比对列（54,562 个简约信息位点，任意两种至少有 56,510 个共同有效碱基），得到 52 个无根内部分支。其中 47 个和原项目汇总树相同，5 个不同。48 个分支的超快速自举支持率至少为 95%。原树只用于核对物种名和比较拓扑。图中的根仅用于展示。

**English summary.** We inferred a 55-tip nuclear tree without a topological constraint. GenoAstra chained the mapped windows, processed the BPP output, compared splits and rendered trees. Minimap2 supplied alignments, IQ-TREE supplied concatenation likelihoods and BPP fitted group-specific multispecies coalescent models. The primary tree shares 47 of 52 internal splits with the previous composite tree. Sampling and method sensitivity are reported separately. Collinearity is human-referenced and window based. Missing blocks and reversed scaffolds require further investigation.

[![55-tip tree and recoveries for human autosomes 1–22](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/current/atlas/atlas.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/current/atlas/atlas.svg)

*图 1　左侧为联合树，枝长未按进化距离绘制。数字为 1,000 次超快速自举支持率，低于 95% 的分支用橙色标出。右侧按人类染色体统计进入共线性块的锚点数除以通过人类自比对的窗口数。Hsap 是阳性对照。* [每条染色体的统计](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/current/atlas/autosomes.tsv) · [物种汇总](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/current/atlas/summary.tsv)

### 和原树不同的五个分支

下表概括冲突区域。每行对应一个新出现的无根二分支，代码与[物种表](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/inputs/assemblies.tsv)一致。百分数来自各自 256 个窗口的联合树。

| 区域 | 原树中的组合 | 主树中的组合 | 主面板 | 原登录号重算 |
| --- | --- | --- | ---: | ---: |
| 冠长臂猿属 | Nleu、Nsik 与 Ncon | Nleu、Nsik 与 Ngab | 54% | 68% |
| 狒狒属第一处分歧 | Panu 最先分出 | Panu 与 Pham 成对 | 100% | 100% |
| 狒狒属第二处分歧 | Pcyn 与 Purs | Pkin 与 Purs | 62% | 91% |
| 阔鼻类 | 蜘蛛猴科与僧面猴科成群 | 僧面猴科在其余取样阔鼻类之外 | 100% | 100% |
| 马达加斯加狐猴 | 鼠狐猴科与狐猴科 | 鼠狐猴科与大狐猴科 | 98% | 100% |

### 哪些关系经得起复核

- **深层骨架**　以湿鼻类与简鼻类之间的分支作展示根，眼镜猴与猴形类互为姐妹群。阔鼻类与狭鼻类分别成群，狭鼻类内部再分为旧世界猴与人猿总科。人属与黑猩猩属互为姐妹群，随后依次接入大猩猩属、猩猩属。9 种骨架的两条 BPP 链在两个面板上都得到相同的最高后验拓扑。
- **狒狒**　主树支持 *Papio anubis* 与 *P. hamadryas* 为姐妹群（UFBoot 100%）。在相同的 100 个 BPP 位点上，最大似然也支持这一对。南部支系中，最大似然支持 *P. kindae* 与 *P. ursinus*（91%），BPP 的两条主面板链则支持 *P. cynocephalus* 与 *P. ursinus*（PP 0.990、0.967）。这个节点保留分歧。
- **阔鼻类**　主树和分组 BPP 均将僧面猴科放在其余取样阔鼻类之外，改变了旧树中僧面猴科与蜘蛛猴科成对的位置。普通狨 *Callithrix jacchus* 与金狮狨 *Leontopithecus rosalia* 在主树上成对（100%）。旧树为这一节点标注的 0.76 属于另一种支持度。
- **湿鼻类**　主树中，大狐猴科（Indriidae）与鼠狐猴科（Cheirogaleidae）成群（98%），原树将鼠狐猴科与狐猴科（Lemuridae）放在一起。两个面板的 BPP 最高后验树都支持前一种关系。每组仅 42 个共同位点，远缘类群的可比区域偏向保守序列。
- **长臂猿**　联合树中 *Nomascus leucogenys* 与 *N. siki* 的姐妹关系稳定，下一分支仅有 54% 支持。属间关系也随位点与模型变化。主面板 500 个共同窗口的两条 3,500 次试算链得到不同的最高后验树。增加至每条 20,000 次后，两条链均支持 *Nomascus* 在四属中先分出，与原树一致，但 *N. concolor* 加入 *N. leucogenys* 和 *N. siki* 这一分支的 PP 分别为 1.000 与 0.872，第二条链前后半段约为 0.744 与 0.999。相同 500 个窗口的最大似然树却支持 *Hylobates* 与 *Nomascus* 成群（93%）。原登录号面板两条 BPP 链的最高后验树频率分别为 0.972、0.667。属间关系仍需复核。近期的大规模研究得到 *Hylobates* 先分出、*Nomascus* 次之、*Hoolock* 与 *Symphalangus* 成对的结果，可作为[独立对照](https://doi.org/10.1016/j.cell.2025.10.016)。

[查看全部分支](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/split_support.tsv) · [主面板分组树](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/current/summary.tsv) · [原登录号分组树](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/archive/summary.tsv) · [相同位点的方法对照](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/methods.tsv)

### 同一批物种，换组装或换方法会怎样

物种取自原项目的 55 个末端。在 255 条候选清单中按种匹配，每种选择一份组装。未用同属物种补缺。原版本对照恢复了历史清单全部 55 个登录号，其中 32 个与主面板相同，23 个不同，两个面板共 78 个唯一登录号。GCA 和 GCF 的变化可能仍对应同一个体。

| 比较 | 共同无根二分支 | RF 距离 | 说明 |
| --- | ---: | ---: | --- |
| 主面板与原项目汇总树 | 47 / 52 | 10 | 22 条常染色体，256 个窗口 |
| 原版本重算与原项目汇总树 | 46 / 52 | 12 | 使用原项目登录号，重新筛选窗口 |
| 两次 256 窗口重算 | 51 / 52 | 2 | 各面板单独选取窗口 |
| 两次 96 窗口配对重算 | 51 / 52 | 2 | 同坐标、同物种缺失与同碱基掩码 |

两次独立选窗的树只在夜猴属 *Aotus* 的位置上发生变化，主面板将其与 *Cebus* 和 *Saimiri* 归在一起（71%），原版本对照则将其与狨科归在一起（91%）。配对重算中，唯一变化的仍是夜猴属，两个组合分别获得 51% 和 92% 支持。在每个面板内比较 256 窗口树和 96 窗口树，RF 均为 8。取样带来的拓扑差异同样值得关注。

RF 统计两棵树中只出现一次的二分支总数。两棵完全二叉的 55 端无根树最大 RF 为 104。配对测试只控制其 96 个窗口内的取样和缺失，不能将两行 RF 之差直接归因于某一因素。[RF 明细](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/RF.tsv) · [配对位点](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/matched/current/all/loci.tsv) · [逐种差异](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/matched/differences.tsv)

BPP 4.8.7 分别运行 9 种骨架、长臂猿、狒狒族、阔鼻类和湿鼻类，依次取 31、500、100、78 和 42 个全组可比窗口。每组用两个起始树和种子，各保留 20,000 棵后验树。按[程序源码](https://github.com/bpp/bpp/blob/v4.8.7/src/method.c#L4454-L4455)逐条核对并移除采样前写入的初始树。BPP 组内分析使用无缺失列，等长窗口按键排序，染色体分布可能不均。另将每组相同序列拼接后拟合最大似然树，逐个核对输入 SHA256。PP 与 UFBoot 的定义不同。分支在整条链恒定出现或始终缺失时，指示量没有可估方差，表中的 ESS = 0 表示该诊断不可用。长臂猿 A00 在历史拓扑上估计参数，未做年代校准。

[两条链的拓扑与差异](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/coalescent.tsv) · [长臂猿后验分支](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/current/msc/gibbon/clades.tsv) · [狒狒族后验分支](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/current/msc/papionini/clades.tsv)

### 从全常染色体扫描到 1 号染色体局部共线性

| 扫描 | 自比对通过的人类窗口 | 54 个查询中有块的数量 | 合格锚点 | 成链锚点 | 共线性块 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 主面板，22 条常染色体 | 17,689 | 44 | 592,846 | 404,632 | 17,176 |
| 原版本，22 条常染色体 | 17,688 | 44 | 587,880 | 395,684 | 18,664 |
| 主面板，人类 chr1 连续铺窗 | 69,506 | 54 | 1,864,720 | 1,789,143 | 72,559 |

所有合计排除人类自比对。每个锚点按一个人类窗口与一个查询物种的配对计数。常染色体稀疏扫描每隔 140 kb，在 36 kb 内从 12 个不重叠 3 kb 窗口中优先选择未被软屏蔽的序列，中心 900 bp 加权。19,149 个候选窗口在 GRCh38 上做自比对。原版本的人类组装在同一组主面板合格坐标上复核后少一个窗口，对照面板随之重新筛选、成链。

**例一 · 黑猩猩。** 在全常染色体稀疏扫描中，17,120 个合格锚点中有 16,991 个进入 171 个共线性块。相对于 17,689 个人类候选窗口，成链回收率约 96.1%。这个比例不能换算为全基因组碱基覆盖率。

**例二 · 敏捷长臂猿。** *Hylobates agilis* 在稀疏扫描中有 14,839 个合格锚点，但没有达到长块阈值的链。在 chr1 加密扫描中，42,475 个锚点组成 5,919 个局部块，分布于 5,875 条目标序列。*Otolemur garnettii* 则只有 10 个窗口成链，仅能支持少量局部对应。两次扫描同时改变范围、密度和成链参数。小片段组装、远缘分化和人类参考偏倚都可能降低回收率。

[![Six human chromosome 1 comparisons](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/chr1/ribbons.png)](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/chr1/ribbons.svg)

*图 2　人类 1 号染色体与六个代表物种。每幅上方为人类，下方为查询组装中的目标序列，两侧分别按自身长度缩放。绿色和橙色表示相对方向。每个物种最多显示四条各自承载至少 2% 成链锚点的序列，只显示含至少 4 个窗口的块。表格保留所有含至少 3 个窗口且达到跨度阈值的块。*

黑猩猩的 65,721 个成链窗口中有 65,701 个落在 NC_072398.2 上。白颊长臂猿 *Nomascus leucogenys* 的 55,228 个成链窗口分布于 5 条目标序列，最多的两条为 NC_143691.1（27,641 个）和 NC_143684.1（14,880 个）。比对搜索覆盖整个查询组装，不依赖染色体编号相同的假设。反向块可能来自组装序列方向。判断倒位、融合或易位还需要断点比对和独立证据。

[55 种 chr1 概览](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/current/atlas/chr1.png) · [密集扫描汇总](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/chr1/summary.tsv) · [目标序列](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/chr1/targets.tsv) · [每 Mb 统计](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/chr1/tiles_1Mb.tsv) · [chr1 块坐标](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/chr1/blocks.tsv.gz) · [常染色体块坐标](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/current/blocks.tsv.gz) · [全部稀疏锚点](https://raw.githubusercontent.com/Wzhennan-icmm/GenoAstra/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/current/anchors.tsv.gz)

### 复现关键步骤

从 [GenoAstra 4.0.1-gpu27](https://github.com/Wzhennan-icmm/GenoAstra/tree/8928a561f1394b2f66756915b1d2c852d0bc9942) 派生的案例分支运行。需要 Linux、Bash、Python 3.10 以上版本、NumPy、curl、minimap2 2.26、IQ-TREE 2.0.7 与 BPP 4.8.7。完整复算会顺序获取 133 份约 GB 级的压缩 FASTA，包含重复扫描。只需核查结果时可直接下载 ZIP。

```bash
git clone --branch examples/primate-55 --single-branch https://github.com/Wzhennan-icmm/GenoAstra.git
cd GenoAstra
git checkout 7f86815b8a8fd2f926c6d3dfc013c2367a8835d9
(cd examples/primates/results && sha256sum -c SHA256SUMS)
bash examples/primates/reproduce.sh ../primate55-output
```

1. 对照 [NCBI 组装报告](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/inputs/ncbi.tsv)核查物种与登录号。实际计算从公开 NCBI 路径读取 FASTA，逐份核对 MD5。候选库有六份压缩文件字节数和公开副本不同，不能据此断言序列有差异。图中 T2T 是来源清单标签，正式组装级别见报告。主面板有 23 个 Chromosome、2 个 Complete Genome、25 个 Scaffold 和 5 个 Contig。
2. 使用 `minimap2 -x asm20 -k15 -w16 -I8G -t3 -N20 -p0.55 -c --cs=long` 对每个完整组装搜索。覆盖窗口至少 60%、一致性至少 70% 的已报告命中超过一个时排除。保留 MAPQ 40–254、两端各截断不超过 300 bp、一致性至少 75%、中心 900 bp 至少有 810 个 ACGT 的窗口。这些过滤不能保证绝对单拷贝、严格直系同源或中性。
3. GenoAstra 的 `Aln` 和 `build_blocks` 在同一对序列、同一方向上动态规划成链。稀疏扫描允许最大间隔 600 kb，要求两端各跨至少 200 kb。chr1 将 NC_000001.11 按 3 kb 无重叠铺窗，排除模糊碱基后有 76,747 个候选，成链间隔和最低跨度分别为 18 kb 与 7.5 kb。两种分析至少需 3 个锚点。坐标从 1 起计、闭区间，块跨度包括未观测的间隙。
4. 建树使用通过定位过滤的窗口，包括未成链的锚点。按人类坐标投影中心 900 bp，忽略相对人类的插入。联合树优先选择高覆盖窗口，要求至少 75% 物种出现、相邻起点至少相距 2.8 Mb、每列至少 70% 物种有碱基，每个窗口至少保留 250 列。用 IQ-TREE 的 GTR+G4 模型做无约束最大似然推断，另做 200 次按窗口重抽样的 JC69 邻接树对照。GenoAstra 负责读树、比较二分支、计算 RF 和绘图。

### 原项目中需要修正的解释

- 原树是分组结果拼合的汇总树。原文本树有 55 个末端、53 个标注数值的内部节点，其中按显示值计有 48 个至少为 0.99。根没有数值。比较时使用可解析的独立 Newick 文件，避免 PDF 中多余括号。原项目留存材料缺少完整的逐位点比对和链文件，本例是重新计算，不承诺恢复旧链的数值。
- 对完整哺乳动物组装采用 450 Mb 分段索引会使基于 MAPQ 的筛选失去可靠性。本例采用 8 Gb 单索引并检查日志，详见 [minimap2 手册](https://lh3.github.io/minimap2/minimap2.html)。更正普通狨 GCA_011100555.1 的下载目录为 `mCalJac1.pat.X`，识别 *Hylobates pileatus* 的 `LG01`（CM038516.1）。两种仰鼻猴的科为 Cercopithecidae，Colobinae 为亚科。11 种湿鼻类涉及 5 个科。
- 把 *P. hamadryas* 与 *P. kindae* 当作姐妹群时，第三种为 *P. anubis*，外群为 *Lophocebus aterrimus*，889 个窗口得到 D = −0.370、按染色体删一法 Z = −5.825。按重算树将 *P. hamadryas* 与 *P. anubis* 成对，在相同位点上得到 D = 0.061、Z = 0.810。按原登录号重算，890 个窗口上同一组检验的 Z 从 −5.934 变为 0.514。三种排列共享同一批数据，属于假设敏感性检查。改变姐妹群假设会改变 D 的解释，不能从这一对照直接认定基因流存在或缺失。
- 9 组四物种对照与 4 个固定网络单列为探索性分析。N1 两条链的 φ 均值为 0.364、0.357，95% HPD 分别为 0.050–0.822、0.055–0.742，批次 ESS 约 126、133。未检出不对称不足以证明只有不完全谱系分选。P3 的名称与方向描述存在冲突，故保留原始控制树与 φ 列名，以[软件参数定义](https://bpp.github.io/bpp-manual/bpp-4-manual/)为准。边界区间没有样本也不应记为无限贝叶斯因子。

[四物种排列与 D](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/current/quartets/quartets.tsv) · [固定网络、区间与诊断](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/current/networks/summary.tsv) · [P3 控制树](https://github.com/Wzhennan-icmm/GenoAstra/blob/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates/results/current/networks/P3/20267/bpp.ctl) · [软件及脚本](https://github.com/Wzhennan-icmm/GenoAstra/tree/7f86815b8a8fd2f926c6d3dfc013c2367a8835d9/examples/primates)
