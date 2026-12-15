# GenoAstra 中文使用指南

**主打应用** · [染色体共线性](#五种哺乳动物的染色体共线性图) · [从基因组比对到物种树](#从基因组比对到物种树) · [五物种实操与重复拷贝复核](examples/phylogeny/README.zh-CN.md)

[![恒河猴、大猩猩、黑猩猩、人和小鼠的五行染色体共线性图](examples/mammals/synteny.svg)](examples/mammals/README.zh-CN.md)

[查看原图](examples/mammals/synteny.svg) · [人 2 号染色体局部图](examples/mammals/chr2.svg) · [五物种比对与绘图教程](examples/mammals/README.zh-CN.md)

**4.0.1-gpu27** · [English](README.md) · [图形界面](README_GUI.md) · [比对引擎与参数](README_ALIGNERS.md) · [CUDA](README_GPU.md) · [多基因组分析](README_LASTZ_MUMSYN.md)

GenoAstra 基于 MUMmer 4.0.1，可从组装序列开始比对，也可直接查看已有结果。下方的五物种实例展示如何从染色体全景追踪到局部区段。

| 手头材料 | 推荐入口 | 需要的软件 |
|---|---|---|
| PAF、delta、SAM、BAM 或 BLAST 表格 | [独立查看器和示例](#1-用四条记录读懂点图) | 浏览器 |
| 一份比对文件，需要可复现的图 | `genoastra dotplot` | 命令行或源码中的 Python 脚本 |
| 两套 FASTA 组装 | `nucmer` | 已安装的比对程序 |
| 多套 FASTA 组装，需要共线性图和对应区间 | `genoastra run`、`genoastra extract` | 已安装的比对程序 |
| 多物种组装，需要提取共有位点、检查重复拷贝并建树 | [五物种实操](examples/phylogeny/README.zh-CN.md) | GenoAstra、MAFFT、IQ-TREE、BPP，另用 BLAST+ 复核 |
| 习惯点选文件和参数 | `genoastra gui` | 本机或服务器安装 |

## 五种哺乳动物的染色体共线性图

**从人的 2 号染色体开始看。** 沿着色带向上，可以看到黑猩猩的 2A 和 2B 分别对应人 2 号染色体的不同区段。[打开三物种局部图](examples/mammals/chr2.svg)可以看清这两组对应关系。从人 2 号染色体向下看，21 个区块连到了小鼠的 7 条染色体。

GenoAstra 对五套 UCSC 参考组装的常染色体和 X 染色体做了四组相邻物种比对，共绘制 **645 个共线性区块**。每条色带表示由多段 DNA 比对串联出的区间，内部可能有较长的未比对区间，尤其是人鼠这一行。深色描边表示相对方向相反。详细参数和数据来源见[完整示例](examples/mammals/README.zh-CN.md)。

```bash
# 在仓库根目录用 Python 3.9 或更高版本重画两张图
python3 examples/mammals/plot.py --out mammal-plots
```

[全图 SVG](examples/mammals/synteny.svg) · [区块坐标](examples/mammals/tables/blocks.tsv) · [从 FASTA 完整复现](examples/mammals/README.zh-CN.md#从-fasta-完整复现)

## 从基因组比对到物种树

**剔除存在竞争匹配的位点后，物种树还会保持原来的分支关系吗？** 本例以人的 X 染色体为参考，抽取 50 个各长 1 kb 的共有窗口。GenoAstra 从另外四种哺乳动物中提取对应区间，统一方向后逐位点运行 MAFFT。IQ-TREE 用串联矩阵建树，BPP 用各位点比对结果在多物种溯祖模型下推断物种树。

[![五种哺乳动物的分支关系，以及各物种 X 染色体上 50 个位点的位置和方向](examples/phylogeny/chrX.svg)](examples/phylogeny/README.zh-CN.md)

菱形标出在至少一套组装中发现竞争匹配的位点，图中显示的是原取样位置。以小鼠为外群，人和黑猩猩聚为一支，随后依次与大猩猩、恒河猴汇合。严格模式提取的 **250 条序列**均与原始 FASTA 及记录方向一致。串联矩阵共 **51,996 列**，其中 **11,000 个变异位点**。

| 位点筛选条件 | 位点数 | 比对列数 | 两种方法的无根树 RF 距离 | BPP 根节点 τ 后验均值 |
|---|---:|---:|---:|---:|
| X 染色体严格取样 | 50 | 51,996 | 0 | 0.04005 |
| 剔除在主染色体上另有长匹配的位点 | 47 | 48,975 | 0 | 0.05620 |
| 进一步要求自搜、正向和反向搜索均找回预期区间 | 36 | 37,014 | 0 | 0.05513 |

**三组数据得到相同的拓扑，参数估计有变化。** 用 BLASTN 独立回搜五套完整组装，发现 3 个位点有竞争匹配，另有 11 个位点的预期匹配未全部达到复核阈值。两轮剔除后均用保留的原始比对重新建树，没有补抽位点。RF 为 0 表示两种方法得到相同的无根树分支划分。表中 BPP 按各组数据设定默认先验。[固定先验和拓扑重算](examples/phylogeny/tables/fixed-priors.tsv)后，三组的根节点 τ 均值依次为 0.04005、0.05624 和 0.05540。τ 以每个位点的替换量计，不能直接换算为年份。

`--strict-loci` 检查过滤后保留的比对记录及窗口端点，单凭这一项无法证明全基因组单拷贝直系同源。全基因组复核是本示例额外执行的步骤。位点均来自 X 染色体，需考虑连锁。

**自动鉴定候选直系同源区间**　安装 NCBI BLAST+ 后，可以直接复核已有窗口，无需重新建树。将 `Osat` 换成原来的参考物种。若要从原比对重新抽取 200 个窗口，可将 `--candidates 文件名` 换成 `--loci 200`。

```bash
genoastra orthology -o run --tree-ref Osat --candidates run/phylo/loci.tsv -t 4
```

独立复核默认使用 `auto`。程序在各物种自身及参考物种与其他物种之间双向搜索竞争拷贝，检查投影比对是否真正参与共线链，并核实两侧共线支持。若原比对只用了染色体，逐个增加 `--orthology-fasta 物种代号=完整组装.fa.gz`，以纳入未定位序列。未提供的序列无法参与复核。

在 `run/orthology/` 查看逐物种证据 `calls.tsv`、逐窗口判定 `decisions.tsv` 及保留区间 `loci.tsv`。仅所有物种都符合条件的候选一对一直系同源窗口会导出 FASTA。使用 `--output-dir 新目录` 可另存复核结果。若要在建树前自动筛选，在 `genoastra run` 或 `genoastra tree` 中加上 `--orthology auto`，这两个命令默认仍关闭筛选。

[筛选方法、参数和测试](ORTHOLOGY.md) · `--loci` 指复核前的候选数量，程序不会补抽以达到该数量。用 `--orthology-min-loci` 设置建树所需的最少保留数。每个窗口的去留原因见 `phylo/orthology/decisions.tsv`。单拷贝结果仍可能受不同祖先拷贝独立丢失影响，多倍体物种需额外核实亚基因组归属。

[完整命令与结果解读](examples/phylogeny/README.zh-CN.md) · [250 条坐标](examples/phylogeny/tables/strict-intervals.tsv) · [逐位点复核](examples/phylogeny/tables/screen.tsv) · [两棵树](examples/phylogeny/tables/strict-trees.tsv) · [删点重建结果](examples/phylogeny/tables/refits.tsv) · [六项回归验证](examples/phylogeny/README.zh-CN.md#gpu27-的六项回归验证)

## 1. 用四条记录读懂点图

1. 从 [Releases](../../releases) 下载 `GenoAstra-Viewer-4.0.1-gpu27.html`。打开[示例 PAF](examples/genoastra-demo.paf)，在 GitHub 文件页下载原始文件。请保留制表符和 `.paf` 后缀。
2. 在本地浏览器中打开 HTML，将 PAF 拖进页面，点击「查看点图」。这一步无需安装比对程序、Python 或 WSL。
3. 让参考序列 `ref1` 位于横轴、查询序列 `query1` 位于纵轴。如有需要，用交换轴按钮切换。两条序列的标称长度均为 1 Mb。
4. 放大参考序列 480–680 kb 区间。图中应有 **3 段正向匹配和 1 段反向匹配**。第三段的斜率与另外三段相反。

![示例点图，三段正向匹配和一段反向匹配](examples/genoastra-demo.svg)

| PAF 行号 | 参考区间（kb） | 查询区间（kb） | 链方向 |
|---|---:|---:|:---:|
| 1 | 10–260 | 20–270 | + |
| 2 | 270–460 | 280–470 | + |
| 3 | 480–680 | 500–700 | − |
| 4 | 700–945 | 720–965 | + |

表中区间沿用原始 PAF 的 **0 起始、右端不含** 约定。例如第三行在参考序列上覆盖 `[480000, 680000)`，转换为 1 起始、闭区间即 480001–680000 bp。PAF 的前几列描述查询序列，作图时请核对轴标签。

这四条记录是人为构造的坐标，适合检查方向、缩放和导出。示例没有 FASTA 或 `cg:Z` 标签，无法还原真实碱基或逐个插入缺失。真实数据里，反向片段也可能来自组装方向、重复匹配或错误连接。判定倒位还需要核对两侧锚点和独立证据。

**从源码重建查看器和示例图**。在解压后的源码根目录执行以下命令，使用 Python 3，无需先编译比对程序。

```bash
python3 scripts/build_viewer.py --version 4.0.1-gpu27 --out GenoAstra-Viewer-4.0.1-gpu27.html
python3 scripts/genoastra.py dotplot examples/genoastra-demo.paf -p demo --formats svg
```

打开 `demo.html` 检查交互图，用 `demo.svg` 查看矢量图。独立查看器可载入不同文件，`demo.html` 则对应本次绘图结果。

## 2. 安装比对程序

先核对下载来源、版本及发布页提供的 SHA-256。下面的命令以版本化源码包为例。GitHub 自动生成的归档可能使用不同目录名，进入实际解压目录即可。

### Linux

准备支持 C++17 的编译器、GNU Make、Python 3、Perl 和 zlib 开发文件。优先使用带预生成 `configure` 的版本包。重新生成构建文件还需要 Autotools、Libtool、gettext 和 Yaggo。

```bash
tar -xzf genoastra-4.0.1-gpu27.tar.gz
cd genoastra-4.0.1-gpu27
./configure --prefix="$HOME/genoastra"
make -j4
make install
export PATH="$HOME/genoastra/bin:$PATH"
genoastra --version
command -v nucmer
genoastra gui --check
```

版本应显示 `GenoAstra 4.0.1-gpu27`。检查 `nucmer` 是否来自本次安装的 `bin` 目录。新开终端需重新设置 PATH，或将上述 `export` 行加入自己的 shell 配置。记录配置摘要中启用的引擎。需要 NVIDIA GPU 时，先看第 5 节再配置。

### Windows

Windows x64 安装程序 `GenoAstra-Setup-4.0.1-gpu27.exe` 在 WSL2 中构建和运行比对程序。安装程序未签名，请先核验来源和文件摘要。可用 PowerShell 计算摘要，与发布记录逐字符比较。

```powershell
Get-FileHash -Algorithm SHA256 .\GenoAstra-Setup-4.0.1-gpu27.exe
```

安装依赖需要联网。首次安装 WSL2 可能需要管理员权限和重启。安装后从桌面启动 GenoAstra，保留启动窗口，在浏览器中进行分析。下文 Bash 命令可在对应的 WSL 发行版中运行。较大的 FASTA 和临时文件宜放在 WSL 的 Linux 文件系统内。

### macOS

在源码根目录运行 `bash gui/install.sh`。按提示安装 Xcode 命令行工具，安装后双击桌面的 `GenoAstra.command`。Apple 芯片原生构建可用 MUMmer 与 LASTZ。当前内置的 minimap2 和 Winnowmap2 依赖 x86-64 SSE4.1，需使用时参看[通过 Rosetta 安装的说明](README_GUI.md)。macOS 使用 CPU 路径。

### 服务器

本机运行 `genoastra gui`。远程主机上运行 `genoastra gui --server`，再按终端提示在本机建立 SSH 隧道，打开输出的地址。访问链接包含令牌，不要将完整链接写入公开日志。图形界面可查看每个任务实际运行的命令，便于转成批处理脚本。

## 3. 比较两套组装

下文请使用自己的 FASTA 文件。建议每条序列的标题首个空白字符前使用唯一 ID，保留原始文件和校验值。示例中 `reference.fa` 在前，`query.fa` 在后。调换顺序后，参考唯一性、索引占用及坐标解释均可能改变。

```bash
nucmer -t 8 -p pair reference.fa query.fa
genoastra dotplot pair.delta -p pair_raw --formats svg
delta-filter -1 pair.delta > pair.1to1.delta
show-coords -rclT pair.1to1.delta > pair.1to1.coords.tsv
genoastra dotplot pair.1to1.delta -p pair_filtered --formats svg
```

先打开 `pair_raw.html` 观察全局排列，再与 `pair_filtered.html` 对照。原始 `pair.delta` 保留未经过上述一对一过滤的比对。`delta-filter -1` 有助于看清主对角线，也可能去掉真实的重复拷贝、片段复制或多倍体同源匹配。研究这类区域时请同时检查原始结果。坐标表来自 `show-coords`，不能直接作为 BED 文件。

### 如何选择引擎

| 引擎 | 适合优先尝试的场景 | 需要核对的因素 |
|---|---|---|
| MUMmer | 近缘组装、既有 delta 流程和精确匹配锚点分析 | 锚点唯一性、最短匹配长度、重复区多重匹配 |
| minimap2 | 大规模组装初筛和全局结构比较 | 预设与序列分化程度、短片段召回 |
| Winnowmap2 | 高拷贝重复区、着丝粒附近的补充比对 | 高频 k-mer 权重、两侧唯一锚点与多重命中 |
| LASTZ | 希望单独调整打分或种子条件的局部比对 | 掩蔽、打分阈值、计算开销 |

以下命令为独立示例。每次使用不同前缀，避免覆盖已有结果。预设仅作示范，宜先在有代表性的染色体或分层抽样区域上测试。

```bash
nucmer --aligner minimap2 --preset asm10 -t 8 -p mm2 reference.fa query.fa
nucmer --aligner winnowmap2 --preset asm10 -t 8 -p wm2 reference.fa query.fa
nucmer --aligner lastz -t 8 -p lz reference.fa query.fa
nucmer --aligner mummer --chain minimap2-rmq -t 8 -p rmq reference.fa query.fa
```

`--aligner` 选择整套比对引擎。`--chain` 只替换 MUMmer 锚点的链接或聚类算法。最后一行仍使用 MUMmer 的种子与延伸步骤，不能将该结果记作 minimap2 全流程。

### LASTZ 自动过滤高频种子

请使用 gpu27 随附的 nucmer 和 mummer-lastz。原 v4.0.1-gpu26 下载包尚未包含此功能。默认关闭。

```bash
nucmer --aligner lastz --lastz-repeat auto -t 1 -p filtered --paf filtered.paf reference.fa query.fa
```

程序根据参考序列中的种子出现次数自动设置阈值，过滤高频种子后仍用原序列延伸。重复拷贝较多的区域可能丢失匹配。详见[参数、使用范围与验证方法](README_LASTZ_MUMSYN.md#自动过滤高频种子)。

## 4. 多基因组共线性与序列提取

用自己的三套近缘组装画带状共线性图时，按希望展示的顺序列出 FASTA 文件。下例使用标准命令行流程。[五物种实例](examples/mammals/README.zh-CN.md)则针对不同物种对单独设置参数，并对查询序列做了分片。

```bash
genoastra run -o ribbons --pairs adjacent --aligner minimap2 --preset asm10 \
  -t 4 -j 1 --color-by chrom --same-scale --orient none --formats svg \
  A=A.fa B=B.fa C=C.fa
```

打开 `ribbons/plots/karyotype.svg` 查看 A–B、B–C 两组色带。如果还要计算 A–C，请用 `--pairs all`。带状图只连接相邻的轨道。

在图形界面的「多基因组比对」「导入比对文件」或「共线性区域」中，可以用 **桑基图配色** 切换 6 套颜色。要给已有结果换色，打开「共线性区域」，选好配色后点「导出当前视图 SVG」。切换配色会保留选区，不会重新比对，也不会改变点图。勾选 **区分同名与异名序列**，可按水稻示例同时区分序列名称和方向，显示四类色带。参见[稻属配色对照](https://github.com/Wzhennan-icmm/GenoAstra/wiki/Rice-phylogenomics#synteny-ribbon-palettes)。

命令行 `plot` 会重建区块表、断点表和统计汇总。请在结果目录的副本（下例为 `ribbons-copy`）上运行，并沿用原来的过滤、区块和排序参数。

```bash
genoastra plot -o ribbons-copy --ribbon-palette estuary --color-by label --formats svg
```

`run`、`import` 和 `plot` 均支持 `--ribbon-palette`。六种可选值为 `classic`（默认）、`estuary`、`meadow`、`dusk`、`clay`、`accessible`。`--color-by strand` 按显示方向着色，`label` 还区分序列名是否相同，`chrom` 沿首行染色体传递颜色。数字标签 chr01 和 1 会按同号显示，同号本身不能证明直系同源。

下面为三套组装指定稳定的短名称，默认完成三对比对。每个任务使用 8 个线程，同时运行 1 对。扩展到 N 套组装时，全组合共有 `N × (N − 1) / 2` 对。增加 `-j` 前先评估内存、显存及临时空间。

```bash
genoastra run -o comparison -t 8 -j 1 A=A.fa B=B.fa C=C.fa
genoastra dotplot -o comparison --pairs A:B --dot-blocks
```

| 输出位置 | 建议先检查的内容 |
|---|---|
| `comparison/report.html` | 输入基因组、两两比对概况和共线性图 |
| `comparison/summary.tsv` | 是否有三对结果、覆盖度、平均一致性与块数 |
| `comparison/pairs/` | 原始及过滤后的 delta、坐标、共线性块和断点区间 |
| `comparison/plots/` | 核型图、覆盖度矩阵及各对点图 |
| `comparison/run_manifest.json`、`run_steps.tsv` | 输入摘要、命令、运行状态、耗时与资源采样 |

如 A 中确有名为 `Chr1` 的序列，且长度足够，可查询下列区间。否则将序列名及坐标换成实际值。

```bash
genoastra extract -o comparison --region A:Chr1:1200000-1500000
genoastra extract -o comparison --region A:Chr1:1200000-1500000 --fasta region.fa --flank 2000
```

先查看候选对应区间、链方向及覆盖范围，随后再导出含侧翼的 `region.fa`。反向区域按对应方向取反向互补。重复、多倍体或跨断点区域可能有多个候选位置。没有找到对应区间时，应核实组装缺口和过滤条件，再判断是否存在真实缺失。多区域提取、导入已有结果及方法间差异比较见[完整命令说明](README_LASTZ_MUMSYN.md)。

### 提取共有位点并建树

[五物种实操](examples/phylogeny/README.zh-CN.md)提供从 FASTA 开始的完整命令、全基因组重复拷贝复核和删点重建方法。

参考基因组需要与其余所有基因组都有直接比对。准备好 MAFFT、IQ-TREE 和 [BPP](https://github.com/bpp/bpp/releases)，在上面的三物种比对结果上运行以下命令。

```bash
genoastra tree -o comparison --tree-ref A --loci 50 --locus-len 1000 \
  --seed 37 --strict-loci --locus-min-gap 1000 --max-n-frac 0 \
  --tree-methods concat,bpp --bpp-mode A01,A00 --bpp-runs 2 -t 4
```

gpu27 默认排除在任一物种中有多条过滤后比对完整覆盖的窗口。端点落在缺失处时，常规模式向窗口内裁剪，严格模式跳过整个窗口。查看 `phylo/loci.tsv` 中的实际坐标和 `phylo/tree_methods.tsv` 中的树。BPP A00 的结果见 `phylo/bpp/A00_parameters.tsv`，请先核对链间一致性和有效样本量。详见[窗口筛选和结果保护](README_LASTZ_MUMSYN.md#共有位点质控)。

## 5. 可选的 CUDA 加速

CUDA 只用于 MUMmer 引擎的部分精确匹配和延伸计算。使用支持相应 GPU 架构的 NVIDIA 驱动和 CUDA Toolkit。以 RTX A6000 的计算能力 8.6 为例，在新解压的源码目录运行以下命令。其他型号应替换 `CUDA_ARCH`，并确认工具链支持该架构。

```bash
./configure --prefix="$HOME/genoastra" --enable-cuda CUDA_ARCH=86
make -j4
make install
export PATH="$HOME/genoastra/bin:$PATH"
nucmer --gpu-info
genoastra gpu-test
```

自检通过后再用自己的数据对照。以下示例使用第 0 张可见设备。两张可见设备且资源充足时，可将 `0` 改为 `0,1`。

```bash
nucmer -t 8 -p cpu reference.fa query.fa 2> cpu.log
nucmer -t 8 --gpu --gpu-devices 0 --gpu-stats -p gpu reference.fa query.fa 2> gpu.log
cmp cpu.delta gpu.delta
```

`cmp` 退出码为 0 说明本次两个文件逐字节一致。若存在差异，先核对输入路径、文件头、记录顺序和实际命令，再比较坐标、方向、错配和插入缺失。请保留差异样例。程序可能将部分工作退回 CPU，判断加速效果前先查 `gpu.log`。每张卡各需容纳索引，多卡显存不能简单相加。

## 6. 复现和排错

在 Linux 或 WSL 中可用以下命令记录输入和安装路径。macOS 可用 `shasum -a 256` 计算摘要。

```bash
genoastra --version > version.txt
command -v nucmer >> version.txt
sha256sum reference.fa query.fa > inputs.sha256
```

同时保存源码版本或 Git 提交号、运行命令、预设、线程数、硬件信息和过滤参数。比较不同方法时固定输入、参考方向和评估区间，分开报告唯一序列与重复区的结果。比对覆盖度或方法间一致性不能单独证明准确度。发布前检查运行记录中的本机路径、主机名和未公开样本标识。

| 现象 | 排查步骤 |
|---|---|
| 找不到命令，或提示不认识新参数 | 检查 `command -v nucmer` 和 `command -v genoastra`，确认当前 PATH 优先使用本次安装目录。 |
| 查看器中有点图却无法导出碱基 | 补充比对时使用的 FASTA，检查序列 ID 和长度。只有坐标时不能恢复碱基。 |
| 浏览器载入超大文件时内存不足 | 改用服务器模式，或截取目标区域后再制图。保留原始全量结果供复核。 |
| 输出只有 SVG | PNG 和 PDF 转换需 `rsvg-convert` 或 Python 的 CairoSVG。SVG 可直接用于矢量编辑。 |
| GPU 利用率低或回退到 CPU | 核对 `nucmer --gpu-info`、编译架构、可用显存和 `--gpu-stats` 日志。详见 [GPU 说明](README_GPU.md)。 |
| Windows 界面未能启动 | 检查 WSL2 状态及 `%LOCALAPPDATA%\GenoAstra\launch.log`。安装失败则查看 `setup\install.log`。 |

**引用与许可**　请注明 GenoAstra 版本和实际使用的算法，引用 [MUMmer4 论文](https://doi.org/10.1371/journal.pcbi.1005944)及所用引擎的原始工作。参见[上游说明](README_MUMmer4.md)、[许可证](LICENSE.md)、[版权声明](COPYRIGHT)和[第三方组件](third_party/README.md)。
