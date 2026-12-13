# LASTZ 多线程比对、多基因组共线性分析与物种树（mumsyn）

本版本（GenoAstra 4.0.1-gpu27）在 GPU 版 nucmer 与 minimap2 / Winnowmap2 引擎的基础上，新增：

| 程序 | 作用 |
|---|---|
| `nucmer --aligner lastz` | LASTZ 成为 nucmer 的第 4 个比对引擎，`-t N` 多线程，输出 delta / SAM / PAF，MUMmer 下游工具直接可用 |
| `lastz-mt` | 多线程 LASTZ：命令行与 LASTZ 完全相同，输出 LASTZ 原生格式（MAF、AXT、SAM、PAF、general 等） |
| `mummer-lastz` | 基于 LASTZ 1.04.61 的 `lastz_32` 构建，目标序列上限约 4 Gbp。GenoAstra 新增可选的 `--seed-quantile`，默认关闭。 |
| `nucmer --multi` / `--genome-dir` / `--genome-list` | **多基因组模式**：nucmer 一个参数导入多个基因组，自动完成两两比对并绘制共线性图（内部调用 mumsyn） |
| `nucmer --multi … --loci N --locus-len L` | **物种树**：比对完成后随机抽取 N 个长 L 的同源位点，MAFFT 比对、串联，IQ-TREE 建树 |
| `mumsyn` | 多对多比对：输入多个基因组，自动两两比对、构建共线性块，并画出类似 JCVI 的共线性图 |
| `nucmer --multi … --tree-methods astral,bpp` | 随机位点的其他系统发生方法：ASTRAL 合并基因树、BPP 多物种溯祖、gCF/sCF（第 6.1 节） |
| `nucmer --multi … --busco-lineage L` | 共线性区域中有多少类群核心基因（BUSCO，第 7 节） |
| `mumsyn diff` | 不同比对方法（内核）结果之间的差异统计（第 8 节） |
| `nucmer --multi … --gff DIR --repeats DIR` | 每个基因组独有的序列、独有的新基因和独有的重复序列（`mumsyn unique`，第 9 节） |
| `nucmer --dotplot`、`mumsyn dotplot` | 任意两个基因组的点图：比对文件（delta、PAF、SAM、BAM、MAF、BLAST 表格）或多基因组结果，区域放大、identity 着色、contig 排序定向、共线性块、网格图；交互式 HTML 中框选区域或点击比对，查看坐标、提取序列、显示碱基比对（第 10 节） |
| `mumsyn import` | **导入其他程序的比对文件**（delta、PAF、SAM、BAM、MAF、BLAST 表格），不重新比对，直接画共线性图、点图、覆盖度矩阵并生成报告；可以多个文件、多个基因组（第 11 节） |
| `mumsyn extract` | **共线性区域的序列**：一个基因组上的区域或一个共线性区块，经两两比对（逐个插入缺失换算位置）找到它在其他基因组中的对应区域，提取这些区域的序列（另一条链上的取反向互补）；两个基因组没有直接比对时经过第三个基因组；**批量**：BED / GFF3 / GTF / 区间列表中的多个区间，每个区间一个 FASTA 文件，并可直接从全基因组比对得到以区间为参照的比对（第 12 节） |
| `mumsyn blast` | **BLAST**：DNA 或 RNA 序列用 NCBI BLAST+ 的 blastn 比对到结果中的基因组上（每个基因组的数据库只建一次），HSP 合成命中位置（转录本的外显子在一起），表格和 JSON；图形界面的 BLAST 页面（第 12.2 节） |
| `mumsyn gpu-test` | **GPU 自检**：显示 nucmer 能用的 GPU，比对两个模拟基因组，CPU 和 GPU 的结果必须完全相同，并计时（Windows 11 / WSL 2 的 GPU 支持见 README_GPU.md） |
| `mumsyn-gui` | **图形界面**：在浏览器中导入基因组、设置参数、运行两两比对和多基因组比对、导入比对文件画共线性图、查看进度和结果；在共线性图中点选区块或拖选区域，找到其他基因组中的对应区域并提取序列；Windows 11（WSL2）、macOS、Linux 的安装脚本和启动快捷方式；**Windows 安装程序 GenoAstra-Setup.exe**：普通的安装向导，双击后自动在 WSL 中安装依赖、编译、创建快捷方式，可在「设置 → 应用」中卸载；启动程序 GenoAstra.exe：启动失败时窗口不关闭，显示原因并记录在 launch.log 中（第 13 节，详见 README_GUI.md） |
| `mumsyn-gui --server` | **服务器模式**：图形界面运行在 Linux 服务器上，显示在自己电脑上运行的 ssh 命令和地址，用自己电脑的浏览器查看服务器上的比对结果：浏览服务器的文件夹，打开比对文件和 FASTA 文件（不用下载；序列由服务器读取，可直接使用 samtools faidx 的 `.fai`），点图放大、提取序列、批量提取，查看报告和图片，也可以开始新的比对；`--background` 退出登录后继续运行，`--stop` 停止；界面的「查看结果」和任务页面的「在查看器中打开」（README_GUI.md 第 6 节） |
| `GenoAstra-Viewer.html` | **独立查看器**：一个网页文件，Windows、macOS、Linux 上双击即在浏览器中打开，不需要安装和联网；导入 PAF、delta、SAM、BAM、BLAST 表格（可以是 gzip / bgzip 压缩的），点图放大，框选区域或点击比对提取序列、显示碱基比对，按区间批量查找其他基因组中的对应区域并下载 FASTA；文件不离开本机（README_GUI.md 第 5 节） |
| 运行记录（`run_manifest.json`、`run_steps.tsv`） | 每次运行的命令、输入文件的 sha256、程序版本、主机、参数、各阶段与各步骤的用时（单调时钟）、CPU 时间、进程树内存和 GPU 显存；基因组文件改变时相应的对重新比对（第 5 节） |
| `mumsyn simulate`、`mumsyn bench` | 带真值的模拟基因组对；基准测试：重复运行、记录用时与内存、比较输出是否相同、在模拟数据上计算准确率和断点区间（第 5 节） |
| `--index-cache` | 作为多对参考的基因组只建一次索引，按 sha256 保存、以后复用（第 5 节） |
| 断点区间、分歧位点、点图会话 | `pairs/A__B.breakpoints.tsv`；`mumsyn diff` 的分歧位点表与同尺度小点图（第 8 节）；提取区域的精度、唯一性与侧翼锚定（第 12 节）；点图放大后读取视图内全部比对、保存会话并用 `mumsyn dotplot --session` 画出同一视图（第 10 节） |

---

## 1. LASTZ 的多线程是怎样实现的

LASTZ 本身是单线程程序，而且它的全部运行状态都放在 500 多个全局变量里，无法在一个进程内安全地多线程化（改造会改变它的结果）。因此这里采用"**多线程调度 + 多个 LASTZ 工作进程**"的方式：

1. 把目标序列（target / 参考）和查询序列（query）**在序列边界处**切成若干组，再把正、反两条链分开，得到 `目标组 × 查询组 × 链` 个作业；
2. 调度器启动 N 个线程，每个线程驱动一个 LASTZ 工作进程，作业按估计工作量从大到小分配（LPT），保证负载均衡；
3. 所有作业完成后，按**单进程 LASTZ 的输出顺序**把结果合并（每条查询序列：先正链、后反链，每条链内按目标序列顺序）。

只在序列边界切分（不切断任何一条序列），所以不会产生被截断的比对。每个工作进程只装入自己那一组目标序列，内存占用也随之分摊。

### 结果是否与单进程 LASTZ 一致

| 拆分方式 | 一致性 |
|---|---|
| 拆分查询序列 | 完全一致（LASTZ 逐条处理查询序列） |
| 拆分正 / 反链 | 完全一致（LASTZ 两条链分开处理） |
| 拆分目标序列 | 测试中全部逐字节一致；`--step` > 1 时，每个目标块前自动补一段 N，使序列位置对 step 取模与单进程相同（LASTZ 只在 step 的整数倍位置取种子） |

实测：15 Mb 目标（3 条染色体）× 3.3 Mb 查询，`--notransition --step=20`，单进程 183 秒，`lastz-mt -t 2`（2 核机器，8 个作业）84 秒，38,309 条比对逐字节相同。核数越多，加速越明显；同时每个进程只装入部分目标序列，内存也更省。

需要说明的一点：LASTZ 用一个大小为 4M 的"对角线哈希表"记录已经延伸过的对角线，它本身就有哈希碰撞（属于 LASTZ 的启发式）。单进程运行时，所有目标序列被拼接成一条（`[multiple]`），不同染色体上的种子会互相碰撞；拆分后碰撞的模式不同。因此当目标基因组大于 4 Mb 时，极少数种子的取舍理论上可能不同（上面 15 Mb 的测试中没有出现差异）——这相当于 UCSC 按染色体拆分目标序列运行 LASTZ 的做法，比对质量不会变差。若需要严格逐字节相同，`lastz-mt` 加 `--mt-exact`（只拆分查询序列和链）。

以下选项会依赖全部序列的全局状态，程序会自动关闭相应的拆分（`--mt-verbose` 或 nucmer 的提示会说明原因）：

| 选项 | 处理 |
|---|---|
| `--chain`、`--maxwordcount`、`--seed-quantile` | 不拆分目标序列（LASTZ 在全部目标序列上一起做链接 / 统计词频） |
| `--queryhsplimit`、`--queryhspbest`、`--querydepth`、`--anyornone`、`--hspthresh=top…`、`--gappedthresh=top…` | 不拆分目标序列和链（依赖一条查询序列的全部比对） |
| `--masking`、`--census`、`--self`、`--infer`、`--targetcapsule`、`--writesegments` 等，以及未知选项 | 单进程运行 |
| 输出格式 `segments` | 不拆分目标序列（HSP 按发现顺序输出） |
| 输出格式 lav（LASTZ 默认）、text、blastn、rdotplot 等 | `lastz-mt` 单进程运行（`nucmer --aligner lastz` 不受影响） |

---

## 2. `nucmer --aligner lastz`

```bash
# 16 线程
nucmer --aligner lastz -t 16 -p out ref.fa qry.fa

# 速度更快的设置（LASTZ 手册中整条染色体比较的例子：--notransition --step=20）
nucmer --aligner lastz --preset fast -t 16 -p out ref.fa qry.fa

# 任意 LASTZ 参数
nucmer --aligner lastz -t 16 --engine-opts "--step=10 --hspthresh=4500 --gappedthresh=6000" -p out ref.fa qry.fa

# 同时输出 PAF（与 lastz --format=paf 完全相同）
nucmer --aligner lastz -t 16 --paf out.paf -p out ref.fa qry.fa
```

| 参数 | 说明 |
|---|---|
| `-t N` | 并行的 LASTZ 工作进程数 |
| `--preset` | `default`（LASTZ 默认参数，默认值）或 `fast`（`--notransition --step=20`） |
| `--lastz-repeat MODE` | 参考端种子词频过滤，可选 `off`（默认）、`auto` 或分位数。详见[自动过滤高频种子](#自动过滤高频种子) |
| `--engine-opts "…"` | 任意 LASTZ 选项；另有 `--unmask`：对两个输入都使用 `[unmask]`（软屏蔽的小写碱基也用于取种子）。`--format`、`--output` 不允许（输出由 nucmer 负责） |
| `--tmpdir DIR` | 临时文件目录（切分后的序列块与各作业输出），默认 `$TMPDIR` 或 `/tmp` |
| `--paf FILE` | 另外输出 PAF |
| `--delta` / `--sam-short` / `--sam-long` | 与其他引擎相同 |

说明：

- 序列中含 IUPAC 简并碱基（R、Y、K…）时，LASTZ 本身会报错退出；nucmer 会自动加上 `--ambiguous=iupac` 并给出提示。
- LASTZ 默认把小写（软屏蔽）碱基排除在取种子之外（延伸可以穿过）；需要时用 `--engine-opts "--unmask"`。
- 序列名按 FASTA 标题的第一个词（MUMmer 的规则），与 LASTZ 自己的命名规则（遇到 `|`、`:` 截断）无关，任何标题都不会出错。
- 已验证：delta 中每条比对的坐标和错误数（错配 + 缺口列）与 LASTZ 自身报告的完全相同；`-t 1` 与 `-t N` 的 delta 逐字节相同；`--paf` 与 `lastz --format=paf` 逐字节相同。

---

### 自动过滤高频种子

Linux 下请准备好[构建依赖](README.md#install)，从全新检出的源码安装。Git 不保留文件修改时间，下面的 `touch` 命令让 Make 复用仓库内已生成的构建文件和头文件。若自行修改了生成规则或参数定义，请重新生成相应文件。

```bash
git clone --depth 1 https://github.com/Wzhennan-icmm/GenoAstra.git
cd GenoAstra
touch aclocal.m4 configure config.h.in Makefile.in
find src tests -name '*_cmdline.hpp' -exec touch {} +
bash configure --prefix="$HOME/genoastra-main" --disable-shared
make -j4
make install
export PATH="$HOME/genoastra-main/bin:$PATH"
nucmer --help 2>&1 | grep -F -- --lastz-repeat
```

在高重复基因组上，许多种子可以命中大量位置。用 `--lastz-repeat auto` 可在主种子搜索前排除参考端出现频率极高的种子，保留原始序列用于延伸。默认 `off`。图形界面选择 LASTZ 后可勾选「自动过滤 LASTZ 高频种子」。本功能随 gpu27 提供，旧版 v4.0.1-gpu26 安装包不含此选项。请从同一源码构建 `nucmer`、`mummer-lastz` 和脚本。若设置了 `MUMMER_LASTZ`，请核对它指向的版本。

```bash
# 单组比对，保留对照
nucmer --aligner lastz -t 1 -p baseline --paf baseline.paf ref.fa qry.fa
nucmer --aligner lastz -t 1 --lastz-repeat auto -p filtered --paf filtered.paf ref.fa qry.fa

# 多基因组模式中每一对独立统计
genoastra run --aligner lastz --lastz-repeat auto --pairs adjacent \
  -t 1 -j 1 -o synteny --formats svg A=A.fa B=B.fa C=C.fa
```

- `auto` 对应 `0.9998`。也可显式指定 0 到 1 之间的分位数，不含两端。分位数越小，过滤通常越强。建议先比较默认与自动两组结果。
- 设 D 为索引中实际出现的不同种子词数量。把这些词的频次从小到大排列，取第 `max(1, floor(q × D))` 项为阈值。仅剔除频次严格大于阈值的词，保留并列值。若索引为空或所有词频次相同，均不删除。该分位数不等于被过滤碱基的比例。
- 算法借鉴 Winnowmap2 的高频词统计思路，直接统计 LASTZ 使用的索引键。种子模式、步长和软掩蔽都会影响结果。这里采用阈值过滤，未采用加权 minimizer 采样。不会输出重复区 BED，也不保证比对位置唯一。
- 标准错误和多基因组任务的 `pairs/*.log` 中记录 `distinct`、`cutoff`、`positions`、`removed_words`、`removed_positions`，依次表示不同种子词数、阈值、总索引位置数、移除词数、移除位置数。位置可以重叠。
- 过滤按整份参考计算，每个并行工作进程需要完整参考索引。大基因组建议在 `nucmer` 下从 `-t 1` 开始，在 `genoastra run` 下从 `-t 1 -j 1` 开始，评估内存后再增加并发。
- 原生工具可用 `lastz-mt -t 1 'ref.fa[multiple]' qry.fa --seed-quantile=0.9998 --format=paf`。请勿与 `--maxwordcount`、`--targetcapsule`、`--segments` 或 `--infer` 同用。

重复序列内部的真匹配可能丢失。由低拷贝侧翼起始的比对仍能穿过重复区。LASTZ 还可能直接报告与完整参考分区完全相同的查询。研究近期复制、旁系同源或多倍体时，建议保留未过滤对照，检查目标区间覆盖与拷贝保留情况。

**人和黑猩猩的区间对照**。选用 UCSC 人 hg38 chr2 `[10,000,000, 10,200,000)` 作参考，黑猩猩 panTro6 chr2A `[9,600,000, 10,800,000)` 作查询，坐标从 0 开始、左闭右开。三组均使用 1 个 CPU 工作进程及 `--unmask --notransition --step=5 --nogapped`，只测试无缺口的种子查找与延伸，按本段参考独立统计种子。

| 设置 | 词频阈值 | 移除种子位置 | PAF 条数 | 参考覆盖 bp | 查询覆盖 bp | 最长参考跨度 bp |
|---|---:|---:|---:|---:|---:|---:|
| `off` | — | 0 | 157491 | 199686 | 400020 | 4056 |
| `auto` | 11 | 116 | 155949 | 199686 | 399887 | 4056 |
| `0.99` | 3 | 1634 | 90587 | 199686 | 396224 | 4056 |

参考覆盖按 PAF 参考端区间取并集计算。覆盖不代表正确定位。本例只反映所测片段的结果，不能据此推断全基因组加速比或准确率变化。[复现脚本](gpu_tests/lastz_repeat_mammals.py) · [运行记录](https://github.com/Wzhennan-icmm/GenoAstra/actions/runs/48996373165)

参考索引中有 39,997 个种子位置、37,397 种不同的种子词。`auto` 移除了 8 种，`0.99` 移除了 293 种。与 `off` 相比，`0.99` 的 PAF 条数减少了 42.5%，查询端覆盖减少了 3,796 bp。另一次有缺口比对的未过滤对照超过了 180 秒的测试时限，因此这里不报告有缺口比对的速度差异。

[英文说明和验证脚本](README_LASTZ_REPEATS.md) · [Linux 回归测试](https://github.com/Wzhennan-icmm/GenoAstra/actions/workflows/lastz-repeats.yml)

---

## 3. `lastz-mt`：多线程 LASTZ

把 `lastz` 换成 `lastz-mt -t N` 即可，其余参数不变：

```bash
lastz-mt -t 32 hg38.fa[multiple] panTro6.fa --format=maf --notransition --step=20 > out.maf
lastz-mt -t 32 ref.fa[multiple,unmask] qry.fa --format=axt --chain --gapped --output=out.axt
```

| lastz-mt 参数 | 说明 |
|---|---|
| `-t N`、`--threads=N` | 并行进程数（默认：全部 CPU） |
| `--mt-jobs=N` | 每个线程的目标作业数（默认 3，越大负载越均衡，但目标序列索引的重复构建越多） |
| `--mt-exact` | 不拆分目标序列，保证与单进程逐字节相同 |
| `--tmpdir=DIR`、`--keep-tmp` | 临时目录 / 保留临时文件 |
| `--lastz=PATH` | 指定 LASTZ 程序（默认 `mummer-lastz`，也可用环境变量 `MUMMER_LASTZ`） |
| `--mt-verbose` | 显示作业划分与进度 |

可并行合并的输出格式：`general[-][:字段]`、`mapping[-]`、`segments`、`paf[:minimap2]`、`cigar`、`differences`、`sam[-]`、`softsam[-]`（及 `+eqx`）、`maf`、`maf+`、`maf-`、`axt`、`axt+`。合并时会处理：文件头（MAF/AXT 头部中回显的命令行会还原）、SAM 的 `@SQ` 行、AXT 的比对编号和 general 格式的 `number` 字段（重新连续编号）、`--markend`、`--output=`。

---

## 4. 多基因组模式：`nucmer --multi`

在 nucmer 中加一个参数即可导入多个基因组：自动完成所有两两比对，比对结束后自动绘制共线性图、点图、覆盖度矩阵并生成 HTML 报告，结果在 `-p` 指定的目录（默认 `synteny`）。nucmer 的其他参数（`--aligner`、`--preset`、`--engine-opts`、`--gpu`、`--maxmatch`、`-l`、`-c`、`--chain` 等）会原样用于每一对的比对。

```bash
# 列出多个基因组文件（可用 名字=文件 指定显示名，支持 .gz）
nucmer --multi -t 32 -p syn Rice=rice.fa Maize=maize.fa.gz Sorghum=sorghum.fa

# 导入一个目录中的全部基因组（.fa .fasta .fna .fas .fsa，可 .gz），按文件名排序
nucmer --genome-dir genomes/ --aligner lastz --preset fast -t 32 -p syn

# 用样本表导入（每行：名字<TAB>FASTA）
nucmer --genome-list genomes.tsv --aligner minimap2 -t 32 -p syn

# 原版 MUMmer 引擎 + 2 块 GPU，两对同时比对（每块 GPU 一对），并指定作图参数
nucmer --multi --gpu --gpu-devices 0,1 --pair-jobs 2 -t 16 -p syn \
       --plot-opts "--orient auto --color-by chrom --order Rice,Sorghum,Maize" A.fa B.fa C.fa
```

**所有比对算法都可用于多基因组模式**：`--aligner` 与 `--chain` 可以写多个（逗号分隔）或 `all`。每种"比对方法"（引擎，或 MUMmer 引擎 + 共线性模块）各自完成全部两两比对，结果放在 `-p` 目录下以方法命名的子目录中（各有完整的图和报告），顶层 `report.html` 与 `methods.tsv` 对比各方法的比对覆盖、identity、共线性块、倒位和耗时；建树时还会给出各方法物种树之间的 Robinson–Foulds 距离（`trees_rf.tsv`）。

| 比对方法 | 指定方式 |
|---|---|
| `mummer` | MUMmer 原版（MEM 锚点 + mgaps 聚类 + 延伸），可加 `--gpu` |
| `mummer+minimap2` / `mummer+minimap2-rmq` / `mummer+winnowmap2` | `--aligner mummer --chain minimap2,minimap2-rmq,winnowmap2`（MUMmer 锚点 + 其他共线性模块） |
| `minimap2` / `winnowmap2` | `--aligner minimap2,winnowmap2` |
| `lastz` | `--aligner lastz`（多进程并行） |
| 全部 7 种 | `--aligner all --chain all` |

```bash
nucmer --multi --aligner all --chain all --lastz-preset fast -t 32 -p syn A.fa B.fa C.fa
nucmer --genome-dir genomes/ --aligner mummer,lastz --gpu --lastz-opts "--step=10" -t 32 -p syn
```

多基因组模式的全部参数（都可以直接写在 nucmer 命令行上；`--plot-opts` / `--tree-opts` 仍然可用）：

| 类别 | 参数 |
|---|---|
| 输入与输出 | `--multi`、`--genome-dir DIR`、`--genome-list FILE`、`-p DIR`（默认 `synteny`） |
| 比对对象 | `--pairs all\|adjacent\|ref`、`--pair-jobs N`（同时比对的对数）、`-t N`（每对线程数） |
| 比对方法 | `--aligner`（可多个/all）、`--chain`（可多个/all）、`--gpu`、`--gpu-devices`、`--preset`、`--engine-opts`（单一引擎时）、`--minimap2-preset`、`--winnowmap2-preset`、`--lastz-preset`、`--minimap2-opts`、`--winnowmap2-opts`、`--lastz-opts`、`--tmpdir`，以及 nucmer 的全部比对参数（`--maxmatch`、`--mum`、`-l`、`-c`、`-b`、`-g`、`-L`、`--chain-max-gap`、`--chain-bw`、`--primary-only` 等，自动用于对应的引擎） |
| 过滤 | `--filter 1\|m\|r\|q\|g\|none`、`--min-identity PCT`、`--min-aln-len LEN` |
| 共线性块 | `--block-gap BP`、`--min-block BP`、`--min-block-alns N` |
| 共线性图 | `--order`、`--chroms G=chr1,chr2`（可重复）、`--max-chroms`、`--min-chrom-len`、`--min-chrom-frac`、`--sort-chroms file\|length\|name`、`--reorder auto`、`--orient auto`、`--color-by strand\|chrom`、`--highlight SEQ`（可重复）、`--same-scale`、`--title`、`--width`、`--track-gap`、`--chrom-gap`、`--ribbon-opacity` |
| 点图与格式 | `--dot-size`、`--dot-line`、`--dot-aspect`、`--formats svg,png,pdf` |
| 物种树 | `--loci N`、`--locus-len L`、`--tree-ref`、`--seed`、`--max-n-frac`、`--tree-msa locus\|concat`、`--mafft`、`--mafft-opts`、`--iqtree`、`--iqtree-model`、`--bootstrap`、`--tree-partition`、`--outgroup`、`--iqtree-opts` |

各参数的含义与 `mumsyn` 中同名参数相同（见第 5、6 节）。

说明：原版 MUMmer 引擎（默认 `--aligner mummer`）不能直接读 .gz，会自动解压到输出目录的 `genomes/` 中再比对；minimap2 / winnowmap2 / lastz 引擎直接读 .gz。比对完成后想改图，不必重新比对：`mumsyn plot -o syn …`。`--delta`、`--sam-*`、`--paf`、`--save`、`--load` 在多基因组模式下不可用（每对的结果都在 `syn/pairs/` 中）。

## 5. `mumsyn`：多基因组两两比对 + JCVI 风格共线性图

`nucmer --multi` 实际调用的就是 mumsyn，也可以直接使用它：

```bash
# 3 个基因组，两两比对（3 对），默认 minimap2 引擎，每对 16 线程
mumsyn run -o syn_out -t 16 A.fa B.fa C.fa

# 用 LASTZ（多线程），每次并行 2 对，每对 16 线程
mumsyn run -o syn_out --aligner lastz --preset fast -t 16 -j 2 A.fa B.fa C.fa D.fa

# 用 MUMmer 原版引擎 + 2 块 GPU（两对同时跑，各用一块 GPU）
mumsyn run -o syn_out --aligner mummer --gpu --gpu-devices 0,1 -j 2 -t 16 A.fa B.fa C.fa

# 自定义名字：LABEL=文件；或者 -g 样本表（每行 名字<TAB>FASTA）；或者 -d 目录
mumsyn run -o syn_out Rice=rice.fa.gz Maize=maize.fa.gz Sorghum=sorghum.fa.gz
mumsyn run -o syn_out -d genomes/
```

### 流程

1. 读取各基因组（支持 gzip），记录序列长度；
2. 对每一对基因组运行 `nucmer`（可选 `--aligner mummer|minimap2|winnowmap2|lastz`，`--gpu`），再用 `delta-filter` 过滤（默认 `-1` 一对一，`--filter m` 多对多，可设 `--min-identity`、`--min-aln-len`）；再次运行时，nucmer 命令相同（线程数除外）且两个基因组文件的 sha256 未变的比对直接复用，只改了过滤参数时只重新过滤（`--force` 强制重新比对）；`--gpu-devices 0,1` 配合 `-j 2` 时，每块 GPU 同一时间只跑一对；
3. 把共线的比对串成**共线性块**（同一对序列、同一方向，相邻比对在两个基因组中的间隔都不超过 `--block-gap`，动态规划求最优链）；块的最小长度 `--min-block`。两者默认按基因组大小自动选择（间隔 = 较小基因组的 0.2%，在 20 kb–1 Mb 之间；最小长度 = 0.05%，在 5–200 kb 之间）；
4. 作图并生成报告。

### 输出

| 文件 | 内容 |
|---|---|
| `report.html` | 报告：基因组与两两比对统计表、全部图（鼠标悬停显示每条共线性带 / 染色体 / 点图单元的详细信息） |
| `plots/karyotype.svg/png/pdf` | **共线性图**（类似 `jcvi.graphics.karyotype`）：每个基因组一行染色体，相邻基因组之间用曲线带连接共线性块；蓝色 = 同向，橙色 = 倒位 |
| `plots/dotplot_A__B.svg/png/pdf` | 每对基因组的点图（类似 `jcvi.graphics.dotplot`），蓝色正向、橙色反向 |
| `plots/matrix.svg/png/pdf` | 所有基因组两两之间的共线性覆盖度矩阵 |
| `summary.tsv` | 每对的比对数、比对覆盖、平均 identity、共线性块数、块覆盖度、倒位块数 |
| `pairs/A__B.delta`、`.filter.delta` | nucmer 原始 / 过滤后结果（可继续用 show-coords、mummerplot、dnadiff 等） |
| `pairs/A__B.coords.tsv`、`.blocks.tsv` | 比对坐标表、共线性块表 |
| `pairs/A__B.breakpoints.tsv` | 共线性块之间的断点区间（两个基因组上各一行）：左右两侧比对的最后 / 第一个碱基、区间宽度（未定位的碱基数，重叠时为负）、类型（易位、倒位、转座、插入、重复）、两侧在对方基因组上的位置和方向；嵌在大块中的小倒位给出两个断点 |
| `pairs/A__B.run.json` | 这一对的比对记录：命令、两个基因组的 sha256、每一步的用时和内存 |
| `run_manifest.json` | 运行记录（最近 50 次）：命令行、输入文件的大小 / 修改时间 / sha256、mumsyn 与各程序的版本、主机（CPU、内存、GPU）、参数、各阶段用时、结束状态（完成、部分失败、失败、中断） |
| `run_steps.tsv` | 每一步的墙钟时间（单调时钟）、用户 / 系统 CPU 时间、内存峰值（单个进程与整个进程树，采样）、GPU 显存峰值、退出码 |
| `jcvi/` | JCVI 输入文件（bed、`.anchors.simple`、`seqids`、`layout`），装有 JCVI 时可用 `python -m jcvi.graphics.karyotype seqids layout` 重新绘制 |

PNG / PDF 需要系统里有 `rsvg-convert`（librsvg）或 Python 的 `cairosvg`，否则只输出 SVG。

### 重新作图（不重新比对）

```bash
mumsyn plot -o syn_out --order C,A,B --reorder auto --orient auto --color-by chrom
mumsyn plot -o syn_out --chroms A=Chr1,Chr2,Chr3 --chroms B=b1,b2 --highlight Chr2
mumsyn plot -o syn_out --block-gap 200000 --min-block 50000 --same-scale
```

| 显示参数 | 说明 |
|---|---|
| `--order A,B,C` | 共线性图中基因组的上下顺序（默认按输入顺序；只有比对过的相邻基因组之间会画连线，`--pairs all` 时任意顺序都可以） |
| `--chroms G=chr1,chr2,…` | 指定某个基因组显示哪些序列及顺序（可重复） |
| `--max-chroms`、`--min-chrom-len`、`--min-chrom-frac` | 自动选择显示的序列：默认最多 40 条，长度不低于最长序列的 1%（过滤小 contig） |
| `--sort-chroms file\|length\|name` | 序列排列顺序（默认按 FASTA 中的顺序；name 为自然排序 chr1, chr2, …, chr10） |
| `--reorder auto` | 每一行的序列按与上一行的共线关系重新排序（适合未定序的 scaffold） |
| `--orient auto` | 与上一行主要呈反向的序列以反向互补显示（名字后加 ′ 标记），减少交叉 |
| `--color-by strand\|chrom` | 连线颜色：按方向（默认），或按第一行基因组的染色体着色并沿共线性块一直传递到下面各行（类似 JCVI 的染色体涂色；前 8 条染色体各一色，其余灰色；倒位块加描边） |
| `--highlight SEQ` | 只突出某些序列的连线，其余变灰（可重复） |
| `--same-scale` | 所有行使用相同的 bp/像素比例（默认每行各自铺满宽度） |
| `--width`、`--track-gap`、`--ribbon-opacity`、`--dot-size`、`--dot-aspect`、`--title`、`--formats` | 尺寸、透明度、标题、输出格式 |

比对相关参数：`--aligner`、`--preset`、`--engine-opts`、`--nucmer-args`（其他 nucmer 参数，如 `"--maxmatch -l 30"`）、`--gpu`、`--gpu-devices`、`-t`（每对的线程数）、`-j`（同时比对的对数）、`--pairs all|adjacent|ref`（全部两两 / 只比相邻基因组 / 第一个对其余）、`--filter`、`--min-identity`、`--min-aln-len`、`--tmpdir`、`--force`、`--index-cache [DIR]`。

**索引缓存**（`--index-cache`，mummer 引擎）：一个基因组作为两对以上的参考时，它的后缀数组索引只建一次（`nucmer --save`），各对用 `--load` 读入；索引按基因组的 sha256 与建索引参数存放在 `DIR`（默认 `OUT/index_cache`），以后的运行只要基因组和参数不变就直接复用。比对结果与不用缓存时相同。

### 模拟数据与基准测试

```bash
# 一对模拟基因组：替换与小插入缺失、倒位、易位、缺失、插入、片段重复、重复序列家族、N 区段，附真值表
mumsyn simulate -o sim --size 10M --divergence 0.02 --duplications 6 --seed 3
# 基准测试：每种配置重复 3 次；记录命令、输入的 sha256、用时、内存；模拟数据另算准确率与断点
mumsyn bench -o bench --simulate size=10M,divergence=0.02 --seeds 3 --engines mummer,minimap2 -t 1,8 --gpu off,on
mumsyn bench -o bench2 --pair rice=IRGSP.fa,9311.fa --engines mummer,upstream --upstream /opt/mummer-4.0.1/bin/nucmer
```

`mumsyn simulate` 输出 `A.fa`、`B.fa`、`truth.tsv`（B 的每一段来自 A 的哪里、方向和类别）、`truth_indels.tsv`、`events.tsv`、`n_runs.tsv`、`sim.json`（参数与种子）。

`mumsyn bench` 输出 `manifest.tsv`（每次运行的配置、命令、输入的 sha256）、`raw/RUN/`（日志、delta、`run.json`）、`metrics.tsv`（墙钟时间、CPU 时间、内存峰值、GPU 显存、比对数、比对碱基、是否退回 CPU；模拟数据上：抽样位置的精确率与召回率（一对一过滤前后）、找到的断点数、断点区间宽度的中位数、真值到区间的最大距离）、`consistency.tsv`（同一配置各次重复、不同线程数和 GPU 的输出是否逐字节相同，或记录相同、顺序不同）、`summary.tsv`（各配置的中位数与范围）。`--drop-caches` 在每次运行前清空页面缓存（需要 root），否则第一次之后的运行记为热缓存；`--engines upstream` 运行原版 MUMmer 4.0.1 的 nucmer（`--upstream PATH`）作为对照；`--strict` 时应当相同的输出不同则以状态 1 退出。

---

## 6. 物种树：随机同源位点 → MAFFT → IQ-TREE / ASTRAL / BPP

多物种比对完成后，自动随机抽取指定数目的位点、按指定长度提取序列，同一位点在各物种间对齐，同一物种的各位点串联，再用 IQ-TREE 建物种树：

```bash
# 5 个物种，比对后随机抽取 200 个 1000 bp 的位点建树，以 E 为外类群
nucmer --genome-dir genomes/ -t 32 -p syn --loci 200 --locus-len 1000 --tree-opts "--outgroup E"

# 已经比对过的结果上（重新）建树，不重新比对
mumsyn tree -o syn -t 32 --loci 500 --locus-len 2000 --seed 2
```

流程：

1. **抽取位点**：在参考物种（默认第一个基因组，`--tree-ref` 指定）上随机抽取长度为 L 的窗口（互不重叠，随机种子 `--seed`，默认 1，结果可重复）；
2. **定位同源区**：通过参考物种与其他每个物种的两两比对（默认一对一过滤 `-1`），按比对中的插入缺失逐碱基换算出窗口在每个物种中的精确坐标；要求窗口在每个物种中都完整落在同一条比对内，否则换一个窗口；反向比对的区段自动取反向互补，保证所有物种同一方向；
3. **过滤**：任一物种中 N 或简并碱基超过 `--max-n-frac`（默认 5%），或长度不在 0.5–2 倍 L 之间的位点被舍弃；
4. **比对与串联**：默认 `--tree-msa locus`：**每个位点单独用 MAFFT 比对**，再把各位点按相同顺序串联成超矩阵——同一位点在各物种中严格对齐、互不串位，并输出 `partitions.nex`（每个位点一个分区）；`--tree-msa concat`：先把同一物种的各位点串联，再对串联序列做一次 MAFFT（即"先串联后比对"）；
5. **建树**：IQ-TREE（自动识别 iqtree3 / iqtree2 / iqtree 1.x 的参数写法），默认 `-m MFP`（ModelFinder 选模型）、`-B 1000` 超快自展（物种数 ≥ 4 时）；`--tree-partition` 使用分区模型；`--outgroup` 指定外类群；
6. **出图**：物种树（外类群定根，否则中点定根，标注自展值）放在报告中，并输出 SVG/PNG/PDF。

| 参数 | 说明 |
|---|---|
| `--loci N` | 位点数（nucmer 与 mumsyn 都有；0 = 不建树） |
| `--locus-len L` | 参考窗口长度（bp，默认 1000） |
| `--strict-loci` | 要求两端均有对应碱基 |
| `--locus-min-gap BP` | 每条序列内的最小间距，默认 0 |
| `--tree-opts "…"` | （nucmer）其余建树参数，见下 |
| `--tree-ref NAME` | 抽取位点的参考物种（默认第一个） |
| `--seed N` | 随机种子（默认 1） |
| `--max-n-frac F` | 允许的非 ACGT 比例（默认 0.05） |
| `--tree-msa locus\|concat` | 逐位点比对后串联（默认）/ 先串联后比对 |
| `--mafft PATH`、`--mafft-opts "…"` | MAFFT 程序与参数（默认 `--auto --quiet`） |
| `--iqtree PATH`、`--iqtree-model M`、`--bootstrap N`、`--tree-partition`、`--outgroup NAME`、`--iqtree-opts "…"` | IQ-TREE 程序与参数 |

需要 MAFFT 和 IQ-TREE 在 PATH 中（例如 `conda install -c bioconda mafft iqtree`），否则在比对开始前就会报错提示。需要至少 3 个物种，且参考物种要与其他所有物种都比对过（`--pairs all`，或 `--pairs ref` 且参考物种为第一个）。

输出（`phylo/`）：`loci.tsv`（每个位点在每个物种中的序列名、起止、方向、所在比对的 identity）、`loci/locus_NNNN.fa`（未比对）与 `.aln.fa`（MAFFT 结果）、`concat.aln.fa`（串联比对）、`partitions.nex`、`species_tree.treefile` / `.iqtree` / `.log`（IQ-TREE）、`species_tree.svg/png/pdf`；报告中有位点数、串联长度、变异位点、简约信息位点、模型等统计。

### 共有位点质控

gpu27 在每个物种的 `.filter.delta` 中检查完整覆盖参考窗口的比对。多个候选即使相似度不同也会被排除，并继续尝试其他窗口。过滤前丢失的拷贝、跨多个比对片段的重复和未组装的序列仍需另行检查。共有位点可能存在替换和插缺，不能直接视作已验证的单拷贝直系同源位点。

- `--strict-loci` 要求窗口的两个端点都有对应碱基。常规模式将落在缺失区的端点向窗口内裁剪，保留内部插入。每个基因组的同一条序列上都不允许选中的区间相互重叠。
- `--locus-min-gap 1000` 要求同一条 FASTA 序列内相邻区间之间至少有 1,000 bp 空隙，默认 0。不同 contig 或人为切块的序列独立计算。间距不能证明位点独立。
- 先核对 FASTA 摘要、标识符和提取长度。早期结果若没有原始摘要则提示警告，建树前仅能对照序列名和长度。重跑使用单独目录，推断成功才替换 `phylo/`，原目录保留为 `.phylo-previous-*/phylo`。未完成的日志可能留在 `.phylo-build-*`。输入或比对变更后，重新绘图时会略过过期的树。
- MAFFT 输出必须包含全部物种，序列等长且去除缺口后与输入一致。变异列和简约信息列统计兼容大小写。使用 `--tree-partition` 必须选择 `--tree-msa locus` 和串联建树方法。
- BPP A00 支持 4.7.0 的下划线表头和 4.8.8 的冒号表头。若链缺少节点、样本数不足或参数集合不一致，程序将停止汇总。单链不能评估链间一致性。

### 6.1 其他系统发生方法：ASTRAL、BPP、一致性因子

同一批随机位点还可以用多物种溯祖（MSC）方法建树，`--tree-methods` 选择（逗号分隔或 `all`）：

| 方法 | 做法 | 结果 |
|---|---|---|
| `concat`（默认） | 位点串联成超矩阵，IQ-TREE 最大似然 | `species_tree.treefile`，UFBoot 支持度 |
| `astral` | 每个位点一棵 IQ-TREE 基因树（IQ-TREE 2/3 用 `-S` 一次完成；1.x 逐位点并行），再用 ASTRAL 汇总 | `astral/astral.tre`，局部后验概率；与物种树拓扑相同的基因树比例 |
| `cf` | 在串联树上计算基因一致性因子 gCF 与位点一致性因子 sCF（IQ-TREE ≥ 2.2.2 用似然 sCF `--scfl`，更早版本 `--scf`） | `concordance/concordance.tsv`、带 "UFBoot/gCF/sCF" 标注的树 |
| `bpp` | BPP 4（Flouri 等 2018）：**A01** 在 MSC 下推断物种树（贝叶斯），**A00** 在 A01 的最大后验（MAP）树上估计各节点的分化时间 τ 和祖先群体大小 θ | `bpp/A01_trees.tsv`（各拓扑后验概率）、`A00_parameters.tsv`（均值、中位数、95% HPD、ESS）、`bpp_species_tree.tre / .nex`（FigTree 可读，含 τ、θ 与 HPD 注释）、时间树图 |

```bash
# 所有方法：串联 ML、ASTRAL、gCF/sCF、BPP（A01 + A00）
nucmer --genome-dir genomes/ -t 32 -p syn --loci 300 --locus-len 1000 --outgroup E --tree-methods all

# 只用 BPP，4 条链，按 5e-9 替换/位点/年、世代 1 年换算为年代和有效群体大小
mumsyn tree -o syn -t 32 --loci 300 --tree-methods bpp --bpp-runs 4 --bpp-rate 5e-9 --gen-time 1

# 一个物种有多个基因组（个体）时，BPP 可估计该物种的 θ
mumsyn tree -o syn -t 32 --loci 300 --tree-methods bpp --species-map "Ath_Col=Ath,Ath_Ler=Ath"
```

BPP 部分的细节：

- **输入**：每个位点的 MAFFT 比对写成 BPP 的多位点 phylip 格式（`bpp/loci.txt`，序列名 `个体^个体`），`imap.txt` 把个体（基因组）对应到物种；默认每个基因组一个物种，`--species-map` 可把多个基因组归为同一物种；`--bpp-loci N` 只用前 N 个位点（位点本身是随机抽取的）。
- **先验**：默认根据位点计算物种间平均 p 距离自动设定：τ（根年龄）~ invgamma(3, b)，均值为最大距离的一半；θ ~ invgamma(3, b)，均值为最小距离的三分之一；a = 3 的逆伽马分布很宽（标准差等于均值）。可用 `--bpp-tauprior`、`--bpp-thetaprior` 指定，`--bpp-model GTR`、`--bpp-opts "alphaprior = 1 1 4; …"` 加其他控制项。
- **起始树 / 固定树**：A01 的起始树为串联树（外类群或中点定根），没有串联树或使用 `--species-map` 时为 p 距离的 UPGMA 树，或 `--bpp-tree` 给定；A00 默认用 A01 的 MAP 树，只做 A00（`--bpp-mode A00`）时用 `--bpp-tree` 或上述起始树。
- **多条链与收敛检查**：`--bpp-runs`（默认 2）条不同种子的独立链并行运行，线程平分（`threads = T 起始核 1`，绑定到不同核心）；A01 比较各链的 MAP 树及分支后验概率（差异 > 0.1 时警告），A00 计算每个参数在每条链中的 ESS（批均值法）与链间均值差异（ESS < 200 或差异 > 10% 时警告），然后合并各链的样本给出后验均值和 95% HPD。默认 burnin 20000、sampfreq 2、nsample 50000，正式分析请根据收敛情况加大。
- **版本兼容**：自动识别 BPP 版本并按对应的控制文件写法生成（4.8 起 `jobname`、新 `finetune` 语法；更早版本 `outfile/mcmcfile`、旧 `finetune`、数字形式的先验）；若被拒绝，自动换另一种写法重试，所有尝试的报错都会给出。
- **单位换算**：τ 为每位点替换数；给出 `--bpp-rate`（每位点每年替换率）时换算为百万年，再给出 `--gen-time`（年）时把 θ = 4Nμ 换算为有效群体大小 N。

| 参数 | 说明 |
|---|---|
| `--tree-methods LIST` | concat、astral、bpp、cf 或 all（默认 concat） |
| `--genetree-model M`、`--genetree-opts "…"` | 基因树的 IQ-TREE 模型（默认 MFP）与其他参数 |
| `--astral PATH`、`--astral-opts "…"` | ASTRAL：ASTER 的 `astral4`/`astral`（自动识别，传 `-t` 线程数），或 ASTRAL-III（`.jar` 用 java 运行；Java 版的 `-t` 是注释级别，不传） |
| `--bpp PATH` | BPP 程序（默认 PATH 中的 `bpp`） |
| `--bpp-mode A01,A00` | 分析类型（默认两者） |
| `--bpp-loci N` | 给 BPP 的位点数（默认全部） |
| `--bpp-burnin`、`--bpp-sampfreq`、`--bpp-nsample` | MCMC 长度（默认 20000、2、50000） |
| `--bpp-runs N` | 独立链数（默认 2） |
| `--bpp-thetaprior`、`--bpp-tauprior` | 先验（默认自动） |
| `--bpp-model`、`--bpp-opts` | 替换模型与其他控制文件行 |
| `--bpp-tree TREE` | 有根二叉物种树（Newick 字符串或文件） |
| `--bpp-rate R`、`--gen-time G` | 换算年代与有效群体大小 |
| `--species-map MAP` | 基因组 → 物种（文件或 `基因组=物种,…`） |

ASTRAL 与一致性因子需要至少 4 个物种（3 个物种的无根树只有一种），BPP 至少 2 个物种。多种比对方法（`--aligner all`）时，每种比对方法都会用所选的全部建树方法，对比报告中按建树方法分别列出各比对方法所得物种树之间的 RF 距离（`trees_rf.tsv`、`trees_rf_astral.tsv`、`trees_rf_bpp.tsv`）。每个结果目录的 `phylo/tree_methods.tsv` 列出各建树方法的树及两两 RF 距离。

需要的程序：`conda install -c bioconda mafft iqtree aster`；BPP 从 https://github.com/bpp/bpp/releases 下载预编译版本（注意 bioconda 中名为 `bpp-*` 的包是 Bio++，不是这里的 BPP）。

注意：BPP 假设位点内无重组、位点间独立；随机抽取的位点在基因组上相距很远，基本满足后者；位点较长时可用较短的 `--locus-len`（如 300–1000 bp）减少位点内重组的影响。BPP 的计算量随位点数和物种数增长，物种较多时可先用 `--bpp-loci` 减少位点数试运行。

## 7. BUSCO：共线性区域中有多少类群核心基因

多基因组比对完成后，用 BUSCO（基因组模式）找出每个基因组中该类群的通用单拷贝直系同源基因（BUSCO 基因），再把它们的位置和两两比对得到的共线性块对照，回答“共线性区域中有这个类群多少核心基因”，并用这些独立的基因证据检验共线性。

```bash
# 比对完成后对每个基因组运行 BUSCO（数据集用名称或已下载数据集的路径）
nucmer --genome-dir genomes/ -t 32 -p syn --busco-lineage embryophyta_odb10

# 已有比对结果：只做 BUSCO 分析并重新出报告
mumsyn busco -o syn -t 32 --busco-lineage /data/busco_downloads/lineages/embryophyta_odb10 --busco-offline

# 已有 BUSCO 结果：不再运行 BUSCO（目录中每个基因组一个 BUSCO 输出目录或 full_table，按基因组命名）
nucmer --genome-dir genomes/ -p syn --busco-results busco_runs/
nucmer --genome-dir genomes/ -p syn --busco-results "A=a/run_embryophyta_odb10/full_table.tsv,B=b/"
```

**做法**

1. BUSCO 每个基因组只运行一次（`busco -i 基因组 -m genome -l 数据集 -o 名称 --out_path syn/busco/runs -c N -f`），多个基因组并行（`--busco-jobs`，默认线程数 / 8），线程平分；相同基因组与数据集的结果会复用（`--busco-force` 强制重跑）；多种比对方法共用同一份 BUSCO 结果。gz 基因组先解压。读 BUSCO v3–v6 的 `full_table.tsv`（按表头识别列）。
2. 每个 BUSCO 基因至少 `--busco-min-overlap`（默认 0.5）的长度落在某个共线性块内才算在块内。
3. 对每一对基因组，两边都是完整单拷贝的 BUSCO 分为四类：
   - **共线**（collinear）：两个拷贝在同一个共线性块内，且 B 中的位置与按该块线性换算的位置相差不超过 max(20 kb, 块长 5%)；
   - **位置不一致**（other location）：两个拷贝都在共线性块内，但不在同一块或位置相差过大（可能是重排、旁系同源或块的错误连接）；
   - **仅一侧在块内**（one side only）；
   - **都在块外**（outside synteny）。
   至少一边多拷贝时，任一对拷贝共线则计为“多拷贝中共线”。
4. 全体统计：在所有基因组中都是完整单拷贝、且在每一对基因组之间都共线的 BUSCO 称为**核心共线性 BUSCO**（`busco/core_syntenic.tsv`）。

**输出**（`syn/busco/`；多种比对方法时每个方法目录各有一份）

| 文件 | 内容 |
|---|---|
| `genomes.tsv` | 每个基因组：数据集、n、S / D / F / M、完整 BUSCO 在共线性块内的数目（任一配对 / 所有配对）、至少与一个 / 所有基因组共线的数目 |
| `pairs.tsv` | 每对基因组：两者均单拷贝的 BUSCO 数、四类各多少、共线比例、多拷贝中共线数、各自完整 BUSCO 在块内的数目 |
| `busco_synteny.tsv` | 每个 BUSCO：在各基因组中的状态和位置、在每对基因组中的类别（C / R / H / O，多拷贝 Dc / Dn，`-` 表示不是两边都完整） |
| `core_syntenic.tsv` | 核心共线性 BUSCO 及其在各基因组中的位置 |
| `基因组.syntenic_busco.bed` | 位于共线性块内的完整 BUSCO（BED，第 5 列为与之共线的基因组数） |
| `runs/`、`tables/`、`busco.json` | BUSCO 原始输出、所用的表、版本与命令 |

报告中新增“BUSCO 核心基因与共线性”一节：每个基因组和每对基因组的表、按类别堆叠的条形图（`plots/busco_synteny.svg`）和共线比例矩阵（3 个以上基因组，`plots/busco_matrix.svg`）。多种比对方法时，对比报告和 `methods.tsv` 增加每种方法每对基因组的“BUSCO 共线 / 共有单拷贝”，可作为评价比对方法的独立指标。

| 参数 | 说明 |
|---|---|
| `--busco-lineage L` | BUSCO 数据集名称（如 `embryophyta_odb10`、`eudicots_odb10`、`vertebrata_odb10`）或已下载数据集的路径 |
| `--busco-results SPEC` | 已有结果：目录，或 `基因组=路径,…`（路径为 `full_table.tsv` 或 BUSCO 输出目录） |
| `--busco PATH` | BUSCO 程序（默认 PATH 中的 `busco`） |
| `--busco-opts "…"` | 其他 BUSCO 参数，如 `--miniprot`、`--augustus` |
| `--busco-download-path DIR`、`--busco-offline` | 数据集目录、离线运行 |
| `--busco-jobs N` | 并行的基因组数（默认 线程数 / 8） |
| `--busco-force` | 重新运行 BUSCO |
| `--busco-min-overlap F` | 基因在块内的最小比例（默认 0.5；`mumsyn plot` 也可改） |

注意：所有基因组必须使用同一数据集，否则比较没有意义（不同时会给出警告）。数据集应选与所研究类群最接近的谱系（如植物 `embryophyta`、双子叶 `eudicots`、禾本科 `poales`）。BUSCO 的计算量较大，大基因组上可能比比对本身更耗时，结果会自动复用。安装：`conda install -c conda-forge -c bioconda busco`。

## 8. 比对方法之间的差异统计（`mumsyn diff`）

用多种比对方法（`--aligner` 多个引擎或 `--chain` 多个共线性模块）时，运行结束后自动比较各方法的结果，回答“不同比对内核的结果差在哪里、差多少、差异是否显著”。也可以对已有结果单独运行：

```bash
nucmer --genome-dir genomes/ -t 32 -p cmp --aligner all --chain all          # 结束时自动比较
mumsyn diff -o cmp --methods minimap2,lastz --diff-samples 200000           # 只比较其中几种方法
```

**比较的层面**

| 层面 | 内容 | 统计方法 |
|---|---|---|
| 抽样位置 | 在每对基因组的两个基因组上各均匀抽取 `--diff-samples` 个位置（默认 50000），所有方法用同一批位置（配对设计）。每个位置记录每种方法是否比上、映射到对方基因组的哪条序列、哪个位置、哪条链，以及所在比对的 identity（经 delta 的插入缺失逐碱基换算） | — |
| 覆盖 | 各方法比上的位置比例；两两之差；Jaccard（两者都比上 / 至少一个比上）；只有某方法比上的比例；方法组合（UpSet 图） | 95% 置信区间与 p 值来自**块自助法**：基因组切成窗口（默认约 300 个、每个至少 50 kb，小基因组至少 20 个），对窗口重抽样（numpy 时 1000 次，否则 200 次），保留相邻位置的相关性；p 值经 Benjamini–Hochberg 校正 |
| 映射一致性 | 两种方法都比上的位置中，映射到同一序列、同一链、相差 ≤ `--diff-tolerance`（默认 10 bp）的比例，及完全相同（0 bp）的比例；每种方法得到多数其他方法支持的比例 | 块自助法置信区间 |
| identity | 两种方法都比上的位置上，所在比对的 identity 之差 | 块自助法置信区间 |
| 共线性块 | 块覆盖的 Jaccard（两侧）、倒位块的 Jaccard、断点一致性 F1（块端点，相距 ≤ `--diff-bp-tolerance`，默认 20 kb） | 按全部块精确计算，不抽样 |
| BUSCO（若有） | 两个基因组都是完整单拷贝的 BUSCO 在不同方法下是否判为“共线”；四个类别的一致率与 Cohen κ | 两两：McNemar 精确检验（BH 校正）；3 种以上方法：Cochran Q 检验 |
| 物种树（若有） | 各方法所建物种树之间的 RF 距离（第 6 节） | — |

**分歧位点**（`diff_loci.tsv`，报告中的“分歧位点”一节）：每个方向列出抽样位置不一致比例最高的窗口（`--diff-loci`，默认 20 个），按各方法在窗口内的比对精确比较，分为：一致、仅部分方法报告（有的方法没有比对，或两端相同但中间的碱基只被部分方法覆盖）、端点不同（同一目标、同一方向，窗口内或目标上的两端相差超过容差）、方向冲突、目标拷贝冲突（主要目标在不同序列上，或相距超过一个窗口）、不可比（某方法只有坐标、没有逐碱基路径）。每行给出各方法的主要目标（序列、区间、方向、覆盖的碱基、另有几处目标）、抽样位置按类别的计数（一致 / 仅部分 / 偏移 / 反向 / 他处），以及指向各方法点图该位置的链接；前 10 个位点附有各方法的小点图，横轴为同一窗口、纵轴为所有方法目标的并集，尺度相同。支持某一结果的方法数只是计数，不是概率：共用种子或链接方式的方法可能犯同样的错误。

另外列出各方向上方法分歧最集中的窗口（`diff_hotspots.tsv`），以及最多 300 个分歧位置的样例及各方法的映射（`diff_examples.tsv`），便于到点图或 delta 中查看原因。

**输出**（`cmp/diff/`）：`report.html`（中文报告：一致性矩阵、UpSet 图、各方法覆盖及置信区间、分歧位点、全部表格）、`diff_pairs.tsv`、`diff_methods.tsv`、`diff_subsets.tsv`、`diff_blocks.tsv`、`diff_busco.tsv`、`diff_loci.tsv`、`loci/`（分歧位点的小点图）、`diff_hotspots.tsv`、`diff_examples.tsv`、`diff.json`。方法对比报告（`cmp/report.html`）中增加“方法间差异”一节和一致性矩阵。

| 参数 | 说明 |
|---|---|
| `--no-diff` | 不做差异统计 |
| `--diff-samples N` | 每对基因组每个基因组的抽样位置数（默认 50000） |
| `--diff-tolerance BP` | 映射一致的容差（默认 10） |
| `--diff-window BP` | 块自助法的窗口（默认自动） |
| `--diff-bootstrap B` | 自助重抽样次数（默认 numpy 1000，否则 200） |
| `--diff-bp-tolerance BP` | 断点一致的容差（默认 20000） |
| `--diff-seed N` | 随机种子（默认 1，结果可重复） |
| `--diff-delta filtered\|raw` | 比较 delta-filter 之后（默认）或原始的比对 |
| `--diff-loci N` | 每对每个方向列出的分歧位点数（默认 20） |
| `mumsyn diff --methods A,B,…` | 只比较部分方法 |

说明：抽样位置的统计量是对全基因组的估计，抽样误差与相关性都体现在块自助法区间中；相邻位置高度相关，所以没有把每个位置当作独立样本做检验（那样 p 值会严重偏小）。BUSCO 基因分布在全基因组，作为近似独立的单位做配对检验。差异显著不代表哪种方法更“正确”，需要结合 BUSCO 共线比例、断点和分歧区域的具体比对来判断。

## 9. 独有序列：新基因与重复序列（`mumsyn unique`）

根据多基因组两两比对（共线性）结果，找出每个基因组独有的序列、独有的新基因和独有的重复序列：

```bash
nucmer --genome-dir genomes/ -t 32 -p pan --gff annot/ --repeats rm/         # 比对后自动分析
nucmer --genome-dir genomes/ -t 32 -p pan --unique                           # 没有注释：只分析序列与从头重复家族
mumsyn unique -o pan --gff annot/ --repeats rm/ -t 32                        # 对已有结果补做（不重新比对）
```

`--gff` 与 `--repeats` 可以是目录（文件名与基因组同名：`A.gff3`、`A.gtf`、`A.out`、`A.bed`，可压缩），也可以是 `A=a.gff3,B=b.gff3`。注释的序列名必须与基因组 FASTA 一致。

**1. 序列组成**。每个基因组的每个碱基（不含 ≥ 10 个 N 的缺口）按与其他基因组的比对分为：

| 类别 | 含义 |
|---|---|
| core | 与所有其他基因组都有直系比对（delta-filter 之后的比对） |
| dispensable | 只与部分基因组有直系比对 |
| private, similar sequence elsewhere | 与任何基因组都没有直系比对，但在其他基因组中有相似序列（转座子、重复、复制产生的拷贝） |
| novel | 在任何其他基因组中都没有相似序列 |

比对内部 ≥ 10 bp 的插入缺失不算比上（minimap2 等引擎会用长 gap 跨过插入序列，只看比对区间会漏掉插入）。两两比对常常漏掉重复序列拷贝（例如 mummer 默认只用在参考中唯一的锚点），所以没有直系比对的区段（≥ 100 bp）会再用 nucmer 的 minimap2 引擎（保留高频 minimizer：`-f 5000`）到每个其他基因组中搜索一次相似序列，搜到的才算 private、搜不到的是 novel。独有区段（≥ `--unique-min-len`，默认 500 bp）写入 `unique/基因组.private.bed`，最后一列是其中 novel 的比例。

**2. 独有基因**（需要 `--gff`，GFF3 或 GTF）。每个基因取 CDS 最长的转录本，按 CDS（非编码基因按外显子）被比对覆盖的比例，判断它在每个其他基因组中的状态：

| 状态 | 含义 |
|---|---|
| O | 共线位置有同源序列（直系比对覆盖 ≥ 50%，且位于共线性块内），对方在那里注释了基因 |
| U | 共线位置有同源序列，但对方在那里没有注释基因 |
| S | 共线位置有同源序列，对方没有提供注释 |
| N | 有同源序列（任何比对或上面的相似序列搜索覆盖 ≥ 50%），但不在共线位置 |
| P | 只有部分同源序列（20%–50%） |
| H | 没有同源 DNA 序列，但 miniprot 在对方基因组中找到同源蛋白（蛋白覆盖 ≥ 50%、正得分位点 ≥ 40%） |
| A | 没有同源序列 |

再归为：**core**（都有同源序列，至少一个在共线位置）、**non-syntenic copy**（同源序列都不在共线位置：转座或复制的拷贝）、**dispensable**（部分基因组中缺失）、**de novo candidate**（其他基因组的共线位置有同源序列但都没有注释基因：从头起源的候选，也可能只是注释差异）、**specific, protein homolog elsewhere**（只有蛋白水平的同源基因：高度分化）、**genome-specific**（DNA 与蛋白水平都没有同源：独有的新基因）。miniprot 不在 PATH 中（或 `--no-protein-check`）时不做蛋白水平确认，报告中会注明，genome-specific 中可能混有高度分化的同源基因。miniprot 的索引与结果缓存在 `unique_cache/`，多种比对方法共用。

**3. 独有重复序列**。重复注释（`--repeats`：RepeatMasker `.out`、RepeatMasker / EDTA 的 GFF3、BED）中的每个拷贝按位于独有区段的比例判断是否为该基因组特有的插入（≥ 80%），每个家族在每个基因组中统计拷贝数和独有拷贝数：只在一个基因组中有（≥ 3 个拷贝）= **只在该基因组中**；拷贝数多于其他基因组，且独有拷贝 ≥ 3 个或拷贝数 ≥ 其他基因组最多者的 2 倍 = **扩张**；独有拷贝 ≥ 3 个但拷贝数不多于其他基因组 = **有独有插入**。没有重复注释时，软屏蔽（小写）的基因组用小写区段统计重复序列的量（`--repeats softmask` 强制使用）。

另外，不依赖注释，在 novel 序列内部做自比对（nucmer 的 minimap2 引擎，`-N 100 -p 0.05 -f 5000`），相互比对上（≥ 100 bp、identity ≥ 80%）的拷贝用并查集归为家族，≥ 3 个拷贝的家族作为**从头发现的独有重复家族**，再用 `nucmer --maxmatch` 统计代表序列在其他基因组中的拷贝数（覆盖代表序列 ≥ 50%）确认是否独有；有注释时列出拷贝最多对应的注释家族。

**输出**（`pan/unique/`，多种方法时在每个方法的目录中）：`composition.tsv`、`基因组.private.bed`、`genes.tsv`（每个基因的类别、在每个基因组中的状态与覆盖、与重复的重叠、miniprot 命中）、`gene_pav.tsv`（存在/缺失矩阵）、`gene_classes.tsv`、`基因组.specific_genes.gff3` / `.faa`（独有基因、只有蛋白同源的基因、de novo 候选）、`repeat_families.tsv`、`基因组.repeat_copies.tsv`、`基因组.denovo_repeats.tsv` / `.fa` / `.bed`、`unique.json`；图：`plots/unique_composition.svg`（序列组成）、`unique_genes.svg`（基因类别）、`unique_map.svg`（独有区段与独有基因在染色体上的位置）、`unique_repeats.svg`（独有或扩张的重复家族在各基因组中的拷贝数）。报告中增加“独有序列：新基因与重复序列”一节。之后运行 `mumsyn plot` 会沿用保存的注释设置（`--no-unique` 跳过）。

| 参数 | 说明 |
|---|---|
| `--unique` | 只做序列组成与从头重复家族（给出 `--gff` 或 `--repeats` 时自动进行） |
| `--gff DIR\|A=a.gff3,...` | 基因注释（GFF3 / GTF） |
| `--repeats DIR\|A=a.out,...\|softmask` | 重复注释，或使用软屏蔽 |
| `--miniprot PATH` | miniprot 程序（默认 PATH 中的 miniprot） |
| `--no-protein-check` | 不用 miniprot 确认缺失的基因 |
| `--no-denovo-repeats` | 不做从头重复家族 |
| `--plot-opts "--unique-min-len 1000 ..."` | 其他参数（见 `mumsyn unique --help`）：`--unique-min-len`（500）、`--gene-present-cov`（0.5）、`--gene-absent-cov`（0.2）、`--homology-min-cov`（0.5）、`--homology-min-pos`（0.4）、`--miniprot-opts`、`--repeat-private-frac`（0.8）、`--repeat-min-copies`（3）、`--repeat-fold`（2）、`--denovo-max-bp`（1e8）、`--denovo-min-len`（100）、`--denovo-min-idy`（80） |

说明：结果的可靠性取决于组装和注释的质量。组装缺失（不在 N 缺口中的漏组装）会让其他基因组的序列显得“独有”；注释标准不同（不同流程、不同证据）会产生大量“de novo 候选”，比较时最好使用同一流程注释的基因组。与重复序列大量重叠的独有基因可能是转座子基因。

## 10. 点图（`mumsyn dotplot`、`nucmer --dotplot`）

任意两个基因组之间的点图（dot plot）：横轴一个基因组，纵轴另一个，每条比对画成一条线段，共线为正斜率，倒位为负斜率。图中直接体现 identity：

- **颜色**：蓝色系为正向、橙色系为反向（按画出来的斜率），颜色越深 identity 越高；颜色范围取 identity 的 5%–99% 分位，图例标出范围；
- **局部 identity**：能读到两个基因组的 FASTA（delta 文件头中的路径，或多基因组结果中的基因组）时，从序列计算每条比对在窗口中的 identity（错配与插入缺失碱基 / 比对列数，窗口约为点图 3 个像素，`--dot-window` 可改），线段按窗口着色，插入缺失和高变区一目了然；
- **identity 面板**：点图下方，横轴与点图共用，画出每个窗口（或每条比对）的 identity，虚线为中位数，低于面板下限的窗口画在底边并注明个数；右侧为 identity 分布（比对碱基数）；
- **表头**：比对数、两个基因组被比对覆盖的长度与比例、比对 identity 的平均值与中位数；
- **鼠标悬停**：每条比对的两端坐标、方向、长度和 identity（最长的 2000 条），每对染色体的比对数、长度和 identity；坐标轴旁可画出 `mumsyn unique` 的独有区段。

输出 SVG，有 rsvg-convert 或 cairosvg 时同时输出 PNG（2 倍分辨率）与 PDF；另外输出一个**交互式 HTML**（见下）。

**交互式 HTML 点图**（`PREFIX.dotplot.html`、多基因组结果中的 `plots/dotplot_A__B.html`，报告中每张点图旁有“交互式 HTML”链接）：单个文件，数据与程序都在其中，不需要联网或安装任何东西，浏览器直接打开。

- 放大缩小：工具栏的“框选放大 / 框选区域 / 平移”决定在图中拖动的作用（按键 Z / S / P）；“放大”“缩小”按钮和滚轮缩放，“缩放”选择两个轴、只横轴或只纵轴（滚轮时也可按住 Shift 只缩放横轴、Alt 只缩放纵轴，在 identity 面板上只缩放横轴）；Shift+拖动或右键拖动平移；双击缩小；点击坐标轴上的序列名放大到该序列；在“横轴 / 纵轴”中输入序列或区域（`chr1:2.5M-4M`，多个用空格分开）后“前往”；“后退”回到上一个视图，“重置”回到全基因组；按键 0、Backspace、方向键、+ / -。放大后坐标轴显示位置刻度，状态栏显示当前视图的坐标范围，右上角显示全图和当前视图的位置，在全图中点击或拖动可移动视图。
- 框选区域：用“框选区域”拖出一个区域，右侧面板列出它在两个基因组中的坐标（跨多条序列时分段列出，反向显示的序列注明）、区域内的比对（数目、横轴上的总长、平均 identity，以及最长的 100 个比对的坐标、方向、长度、identity，点击一行查看该比对）；可以放大到区域、复制坐标、导出区域内全部比对的表（TSV，含比对在区域内的部分和完整比对的坐标）。
- 点击比对：面板显示两端在两个基因组中的坐标、方向、长度和 identity，可以放大到这个比对、复制坐标。
- 提取序列：区域的“区域序列”（两个基因组在区域中的序列，按图中的方向）和“比对上的部分”（区域内每个比对在两个基因组中的一对序列，反向的比对可取纵轴的反向互补，使两段方向一致）；比对的“两段序列”。结果以 FASTA 显示（前 200 kB），可下载完整的 FASTA 或复制；序列头为 `基因组|序列:起-止(+/-)`，比对还注明 identity 和方向。一次最多 200 Mb。
- 碱基比对：点击比对后“碱基比对”，在浏览器中做带状比对（仿射空位罚分，两端空位不罚分），逐行显示两条序列、相同（|）、错配（.，着色）和空位，以及相同、错配、空位数和 identity，可下载为文本；最多 10 kb：更长的比对放大后显示它在当前视图中的部分。
- 序列从哪里来：页面本身只包含比对的坐标，不包含序列，但记录了比对时使用的 FASTA 文件。由 GenoAstra 图形界面打开（任务结果中的链接）时，界面自动读取这些文件（只限这个任务用到的文件；第一次读取一个基因组时建立索引，保存在 `~/.genoastra-gui/fai`，gzip 文件解压一次）；直接打开 HTML 文件时，点工具栏的“序列…”选择两个 FASTA 文件（可以是 .gz），文件只在浏览器中读取，不会上传（建立索引时读一遍文件；gzip 文件解压后保存在内存中）。
- 信息：与静态图相同的 identity 颜色、局部 identity 面板、独有区段与共线性块（可开关）；鼠标悬停在比对上显示两端坐标、方向、长度、比对 identity 和所在窗口的 identity；可按最短比对长度、最低 identity 过滤，切换按 identity 或方向着色，调整线宽。
- 导出当前视图：**导出 PDF** 在浏览器中直接生成矢量 PDF（线条与文字都是矢量，任意放大都清晰，适合投稿；图中文字为英文 Helvetica，非拉丁字符显示为 ?），**SVG** 为矢量 SVG，**PNG ×4** 为 4 倍分辨率位图。导出的图与屏幕上的视图一致（标题、identity 图例、坐标轴、identity 面板都在其中）。
- 视图中的比对数：状态栏显示“视图内 N 个比对”，有过滤时加“筛选后 M”，没有全部画出时加“绘制 K”；导出的图在表头注明同样的数字。没有逐碱基路径的比对（只有坐标的导入、没有 cg:Z 的 PAF、BLAST 表）位置是估计的，画成虚线，图例中注明。
- 很大的比对集：HTML 中最多保留 30 万条比对（多于此数时，把全图分成 64 × 64 格，每格的正向和反向比对各按长度轮流选取，密集的正向区域中的反向比对也能保留）和 80 万个窗口。由 GenoAstra 图形界面打开时，放大后页面向界面读取当前视图中的全部比对（从生成这张图的 delta 文件，按与全图相同的规则过滤；视图中超过 30 万条时同样按格选取），状态栏中的数字是整个文件中的；直接打开 HTML 文件时只能显示页面中保留的比对，状态栏注明“页面含 K / N 个”。`--dot-html none` 不输出 HTML。
- 会话：“保存会话”把当前视图、过滤条件、线宽、颜色、选中的比对或区域，以及比对文件（路径与 sha256）、两个轴的序列存为 JSON；“载入会话”恢复这些设置。`mumsyn dotplot --session 文件.json` 按会话画出同一视图的 SVG / PNG / PDF（比对文件在会话旁边、页面旁边，或在命令行上给出），并检查画出的比对与页面中的是否相同（比对编号的 CRC32）。GenoAstra 查看器中保存的会话与此相同。

```bash
# 两个基因组：比对后直接画（mummer 或 minimap2 / winnowmap2 / lastz 引擎都可以）
nucmer -t 16 -p A_vs_B --dotplot A.fa B.fa                               # A_vs_B.delta, A_vs_B.dotplot.svg/png/pdf/html
nucmer --aligner minimap2 -t 16 -p A_vs_B --dotplot \
       --dotplot-opts "--dot-min-len 2000 --ref-region chr1" A.fa B.fa

# 已有的比对文件：nucmer / delta-filter 的 delta，minimap2 等的 PAF
mumsyn dotplot A_vs_B.delta                                              # A_vs_B.dotplot.svg ...
mumsyn dotplot A_vs_B.delta --delta-filter "-1 -l 10000" --dot-window 5000      # 5 kb 窗口的局部 identity
mumsyn dotplot asm.paf --ref-name ref --qry-name contigs --dot-layout auto   # 草图组装：contig 按参考排序、定向
mumsyn dotplot A_vs_B.delta --ref-region chr3:10M-15M --qry-region chr3   # 放大到区域，坐标轴显示位置刻度

# 多基因组结果：每对都已自动画好（plots/dotplot_A__B.*，3–12 个基因组时另有 dotplot_grid.*），也可以重画
mumsyn dotplot -o pan --pairs B:A,C:A --dot-blocks                     # 指定对（A:B 中 A 为横轴）
mumsyn dotplot -o pan --grid -p pan/plots/all                            # 所有基因组两两点图的网格

# 页面中保存的会话：同一视图、过滤和颜色，画成 SVG / PNG / PDF
mumsyn dotplot --session A_vs_B.dotplot.session.json -p fig2b
mumsyn dotplot --session viewer.session.json asm.paf -p fig2c          # 查看器的会话：给出比对文件
```

| 参数 | 说明 |
|---|---|
| `--dot-color identity\|strand` | identity（默认：蓝/橙色系表示方向，深浅表示 identity）或只按方向用两种颜色 |
| `--dot-identity auto\|local\|alignment`、`--dot-window BP` | 局部 identity（窗口，需要 FASTA）、每条比对一个值；auto（默认）在两个基因组显示的总长 ≤ 500 Mb 且能读到 FASTA 时用窗口。窗口大小默认约 3 个像素 |
| `--dot-panel identity\|none` | 点图下方的 identity 面板与分布（默认画） |
| `--dot-hover N` | 静态 SVG 中最长的 N 条比对带悬停信息（默认 2000，0 不加） |
| `--dot-html auto\|none` | 同时输出交互式 HTML（默认输出） |
| `--dot-min-len N`、`--dot-min-idy P` | 只画长度 ≥ N bp、identity ≥ P% 的比对 |
| `--ref-region`、`--qry-region` | 横轴、纵轴显示的序列或区域，按给出的顺序：`chr1,chr2:1-5000000,chr3:2.5M-4M,chr4:8M-`；只给一个轴时，另一个轴只保留在这些区域中有比对的序列。序列不多（≤ 4 条）时坐标轴显示位置刻度 |
| `--dot-layout auto` | 按与横轴基因组的比对给纵轴的序列排序（比对中点的加权中位数），多数比对反向的序列反向显示（名称后加 `(-)`），适合 contig / scaffold 级组装 |
| `--dot-alignments filtered\|raw` | 多基因组结果：画 delta-filter 之后的比对（默认）或全部比对（可以看到重复、旁系同源） |
| `--dot-blocks` | 用虚线框标出共线性块 |
| `--dot-tracks auto\|none` | 有 `mumsyn unique` 结果时，在坐标轴旁画出独有区段（深灰：novel；浅灰：在其他基因组中有相似序列） |
| `--dot-size`、`--dot-line`、`--dot-aspect` | 图的大小、线宽、坐标轴按基因组长度成比例 |
| `--delta-filter "OPTS"` | delta 文件：先用 delta-filter 过滤（如 `-1 -l 10000`：一对一、≥ 10 kb） |
| `--sort-seqs name\|length\|file`、`--max-seqs N` | 比对文件：序列顺序（默认按名称自然排序 chr1, chr2, …, chr10），每个轴最多显示的序列数（最长的 N 条，默认 500） |
| `--pairs A:B,...`、`--method M`、`--grid` | 多基因组结果：要画的对、多方法结果中的某一种方法、所有基因组的网格图 |
| `--title`、`--formats svg,png,pdf`、`-p PREFIX` | 标题、输出格式、输出前缀 |
| `--session JSON` | 画出交互式页面或查看器保存的会话（同一比对文件、序列、视图、过滤、线宽和颜色），并与页面画出的比对核对 |

多基因组模式（`nucmer --multi` / `mumsyn run`）中，这些 `--dot-*` 选项可以直接给 `mumsyn run`，或用 `nucmer --dotplot-opts "..."`（也可以放在 `--plot-opts` 中）传入；`--dot-grid none` 不画网格图。

## 11. 导入比对文件（`mumsyn import`）

已经用其他程序比对过的基因组，不必重新比对：`mumsyn import` 读入比对文件，直接得到与 `mumsyn run` 相同的结果目录（共线性块、共线性图、两两点图与交互式 HTML、覆盖度矩阵、汇总表、报告、JCVI 文件）。

```bash
mumsyn import -o syn A_vs_B.delta                                   # nucmer 的 delta：基因组名称和 FASTA 取自文件头
mumsyn import -o syn A:B=asm.paf                                    # 名称写在文件前面：REF:QRY=文件（REF 为参考 / target）
mumsyn import -o syn A_vs_B.paf B_vs_C.sam C_vs_D.bam --genome B=B.fa   # 多个文件：多个基因组的共线性图
mumsyn import -o syn cactus.maf --order hg38,panTro6,gorGor6        # MAF（基因组.序列 命名）：每行与第一行配对
mumsyn import --inspect A_vs_B.paf                                  # 只查看文件内容（JSON）
```

| 格式 | 来源（例） | 参考 / 查询 | 碱基级比对 | 序列长度 |
|---|---|---|---|---|
| delta | nucmer、promer、delta-filter | 文件头两个 FASTA | 有 | 文件中 |
| PAF | minimap2、wfmash | target / query | 有 cg:Z 时（minimap2 -c） | 文件中 |
| SAM / BAM | minimap2 -a 等 | RNAME / 读段 | CIGAR（BAM 的长 CIGAR 在 CG 标签中也可以） | @SQ 与 CIGAR（含切除部分） |
| MAF | LAST、lastz、multiz、Cactus | 每个块的第一行 / 其余各行 | 有（带空位的行） | srcSize |
| BLAST 表格 | blastn -outfmt 6 / 7 | subject / query | 没有 | 由 FASTA 给出，否则按坐标估计 |

- 基因组名称：`REF:QRY=文件` 指定；否则取自 delta 文件头中的 FASTA 文件名、MAF 中的“基因组.序列”名称（一个块有两行以上时），或文件名（`A_vs_B.paf`、`A__B.sam`、`A-to-B.bam`）。相同的名称表示同一个基因组，多个文件拼成多基因组的共线性图（`--order` 指定从上到下的顺序，默认按文件中出现的顺序）。
- `--genome 名称=FASTA`（或 `.fai`）：共线性图中显示该基因组的全部序列（包括没有比对上的），点图计算局部 identity、交互式点图可以提取序列，并且可以接着运行 `mumsyn unique`、`mumsyn busco`、`mumsyn tree`（这三项需要所有基因组的 FASTA 文件）。没有 FASTA 文件时只显示比对文件中出现的序列。FASTA 中缺少比对文件里的序列时报错（多半选错了文件）。
- 比对先按 `--filter`（默认 `1`，一对一，与 `mumsyn run` 相同；`none` 保留全部）、`--min-identity`、`--min-aln-len` 用 delta-filter 过滤。
- 没有碱基级比对的文件（没有 cg:Z 的 PAF、BLAST 表格）只有坐标：共线性块、共线性图和点图不受影响，点图用整个比对的 identity，报告中注明；物种树位点、方法差异和特有序列中比对内部的位置为近似值。
- identity：delta 的错误数，PAF / SAM / BAM 的 NM 标签（没有时由 CIGAR 或 PAF 第 10、11 列计算），MAF 由两行逐列计算，BLAST 取 pident。
- 结果目录与 `mumsyn run` 相同：`mumsyn plot`（换顺序、换参数重画）、`mumsyn dotplot -o` 都可以使用。
- `mumsyn dotplot` 也直接接受这些格式的文件（每个文件一对基因组）。
- 图形界面的“导入比对文件”页面运行的就是 `mumsyn import`。

## 12. 共线性区域的序列（`mumsyn extract`）

在共线性图中发现一段有意思的区域（例如一个倒位、一段易位、一个只在部分基因组中保留的区块）时，`mumsyn extract` 找出它在其他基因组中的对应区域，并把这些区域的序列一起提取出来，用于后续的基因注释比较、多序列比对或引物设计。适用于 `mumsyn run`、`nucmer --multi`、`mumsyn import` 的结果目录。

```bash
mumsyn extract -o syn --region A:Chr1:1.2M-1.5M                    # 一个区域：列出各基因组中的对应区域
mumsyn extract -o syn --block A:B:12                               # 第 12 个共线性区块（pairs/A__B.blocks.tsv 的第 12 行）
mumsyn extract -o syn --region A:Chr1:1200000-1500000 --fasta region.fa --flank 2000
mumsyn extract -o syn --region A:Chr3 --json                       # 整条序列；JSON 输出
mumsyn extract -o imported --region A:Chr1:1M-2M --fasta r.fa --genome B=B.fa   # 导入的结果中没有 FASTA 的基因组
```

- **对应区域**：区域与每对基因组的一对一比对（`.filter.delta`）的重叠部分，经比对中的插入缺失逐个换算到另一个基因组，按（序列，方向）归组，相距超过 max(20 kb, 区域长度的一半) 时分成不同的组。比对碱基最多的一组是主要对应区域；其他组的比对碱基达到主要区域的 `--min-frac`（默认 0.1）时也列出（例如区域跨过易位断点时，另一部分所在的序列）。
- **方向**：相对于所选区域，`-` 表示在另一条链上（倒位）。`--fasta` 默认把另一条链上的区域取反向互补，使所有序列与所选区域方向一致；`--no-orient` 保持基因组中的原样。
- **经过第三个基因组**：只比对了相邻基因组（`--pairs adjacent`）或导入的比对文件只有 A–C、B–C 时，B 中的对应区域从 C 的对应区域继续换算，表中 `via` 列为 C。每个基因组取比对碱基最多的那条路径。
- **共线性区块**：`--block A:B:K` 两侧都是所选区域（区块的坐标与 blocks.tsv 相同），其他基因组从两侧中比对较多的一侧换算。
- 表格的列：基因组、序列、起点、终点、长度、方向、角色（source 所选、main 主要、other 其他）、比对覆盖（对应区域中比对上的碱基占所选区域的百分比）、identity、via、precision、status、flanks。`--fasta` 的序列名为 `基因组|序列:起点-终点(方向) 角色 coverage=… identity=…`，`--flank` 加在两侧，`--all-hits` 也写出其他对应区域；多种比对方法的结果用 `--method` 选择。
- **可信程度**（后三列）：precision 为 exact（比对有逐碱基路径）或 approximate（导入的比对只有坐标，区域内的位置按比例估计；经过第三个基因组时沿路径传递）；status 为 unique（只有一处对应区域）、split（还有比对碱基较少的其他对应区域，例如跨过断点）、ambiguous（另一处对应区域的比对碱基达到主要区域的 90%，两处难以区分，常见于片段重复）；flanks 为两侧锚定：在区域左右各取 max(10 kb, min(50 kb, 区域长度)) 的侧翼，侧翼至少 20% 比上、且只有一个明显最佳位置（比第二位多一倍）时为锚点，对应区域的两侧都与锚点相邻为 both，只有一侧为 left / right，没有为 none。没有对应区域时为 `-  unmapped  -`。
- **全部比对**：默认使用一对一过滤后的比对（`.filter.delta`），片段重复的其他拷贝已被过滤掉；`--all-alignments` 改用过滤前的比对，重复区段会列出所有拷贝，status 相应为 ambiguous 或 split。

### 12.1 批量提取（`--regions`）

给出一个物种（基因组）上的很多个区间，一次得到每个区间在所有其他基因组中的对应序列：

```bash
mumsyn extract -o syn --regions genes.bed --source A                     # BED：每个区间一个 FASTA 文件
mumsyn extract -o syn --regions A.gff3 --source A --feature gene --aligned   # GFF3 中的基因，同时生成比对
mumsyn extract -o syn --regions loci.txt --aligned --genome-ids --dest loci  # 每行 A:Chr1:1.2M-1.3M 名称
mumsyn extract -o syn --region A:Chr1:1M-1.2M --region A:Chr5:300k-420k --aligned   # 几个区间直接写在命令行
```

- **区间列表**（`--regions FILE`，可以是 .gz）：每行一个。`基因组:序列:起点-终点 名称`、`序列:起点-终点 名称`（基因组由 `--source` 给出；从 1 开始，包含两端，可以写成 2.5M、300k，名称可以省略）；BED（`序列 起点 终点 [名称 [分值 [链]]]`，起点从 0 开始）；GFF3 / GTF（`--feature` 的类型，默认 gene，逗号分隔多个类型，all 为全部；名称取 ID、Name、gene_id …）；也可以直接用 `mumsyn extract` 输出的 FASTA 序列名。`#` 开头的行、track / browser 行和表头行被跳过。链为 `-` 的区间（BED 第 6 列、GFF 第 7 列、`起点-终点(-)`），区间和全部对应序列都取该区间的方向。有错误的行报告行号和这个基因组的序列名称，不会只提取一部分。
- **输出**（`--dest DIR`，默认 `结果目录/extracted/列表文件名`，已存在时加 `_2`）：
  - `fasta/名称.fa`：每个区间一个文件，第一条是区间本身，然后按基因组的顺序是各基因组的主要对应区域（`--all-hits` 加上其他对应区域）；序列名同 `--fasta`，再加上 `region=名称`。文件名只保留字母、数字和 `_ . -`，同名时加 `_2`（不区分大小写）。
  - `aligned/名称.fa`（`--aligned`）：对应区域与区间的比对。各列直接取自结果中的两两比对（`.filter.delta`），不重新比对：区间的每个碱基一列，与之比对的碱基放在同一列，没有比对的为 `-`；某个基因组在两个比对碱基之间多出的碱基作为插入的列放在区间的碱基之后，所有基因组共用这些列（取最长的插入，其他行补 `-`）。经过第三个基因组的对应区域逐碱基换算（A→C 的比对接上 C→B 的比对）。各行的名称为基因组名（其他对应区域为 `B_2`），描述中是这一行所用的位置和比对上的比例 `aligned=…%`。
  - `by_genome/基因组.fa`（`--by-genome`）：每个基因组一个文件，包含它在所有区间中的序列。
  - `regions.tsv`：每个区间在每个基因组中的对应区域（与单个区间的表格相同的列，加上区间名和 FASTA 序列名），没有对应区域的基因组记为 `none`。
- **选项**：`--min-coverage 百分比`（覆盖区间少于这个比例的对应区域不提取；经过它换算的基因组也随之去掉）、`--flank`、`--no-orient`、`--all-hits`、`--min-frac` 与单个区间相同；`--genome-ids` 使序列名就是基因组名（`>A`、`>B`，坐标写在描述中），各区间的文件可以直接交给 MAFFT、IQ-TREE 或串联；`--json` 输出汇总。
- 每个基因组的 FASTA 文件在每批区间中只读一遍（很多区间时按约 200 Mb 一批读取）；屏幕上显示进度，结束时报告每个基因组中有多少区间没有对应区域。
- 图形界面「共线性区域」页面下方的「批量提取」运行的是同一套程序（README_GUI.md）。

### 12.2 BLAST（`mumsyn blast`）

把 DNA 或 RNA 序列用 NCBI BLAST+ 的 blastn 比对到一个结果中的基因组上（需要 `blastn` 和 `makeblastdb`；安装程序会安装 `ncbi-blast+`，macOS 上是 Homebrew 的 `blast`）：

```bash
mumsyn blast -o syn --query genes.fa                         # 所有基因组，megablast，E ≤ 1e-5
mumsyn blast -o syn --query mrna.fa --task dc-megablast --genomes B,C --min-identity 80
mumsyn blast -o imported --query q.fa --genome A=A.fa        # 导入的结果中没有 FASTA 的基因组
```

- **查询序列**（`--query FILE`，`-` 为标准输入）：FASTA（多条）或者一条裸序列；RNA 的 U 按 T 比对，GenBank 格式的行号和空格去掉，IUPAC 简并碱基保留；蛋白质序列和其他字符报错。
- **数据库**：每个基因组一个，第一次搜索时由 makeblastdb 建立在 `结果目录/blastdb/基因组名`，以后直接使用；FASTA 文件（大小、修改时间）改变时重建。FASTA 通过标准输入交给 makeblastdb（gzip、CR LF、路径中有空格都没有问题）。
- **blastn**：`--task`（megablast 默认、dc-megablast、blastn、blastn-short）、`--evalue`（默认 1e-5）、`--min-identity`（-perc_identity）、`--word-size`、`--no-dust`、`--max-hsps`（每条序列和基因组序列最多的 HSP，默认 200）、`-t` 线程。
- **命中位置**：一条查询序列在一个基因组中，同一条序列、同一条链上相距不超过 `--locus-gap`（默认 50 kb）的 HSP 合成一个位置（转录本的外显子、被插入打断的比对），给出位置、覆盖查询序列的比例（重叠只算一次）、按长度加权的 identity、最小的 E 值和得分之和；每个基因组保留得分最高的 `--max-hits` 个（默认 50）。
- **输出**（`--dest`，默认 `结果目录/blast/查询文件名`，已存在时加 `_2`）：`loci.tsv`、`hits.tsv`（每个 HSP 一行，含所属位置）、`hits.json`（全部内容，含带空位的比对序列，供图形界面使用）、`query.fa`、`raw/基因组.tsv`（blastn `-outfmt 6` 的原始表格）、`summary.json`。
- E 值按每个基因组的大小分别计算（每个基因组是一个单独的数据库）。

## 13. 图形界面（`mumsyn-gui`）

```bash
bash gui/install.sh                 # macOS / Linux：编译安装到 ~/genoastra，创建启动快捷方式
gui\windows\install.bat             # Windows 11：安装 WSL2 + Ubuntu（如需要），在其中编译安装，创建桌面快捷方式
~/genoastra/bin/mumsyn-gui           # 启动：在浏览器中打开界面
```

界面是本机上的网页服务（只监听 127.0.0.1，需要启动时生成的访问令牌），用 Python 标准库实现，不需要安装其他软件包。主要页面：

- **两两比对**：参考基因组（横轴）和查询基因组（纵轴）组成点图的坐标框架，选择文件后按序列长度画出染色体位置；比对引擎（这个版本没有的引擎显示为不可选，并说明原因）、预设、MUMmer 参数、线程、GPU、一对一过滤、点图选项。依次运行 nucmer、delta-filter -1、show-coords、mumsyn dotplot。
- **多基因组比对**：多选文件或导入文件夹、拖入文件；每个基因组画成按长度缩放的染色体条，可改名、排序；多个引擎、比对组合、过滤、物种树、BUSCO、特有序列。运行 `nucmer --multi`。
- **任务**：后台依次运行；每一步的状态、实时日志、运行的命令；结果预览和报告、交互式点图、PDF 的链接；取消、再次运行、删除记录、打开结果文件夹。
- **共线性区域**：完成的比对（两两、多基因组、导入）画成可操作的共线性图：单击一个区块，或者在染色体上拖动选择一段（也可以输入坐标、从区块列表中选择），界面用 `mumsyn extract` 的方法找到其他基因组中的对应区域并在图中标出；可以放大到所选区域（显示其中的每个比对，另一条链上的区域反向显示）、在交互式点图中打开这些区域，勾选后提取序列（两侧延伸、反向互补）到结果文件夹的 `extracted/` 并下载；「批量提取」粘贴或读取 BED / GFF3 / GTF 中的多个区间，一次提取全部基因组中的对应序列和比对（第 12.1 节）。
- **BLAST**：把 DNA 或 RNA 序列用 blastn 比对到一个结果中的基因组上，查看命中位置、HSP 的碱基比对，再在共线性图中查看或送到批量提取（第 12.2 节）。
- **环境**：版本、系统、比对引擎、GPU、其他程序（MAFFT、IQ-TREE、ASTRAL、BPP、BUSCO、miniprot）是否找到；结果文件夹和其他程序所在文件夹的设置。

`nucmer --features` 列出这个版本包含的比对引擎和 GPU 支持。Windows 上比对引擎在 WSL2 中运行，Windows 文件夹中的基因组可以直接选择（界面中显示为 `C:\…`）；macOS 上直接编译，Apple 芯片的 Mac 可用 `--rosetta` 安装包含 minimap2 / Winnowmap2 的 x86-64 版本。使用说明见 **README_GUI.md**。

## 14. 测试

```bash
gpu_tests/lastz_mumsyn_selftest.sh <构建目录> [线程数]
```

包括：`lastz-mt` 与单进程 LASTZ 在 17 种输出格式和多组参数下逐字节比较；`nucmer --aligner lastz` 不同线程数结果一致、PAF 与 LASTZ 一致、delta 的坐标和错误数与 LASTZ 一致、MUMmer 下游工具可读；`mumsyn` 对 3 个模拟基因组（含倒位、相互易位、断裂、融合）的完整流程，检查共线性块恢复了模拟的重排；`nucmer --multi` / `--genome-dir`（含 .gz 基因组、命名、作图参数、nucmer 参数传递）；`--aligner all --chain all` 的 7 种比对方法与对比报告；物种树（5 个按 ((A,B),(C,D),E) 模拟演化的基因组，检查拓扑被正确恢复、倒位区的位点按反向互补提取；需要 PATH 中有 mafft 和 iqtree，否则跳过）；ASTRAL、gCF/sCF 与 BPP（A01 + A00，两条链）在同一数据上恢复相同拓扑、BPP 各链一致、输出文件齐全（需要 PATH 中有相应程序，否则跳过）。BUSCO：分类规则的单元测试（`gpu_tests/busco_categories_test.py`，不需要 BUSCO，覆盖四类、多拷贝、部分重叠、BUSCO 4/5 两种表格格式）；PATH 中有 BUSCO 并设置 `BUSCO_LINEAGE=数据集` 时，再对模拟基因组运行 BUSCO，检查命令行、输出格式和 `--busco-results` 复用结果得到相同的表（模拟基因组中没有真实的 BUSCO 基因，共线比例要在真实基因组上检验）。方法差异：统计函数与已知数值核对（McNemar、卡方尾概率、Cochran Q、Wilson 区间、BH、κ、块自助法、经插入缺失的位置换算），以及一个构造的两方法结果（已知覆盖 80%、映射一致 50%、断点数）；第 5 部分 7 种方法的结果在运行结束时被自动比较（21 对方法 × 3 对基因组 × 2 个方向）。独有序列：单元测试（`gpu_tests/unique_test.py`：比对内部的插入缺失、区间运算、GFF3/GTF/RepeatMasker/EDTA/BED 解析、正负链 CDS 翻译、基因与重复家族的分类规则）；再用 `gpu_tests/gen_unique_genomes.py` 模拟 3 个基因组（已知 40 个共有基因、2 个 de novo 候选、10 个独有基因、2 对只有蛋白同源的基因、1 个非共线的基因拷贝、1 个独有的 LTR 家族、1 个扩张的 DNA 转座子家族、5 kb 组装缺口），用 minimap2 与 mummer 两种引擎运行，`gpu_tests/unique_truth_check.py` 检查 137 个基因的类别、重复家族、从头重复家族和插入的碱基数都与模拟一致（PATH 中没有 miniprot 时，只有蛋白同源的基因应归为独有）。交互式 HTML：`gpu_tests/dotplot_html_test.js`（有 node 时运行）在 Node 中载入页面，检查放大到区域后的 SVG 与矢量 PDF 导出（PDF 再用 qpdf --check 检查结构），并用模拟的页面元素执行滚轮与画框放大、只缩放一个轴、平移、按键、悬停、前往区域、框选区域与侧栏、选项和三个导出按钮；`gpu_tests/dotplot_seq_test.js` 检查浏览器中的 FASTA 索引与读取（普通、gzip、不等长的行、CRLF，跨检查点的区间、整条序列、随机区间逐碱基与原序列比较）、反向互补、坐标轴区间到序列坐标的换算（反向显示的序列、部分覆盖的碱基）、比对与区域的裁剪、碱基比对（已知的错配、插入、缺失和两端多余的序列）；`gpu_tests/dotplot_view_e2e.js` 在无界面的 Chrome 中操作点图页面（放大按钮、只缩放横轴、全图导航、框选区域、点击比对、Esc），分别由图形界面打开和作为本地文件打开（选择 FASTA 文件，其中一个为 gzip），提取的区域序列、比对部分和两段序列都下载后与 FASTA 文件逐碱基比较，并检查碱基比对的横轴一行正好是基因组中的序列。点图：单元测试（`gpu_tests/dotplot_test.py`：区域与反向序列的坐标、比对在区域边界的截断、区域语法、contig 排序定向、只放大一个轴、局部 identity（已知错配和缺失落在正确的窗口，正反链、用与不用 numpy 结果相同）、delta 与 PAF 读取结果一致、SVG 内容）；`nucmer --dotplot` 两种引擎、`--dotplot-opts`、PAF 输入、把模拟的基因组切成随机方向的 contig 后 `--dot-layout auto` 使 80% 以上的比对落在正对角线方向、多基因组结果中交换方向的对、共线性块与网格图。

引用：导入比对文件：`gpu_tests/import_test.py` 用 nucmer 比对模拟基因组，再把同一组比对写成各种格式读回：SAM 用 nucmer 自己的 SAM 输出（`--sam-long`），PAF 用 minimap2 引擎自己的输出（含 cg:Z），BAM（其中一条记录的 CIGAR 放在 CG 标签里）、MAF（含反向比对、参考行为反向互补的同一组块、三个基因组的块）和 BLAST 表格由测试程序写出；读回后与 delta 文件的坐标、错误数和每个插入缺失逐一相同（BLAST 只比较坐标），`mumsyn import` 得到的共线性块与直接用 delta 文件得到的完全相同；另外检查没有 cg:Z 的 PAF、多个文件与多个基因组、有无 FASTA 文件、选错 FASTA 文件、文件名中没有基因组名称、没有 FASTA 时拒绝特有序列分析、导入结果的重画，以及 `mumsyn dotplot` 读取 SAM、BAM、MAF、BLAST 文件。由自检脚本第 13 部分运行。

共线性区域：`gpu_tests/extract_test.py` 在模拟的 3 个基因组上检查对应区域与模拟的重排一致（倒位区在另一条链上、易位区在另一条染色体上、跨过易位断点的区域列出两部分、整条序列、共线性区块的两侧与 blocks.tsv 相同），提取的每条序列与基因组中的相应片段（反向互补）逐碱基相同，且对应区域与所选区域用 nucmer 比对时在正链上；导入 A–C、B–C 两个 SAM 文件后 B 经过 C 换算；没有 FASTA 文件时的提示与 `--genome`；错误的区域、区块和方法；以及图形界面中的同一组功能（多基因组、两两比对、导入三种任务，放大后的比对、提取的文件、选错的 FASTA 文件）和对应的网页接口。由自检脚本第 14 部分运行。

BLAST（第 17 部分）：`gpu_tests/blast_test.py` 检查查询序列的解析（多条 FASTA、裸序列、RNA、GenBank 行号、简并碱基、重名、蛋白质和其他字符、太短）、HSP 合成位置的规则；`mumsyn blast` 的结果：倒位区内的序列在 A 的原位、在 B、C 中在另一条链上，RNA 与它的 DNA 结果相同，3 个外显子的转录本在每个基因组中是一个 3 个 HSP 的位置，反向互补的序列在负链，随机序列没有命中；**每个 HSP** 的比对序列去掉空位后与查询序列和基因组中的片段（负链为反向互补）逐碱基相同，identity 与相同的列数一致；数据库只建一次、文件改变时重建（gzip、CR LF 的 FASTA）、传给 blastn 的选项、没有 FASTA、没有 BLAST+ 时的安装说明、blastn 出错；以及图形界面中的后台搜索、历史、错误信息、取消和网页接口。开发机上没有 NCBI BLAST+，测试用 `gpu_tests/blast_stub` 中的替身程序（模拟 makeblastdb / blastn 的命令行检查和 `-outfmt 6` 输出，比对由 nucmer 计算）；装有 BLAST+ 时，第 17 部分再用真正的 BLAST+ 运行一遍不依赖替身的检查（`BLAST_REAL=1`）。

批量提取（第 16 部分）：`gpu_tests/extract_batch_test.py` 检查区间列表的各种写法（BED 的 0 起点和链、GFF3 的类型和 ID 转义、GTF、`基因组:` 前缀、FASTA 序列名、表头和注释、超出序列末端）与错误信息（行号、序列名称）；用一个 BED 文件提取 5 个区间（倒位、链为 `-` 的易位区、反向的 Chr4、跨过易位断点的区域）后，每条序列与基因组中的相应片段逐碱基相同，与单个区间的 `--fasta` 相同，链为 `-` 的区间正好是 `+` 的反向互补；**比对的每一列**都与 delta 文件中的比对逐个核对（由 delta 的整数独立换算：区间中每对比对上的碱基都在同一列，没有多出的配对，99.5% 以上的配对都出现），每一行去掉 `-` 后等于基因组中的片段；导入 A–C、B–C 时 B 的列与 A–C、C–B 两个比对的复合一致；`--flank`、`--genome-ids`、`--all-hits`、`--min-coverage`（以及经过被去掉的基因组的换算）、`--no-orient`、两个基因组的区间、GFF3 与 `--feature`、缺少 FASTA 时什么都不写。图形界面中的批量提取与命令行得到逐字节相同的文件，并检查 zip、后台运行与取消、一次一个、缺少 FASTA 时列出基因组、两两比对任务和网页接口。

Windows / WSL 2 的 GPU（第 15 部分）：`gpu_tests/gpu_windows_test.sh` 在 GPU 引擎的 CPU 仿真上加上 Windows 显卡的限制（内核运行时间上限、显存放不下索引或查询序列、GPU 中途出错），比对必须与 CPU 完全相同，并检查 `mumsyn gpu-test`；`install_gpu_test.sh` 检查安装程序的 GPU 部分；`cuda_compile_check.sh`、`cuda_build_check.sh` 在没有 CUDA 的机器上用 clang 检查 CUDA 代码和编译流程。

运行记录、模拟数据与基准测试（第 22 部分）：`gpu_tests/records_test.py` 用 `mumsyn simulate` 生成一对带倒位、易位、片段重复的基因组，检查 `run_manifest.json`（输入文件的 sha256 与实际文件相同、程序版本、主机、阶段、状态）和 `run_steps.tsv`（墙钟与 CPU 时间、进程树内存）；第二次运行复用比对、改动一个基因组后这一对重新比对；`--index-cache` 只建一次索引、以后复用，比对与不用缓存时相同；断点区间找到全部模拟的倒位与易位断点（1 kb 以内），每个倒位两端各有断点；提取区域时无重排的区段为 exact / unique / 两侧锚定，片段重复用 `--all-alignments` 时为 ambiguous；`mumsyn bench` 的清单、指标、准确率（一对一过滤后精确率 > 0.99）和输出比较；两种比对方法的分歧位点表、报告与小点图。点图页面的窗口查询与会话：`dotplot_test.py` 把 200 个视图从 delta 文件读出的比对与逐条扫描比较，检查只保留部分比对的页面在每格、每个方向都有保留；`viewer_core_test.js` 检查查看器与 mumsyn 在比对超过页面容量时选出相同的比对、分箱索引在 200 个视图中与逐条扫描相同、查看器的会话交给 `mumsyn dotplot --session` 后画出相同的比对；`dotplot_view_e2e.js` 在图形界面打开的、只含 3000 条中 300 条比对的页面上放大四个视图（含过滤），比对与扫描文件的结果相同，再保存会话、用命令行画出同样的比对、在新页面中载入；`viewer_e2e.js` 在 40 万条比对的 PAF 上检查全图的选取和三个放大视图。

图形界面：`gpu_tests/gui_server_test.py`（服务器逻辑与网页服务，130 多项，含点图页面的窗口查询）和 `gpu_tests/gui_e2e_test.js`（用无界面的 Chrome 实际操作界面：选择文件、运行两两和多基因组比对、结果、交互式点图的 PDF 导出、导入比对文件、共线性区域（从区块列表选择倒位区块、放大、拖选区域、提取并下载序列后与基因组逐碱基比较、在点图中打开区域、导入结果中缺少 FASTA 时选择文件、批量提取、BLAST）、拖入文件、设置、深色和窄屏布局），由自检脚本第 12 部分运行（没有 Chrome 时跳过浏览器测试）。

使用 miniprot 时请引用 Li, H. (2023) *Protein-to-genome alignment with miniprot*. Bioinformatics 39:btad014。使用 LASTZ 时请引用 Harris, R.S. (2007) *Improved pairwise alignment of genomic DNA*. Ph.D. Thesis, Pennsylvania State University。JCVI 风格图参考了 Tang, H. et al. (2008) *Science* 320:486–488 与 JCVI 工具包（MCscan）。
