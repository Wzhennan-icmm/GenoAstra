# 五种哺乳动物的染色体共线性图

[English](README.md) · [全图 SVG](synteny.svg) · [人 2 号染色体局部图](chr2.svg) · [区块坐标](tables/blocks.tsv) · [比对统计](tables/summary.tsv)

这组示例从两个问题入手。人的 2 号染色体分别对应黑猩猩的哪些染色体？从人这一行向下看，与小鼠的对应关系又有什么不同？两张图均由 GenoAstra 4.0.1-gpu26 从基因组 DNA 序列比对结果生成，无需提供基因注释或预计算的 chain 文件。

![恒河猴、大猩猩、黑猩猩、人和小鼠的染色体共线性图](synteny.svg)

## 如何读图

横条代表染色体，五行共用同一比例尺。每条带连接相邻两行中的一对共线性区块。图中有四组独立的两两比对，跨行的同色带不能直接证明五个物种间存在一一对应的直系同源关系。带宽表示共线性区块在两端的坐标跨度，包含锚点间未比对的区间，不能换算成基因数、序列一致性或实际比对碱基数。

第一行按恒河猴染色体着色。向下一行传递时，每个区块采用其上端重叠总长度最大的颜色。无法传递颜色的区块用灰色表示。描边表示两端在当前组装中的相对方向相反。恒河猴和小鼠的染色体按共线性关系重排，以减少交叉。所有染色体均保留组装方向。

### 放大看人的 2 号染色体

![大猩猩和黑猩猩的 2A、2B 与人 2 号染色体的对应关系](chr2.svg)

在人与黑猩猩的比对中，人 2 号染色体上有 6 个区块连到黑猩猩 2A，另有 2 个连到 2B。例如人 2 号染色体的 113,669,985–242,105,657 bp 区块对应黑猩猩 2B 的 51,439–128,729,229 bp。 在全图中，人 2 号染色体还通过 21 个区块连到小鼠的 1、2、5、6、11、12 和 17 号染色体。局部图沿用全图的灵长类区块，从大猩猩的 2A 和 2B 开始重新配色。读图时需经过黑猩猩这一行。本例没有直接进行人与大猩猩的比对，也不能据此确定染色体融合断点。

## 用现有结果重画

在仓库根目录运行以下命令。重画只需要 Python 3.9 或更高版本、标准库和仓库自带的 [GenoAstra 绘图模块](../../scripts/mumsyn.py)，无需重新下载基因组。

```bash
python3 examples/mammals/plot.py --out mammal-plots
```

在浏览器中打开 `mammal-plots/synteny.svg` 或 `mammal-plots/chr2.svg`，将鼠标移到带上查看坐标。`jcvi/` 同时提供 BED、锚点、序列名和布局文件，可选用 JCVI 重画。BED 中的标记表示区块端点，不能当作真实基因。本示例调用 GenoAstra 的 `plot_karyotype`，将各行居中，扩展配色并简化染色体标签，保留原生绘图函数计算的带状路径。

## 参考组装和比对结果

本例共纳入 112 条染色体，四组比对绘制了 645 个区块。局部图的 16 个区块已包含在全图内。

下表链接指向 UCSC Genome Browser 下载目录。脚本逐一核对压缩 FASTA 的 MD5 校验值，校验值取自相应目录的 `md5sum.txt`。比对覆盖全部具名常染色体和 X 染色体，排除了 Y、线粒体、未锚定或未定位的片段及替代序列。可查阅[染色体长度](tables/chromosomes.tsv)与[命令、FASTA 的 MD5 和未压缩坐标 PAF 的 SHA-256](tables/provenance.tsv)。

| 物种 | 组装 | UCSC | 染色体数 | 长度（bp） |
|---|---|---:|---:|---:|
| 人 (*Homo sapiens*) | GRCh38 | [hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/) | 23 | 3,031,042,417 |
| 黑猩猩 (*Pan troglodytes*) | Clint_PTRv2 | [panTro6](https://hgdownload.soe.ucsc.edu/goldenPath/panTro6/bigZips/) | 24 | 2,806,264,745 |
| 大猩猩 (*Gorilla gorilla gorilla*) | Kamilah_GGO_v0 | [gorGor6](https://hgdownload.soe.ucsc.edu/goldenPath/gorGor6/bigZips/) | 24 | 2,757,155,739 |
| 恒河猴 (*Macaca mulatta*) | Mmul_10 | [rheMac10](https://hgdownload.soe.ucsc.edu/goldenPath/rheMac10/bigZips/) | 21 | 2,842,222,659 |
| 小鼠 (*Mus musculus*) | GRCm39 | [mm39](https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/) | 20 | 2,631,958,877 |

| 参考 | 查询 | 主比对 | 通过筛选 | 区块 | 正向 | 反向 |
|---|---|---:|---:|---:|---:|---:|
| gorGor6 | rheMac10 | 72,866 | 30,101 | 124 | 63 | 61 |
| panTro6 | gorGor6 | 13,431 | 9,730 | 109 | 72 | 37 |
| hg38 | panTro6 | 10,952 | 8,132 | 88 | 63 | 25 |
| hg38 | mm39 | 153,304 | 65,558 | 324 | 164 | 160 |

主比对数按查询分片统计。通过筛选的比对数是应用比对质量和长度阈值后、共线性串联前的记录数。正向与反向统计的是最终上图的区块。人鼠与灵长类内部比对使用不同参数，不能直接用区块数量比较物种间的演化距离或基因组覆盖率。

## 从 FASTA 完整复现

在支持 SSE4.1 的 Linux x86-64 环境准备 Python 3.11 或更高版本、`curl`、GNU Make、C++17 编译器、Perl 和 zlib 开发头文件。在仓库根目录开始运行。此例使用 CPU，编译 GenoAstra 的 `nucmer` 和内置 minimap2，无需另装 minimap2 或配置 GPU。压缩基因组约占 5 GB，还需为解压后的染色体、查询分片和中间比对文件预留空间。以下命令串行执行并保留中间文件。若并行运行，每组请使用独立工作目录。

也可在拥有运行权限的仓库中打开 [Five-genome synteny example](https://github.com/Wzhennan-icmm/GenoAstra/actions/workflows/mammals.yml)，手动选择 **Run workflow**。完成后下载 `mammal-synteny`，内含两张 SVG、结果表和 JCVI 输入文件。

```bash
# 使用源码仓库中已生成的配置文件和命令行解析器。
touch aclocal.m4 configure config.h.in Makefile.in src/umd/nucmer_cmdline.hpp
bash configure --enable-minimap2 --disable-shared CFLAGS='-O2 -g0' CXXFLAGS='-O2 -g0 -DNDEBUG'
make -j4 nucmer
python3 scripts/genoastra.py --version
root="$PWD"
mkdir -p mammal-work
cd mammal-work
for pair in hg38-mm39 hg38-panTro6 panTro6-gorGor6 gorGor6-rheMac10
do
  python3 "$root/examples/mammals/align.py" "$pair" --nucmer "$root/nucmer" --threads 4 || exit 1
done
python3 "$root/examples/mammals/blocks.py" results --out tables
python3 "$root/examples/mammals/plot.py" --tables tables --out plots
```

### 数据处理和口径

1. [align.py](align.py) 对所选参考染色体一次性建立索引，将查询序列连续切分为互不重叠的片段，保留每条染色体末端不足一个分片的序列。灵长类内部比较保留原始 FASTA 字母。人鼠比较将双方小写的 a、c、g、t 替换为 N。每个分片使用 `--primary-only`，一个分片仍可能有多条主比对。跨分片边界的比对可能被拆开。该方法不强制全局一对一匹配。
2. 脚本按查询正链上的分片起点还原两种方向的染色体坐标，保存 PAF 的 12 个必需字段、运行命令和染色体长度。PAF 使用从 0 开始的左闭右开区间。精简版省略了 CIGAR，适合绘图。
3. [blocks.py](blocks.py) 对 PAF 进行筛选，调用 GenoAstra 的 `read_paf` 读取记录，再用 `build_blocks` 按染色体对和相对方向串联共线性区块。[plot.py](plot.py) 绘图并导出 JCVI 输入文件。

| 参考 → 查询 | 模式 | 查询分片 | 额外引擎参数 |
|---|---|---|---|
| hg38 → panTro6 | `asm10` | 1 Mb | `-k 19 -w 75 -f 12 -g 5000 -r 500,10000` |
| panTro6 → gorGor6 | `asm10` | 1 Mb | `-k 19 -w 75 -f 12 -g 5000 -r 500,10000` |
| gorGor6 → rheMac10 | `asm20` | 1 Mb | `-k 19 -w 75 -f 12 -g 5000 -r 500,10000` |
| hg38 → mm39 | `asm20` | 2 kb | `-k 14 -w 15 -f 75 -g 1000 -r 200,1000 -m 35 -s 120 -A 2 -B 4 -O 8,24 -E 2,1` |

所有组均要求 MAPQ ≥20（排除表示缺失的 255），参考端和查询端的最大串联间距均为 1 Mb，最终区块在两端的跨度均至少为 1 Mb。灵长类组单条比对在两端的跨度均须达到 20 kb，每块至少有 3 条比对支持且参考端跨度之和至少为 500 kb。人鼠组对应门槛为 250 bp、10 条和 10,000 bp。人鼠之间的锚点较稀疏，示例对这组比对调用两次 `build_blocks`。第一轮每个局部区块至少有 2 条比对，两端跨度均至少为 1 kb，最大串联间距为 100 kb。第二轮至少串联 3 个局部区块。最终的比对条数、比对长度与一致性均根据原始比对记录计算。

读人鼠这一行时，尤其要区分比对长度与区块跨度。324 个区块在人这一端的支持比对长度之和为 35.82 Mb，区块外侧端点之间的跨度之和却达 1,518.16 Mb。两者都没有去除重叠。色带展示的是根据保守片段推断的大尺度排列关系。

[blocks.tsv](tables/blocks.tsv) 中 `r, rs, re` 为参考染色体及其起止坐标，`q, qs, qe` 为查询染色体及其起止坐标。两端都采用**从 1 开始、包含两端**的区间，起点不大于终点。`strand` 为相对方向，`n` 为支持该区块的比对条数，`aligned` 是各条比对在参考端跨度之和，重叠区可能重复计数。`idy` 是按参考端跨度加权的 PAF 平均一致性百分比，不能代表整条带内所有碱基的一致性。

### 运行记录

[三组灵长类比对](https://github.com/Wzhennan-icmm/GenoAstra/actions/runs/48991969657)和[人鼠比对](https://github.com/Wzhennan-icmm/GenoAstra/actions/runs/48993066611)使用与 [v4.0.1-gpu26](https://github.com/Wzhennan-icmm/GenoAstra/releases/tag/v4.0.1-gpu26) 相同的 GenoAstra 核心源码。两次长分片的人鼠试跑都未纳入本图。1 Mb 分片试跑没有记录达到 MAPQ 20，[50 kb 分片试跑](https://github.com/Wzhennan-icmm/GenoAstra/actions/runs/48992571008)通过该门槛的记录不足以串联成所需的 Mb 级区块。即使临时运行产物到期，也可用本目录保留的表格重画两张图。
