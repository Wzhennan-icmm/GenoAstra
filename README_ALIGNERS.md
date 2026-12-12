# nucmer 的 minimap2 / Winnowmap2 比对引擎与共线性模块

本版本在 GPU 加速版 MUMmer 4.0.1 的基础上，把 **minimap2**（2.31）和 **Winnowmap2**（2.03）的全基因组比对算法编进了 `nucmer`，扩充了两类可选模块：

| 模块类型 | 参数 | 可选值 |
|---|---|---|
| 比对引擎（从种子到最终比对的完整流程） | `--aligner` | `mummer`（默认，原版 nucmer）、`minimap2`、`winnowmap2`、`lastz`（见 README_LASTZ_MUMSYN.md） |
| 共线性模块（把锚点串成共线链/簇，只作用于 mummer 引擎） | `--chain` | `mgaps`（默认，原版聚类）、`minimap2`、`minimap2-rmq`、`winnowmap2` |

不管用哪种组合，输出都是 nucmer 的 **delta 格式**（或 `--sam-short` / `--sam-long`）。MUMmer 的下游工具 `delta-filter`、`show-coords`、`show-snps`、`show-aligns`、`mummerplot`、`dnadiff` 可以直接使用，不需要任何转换。

## 1. 各模块做了什么

### 比对引擎 `--aligner`

| 引擎 | 种子 | 共线性/链接 | 比对延伸 | 适合 |
|---|---|---|---|---|
| `mummer` | MUM / MAM / MEM（后缀数组精确匹配） | `--chain` 选择 | sw_align 动态规划（可用 `--gpu`） | 需要精细比对、SNP 分析、与历史结果可比 |
| `minimap2` | minimizer（asm 预设 k=19, w=19/10） | RMQ 链接 + 长链重连（`-x asm*` 的做法） | ksw2 SIMD 带状比对 | 大基因组快速比对，速度最快 |
| `winnowmap2` | **加权 minimizer**（降低高频 k-mer 被选为种子的概率） | minimap2 2.17 的 DP 链接 + **SV 感知模式**（最小可信比对子串，MBP） | ksw2 | 重复序列多的基因组（着丝粒、串联重复、T2T 组装） |

- 内嵌的是官方源码（`third_party/`），调用的是其原生函数，不是重新实现。
- **minimap2 引擎的 PAF 输出与官方 `minimap2 -x asmN -c` 逐字节相同**（asm5/asm10/asm20 都测过）。
- **Winnowmap2 引擎的输出与官方 `winnowmap -W kmers -x asmN -c` 相同**。唯一的例外是 `rl:i` 标签：官方 2.03 在 SV 感知模式下读取了未初始化的变量，这个值每次运行都不同。本版本修正了这个 bug，详见第 6 节。
- Winnowmap2 需要的"高频 k-mer 列表"默认由 nucmer 根据参考序列自动计算，等价于官方流程中的
  `meryl count k=19` + `meryl print greater-than distinct=0.9998`，结果已与独立实现逐个比对一致。
  也可以用 `--wm-kmers` 直接传入 meryl 的输出文件。

### 共线性模块 `--chain`（只用于 `--aligner mummer`）

nucmer 的流程是：精确匹配（MUM）→ **聚类/链接成共线簇** → 簇间动态规划延伸。`--chain` 只替换中间这一步：

| 模块 | 算法 |
|---|---|
| `mgaps` | 原版 nucmer：按对角线距离做并查集聚类，再在簇内做最长链 |
| `minimap2` | minimap2 的链接动态规划（`mg_lchain_dp`），之后做长链重连（`bw_long`） |
| `minimap2-rmq` | minimap2 的 RMQ 链接（`mg_lchain_rmq`，minimap2 `-x asm*` 的默认做法），之后做长链重连 |
| `winnowmap2` | Winnowmap2 的链接动态规划（`mm_chain_dp`，按平均锚点长度计算 gap 罚分） |

- 种子和延伸仍然是 MUMmer 自己的，所以 `--mum`、`--maxmatch`、`-l`、`-b`、`--gpu` 等参数照常生效，延伸结果仍是 MUMmer 的精细比对。
- minimap2 的链接打分是为等长种子设计的。因此 MUM 会被切成长度为 `-l`（默认 20）的种子再送去链接，相当于 minimap2 在一段精确匹配上取到的一串 minimizer。
- `--gpu` 可以和 `--chain` 同时使用。已验证 GPU 结果与 CPU 逐字节相同。

## 2. 使用示例

```bash
# 原版 nucmer（不变）
nucmer -t 16 -p out ref.fa qry.fa

# minimap2 引擎（近缘：asm5；~1%：asm10；~5% 以上：asm20）
nucmer --aligner minimap2 --preset asm10 -t 16 -p out ref.fa qry.fa
# 同时输出原生 PAF
nucmer --aligner minimap2 --preset asm20 -t 16 --paf out.paf -p out ref.fa qry.fa

# Winnowmap2 引擎（自动计算高频 k-mer）
nucmer --aligner winnowmap2 --preset asm20 -t 16 -p out ref.fa qry.fa
# 或使用 meryl 预先算好的 k-mer 列表
nucmer --aligner winnowmap2 --wm-kmers repetitive_k19.txt --preset asm20 -t 16 -p out ref.fa qry.fa

# MUMmer 种子 + minimap2 的共线性链接 + MUMmer 延伸（可以加 --gpu）
nucmer --chain minimap2-rmq --gpu -t 32 -p out ref.fa qry.fa

# 后续共线性分析流程不变
delta-filter -1 out.delta > out.1to1.delta
show-coords -rclT out.1to1.delta > out.coords
mummerplot --png -p out out.1to1.delta
dnadiff -d out.delta
```

## 3. 参数说明

| 参数 | 默认 | 说明 |
|---|---|---|
| `--aligner NAME` | mummer | `mummer` / `minimap2` / `winnowmap2` |
| `--preset NAME` | asm10 | minimap2 / winnowmap2 预设：`asm5`（分化 ~0.1%）、`asm10`（~1%）、`asm20`（~5% 及以上） |
| `--engine-opts "..."` | | 额外的 minimap2 风格参数，支持 `-k -w -f -N -p -m -n -g -r -z -A -B -O -E -s --secondary=no`（`-f` 小于 1 为过滤的高频 minimizer 比例，不小于 1 为出现次数上限），例如 `"-N 20 -r 2000"` |
| `--primary-only` | 否 | 只保留主比对（去掉 secondary） |
| `--paf FILE` | | 另外输出引擎原生的 PAF（minimap2 `-c` 格式） |
| `--wm-kmers FILE` | 自动计算 | Winnowmap2 降权 k-mer 列表（`meryl print` 的输出） |
| `--wm-kmer-frac F` | 0.9998 | 自动计算时的阈值，等价于 `meryl print greater-than distinct=F` |
| `--chain NAME` | mgaps | `mgaps` / `minimap2` / `minimap2-rmq` / `winnowmap2` |
| `--chain-max-gap N` | 10000 | 链内两个相邻锚点的最大间隔（minimap2 `-g`） |
| `--chain-bw N` | 1000 | 带宽：链内相邻锚点的最大对角线差（minimap2 `-r`） |
| `--chain-gap-scale F` | 0.8（minimap2）/ 1.0（winnowmap2） | gap 罚分系数 |
| `-c N` | 65 | 用 `--chain` 时作为最小链得分（≈ 匹配碱基数减去 gap 罚分） |
| `-L N` | 0 | 输出的最小比对长度（所有引擎） |
| `-t N` | 2 | 线程数（所有引擎） |

## 4. 怎么选（经验建议）

- **常规的两个组装之间的共线性分析**：先用 `--aligner minimap2 --preset asm10/asm20`，速度最快；需要精确的 SNP/indel 时，再用默认的 mummer 引擎（可加 `--gpu`）。
- **重复序列多的基因组**（着丝粒、卫星 DNA、T2T 组装）：用 `--aligner winnowmap2`，加权 minimizer 能减少重复区的错误比对。
- **想保留 nucmer 的精细比对，又想要 minimap2 那种更长、更连续的共线块**：用 `--chain minimap2-rmq`（可以加 `--gpu`）。
- 不同引擎得到的比对长度和条数会有差异（例如 minimap2 的 asm 预设允许长 gap 穿过结构变异，比对更长，但 `show-coords` 里的 identity 会偏低）。比较结果前，建议统一先跑 `delta-filter -1`（一对一）或 `-g`（全局共线）。

## 5. 测试结果（开发环境，2 核 CPU）

20 Mbp vs 20 Mbp 的模拟基因组，`delta-filter -1` 之后的结果：

| 数据 | 模块 | 时间 | 1-to-1 覆盖的参考碱基 | identity |
|---|---|---|---|---|
| 近缘（1%） | mummer + mgaps | 27.6 s | 20,005,630 | 99.05% |
| | mummer + `--chain minimap2` | 28.4 s | 20,012,644 | 99.05% |
| | mummer + `--chain minimap2-rmq` | 29.8 s | 20,012,644 | 99.05% |
| | mummer + `--chain winnowmap2` | 29.9 s | 20,013,709 | 99.05% |
| | `--aligner minimap2` | 12.7 s | 19,865,166 | 96.66% |
| | `--aligner winnowmap2` | 7.6 s | 19,995,951 | 98.81% |
| 远缘（8%） | mummer + mgaps | 32.7 s | 19,995,819 | 92.79% |
| | mummer + `--chain minimap2-rmq` | 44.2 s | 20,051,969 | 92.79% |
| | `--aligner minimap2` | 5.8 s | 19,720,464 | 91.93% |
| | `--aligner winnowmap2` | 9.2 s | 19,981,849 | 92.70% |

正确性验证：

- minimap2 引擎：PAF 与官方 minimap2 2.31 二进制完全一致（asm5/asm10/asm20，3 Mbp 和 20 Mbp 数据）。
- Winnowmap2 引擎：PAF 与官方 winnowmap 2.03 二进制一致（官方随机的 `rl:i` 标签除外）。修正后的结果在 `-t 1/2/4` 下完全一致。
- delta 转换：每条 delta 记录的坐标都与 PAF 一致，错误数与 PAF 的 NM 一致（minimap2 把两边都是 IUPAC 歧义碱基的位置也算作错配，因此 `NM − nn ≤ Errors ≤ NM`）。`show-coords`、`show-aligns`、`delta-filter` 都能正常读取。
- Winnowmap2 的自动高频 k-mer：与独立的暴力计数实现逐个比较，k=11/15/19、分区内存模式和含 IUPAC 的序列都完全一致。
- `--chain` + `--gpu`：GPU 结果与 CPU 逐字节一致，`--gpu-check` 没有任何不一致。
- 默认流程（mummer + mgaps）的输出与原版 MUMmer 4.0.1 逐字节一致。MUMmer 自带的 9 项测试全部通过。

可以用自带脚本在你的机器上复现：

```bash
gpu_tests/modules_selftest.sh $HOME/opt/genoastra/bin/nucmer 3000000 16
```

如果 PATH 里有官方 `minimap2`，脚本还会自动比对 PAF 是否与官方完全一致。

## 6. 注意事项

- **编译要求**：x86-64 CPU（需要 SSE4.1，2008 年以后的 CPU 都满足）和 zlib 开发包（如 `zlib1g-dev` / `zlib-devel`）。`configure` 检测不到时会自动关闭这些模块并给出提示，原版功能不受影响；也可以用 `--disable-minimap2` 手动关闭。
- **GPU**：`--gpu` 只加速 mummer 引擎（包括搭配 `--chain` 的情况）。minimap2 / winnowmap2 引擎在 CPU 上运行，用 `-t` 多线程。
- **内存**：minimap2 / winnowmap2 引擎会把整个参考序列建成一个索引（不分块），同时 nucmer 在内存中保留一份参考序列，用于计算 delta 的错误数。人类基因组级别的比对通常需要 10–20 GB 内存，具体取决于线程数和查询序列长度。Winnowmap2 自动计算 k-mer 时按约 4 GB 内存分块计数。
- **限制**：这两个引擎只支持单个查询文件，不能与 `--save`、`--load`、`--batch`、`-G` 同时使用。`--mum`、`--maxmatch`、`--chain` 只作用于 mummer 引擎。
- **对官方代码的改动**（详见 `third_party/README.md`）：
  1. Winnowmap2 可以直接接收内存中的 k-mer 列表，不再依赖 `-W` 文件。
  2. 修正 Winnowmap2 2.03 的一个未初始化变量 bug（SV 感知模式下 `rep_len` 未赋值，导致 MAPQ 和 `rl:i` 随机变化）。
  3. Winnowmap2 的所有全局符号加上 `wm2_` 前缀，以便与 minimap2 链接进同一个程序。
- **引用**：使用这些模块时请引用 minimap2（Li 2018, 2021）和 Winnowmap2（Jain et al. 2020, 2022）。

## 7. 新增/修改的文件

| 文件 | 内容 |
|---|---|
| `third_party/minimap2/` | minimap2 2.31 库源码（MIT） |
| `third_party/winnowmap2/` | Winnowmap2 2.03 库源码、前缀头文件 `wm2_prefix.h`、C++ 编译包装 `build/` |
| `include/mummer/alt_aligners.hpp` | 引擎与链接模块的公共接口 |
| `src/alt/mm2_engine.cc`, `src/alt/wm2_engine.cc` | 两个引擎（分开编译，互不冲突） |
| `src/alt/alt_aligner.cc` | CIGAR→delta 转换、错误统计、delta/SAM/PAF 输出、高频 k-mer 计数、锚点链接 |
| `src/alt/alt_stub.cc` | 关闭模块时使用的占位实现 |
| `include/mummer/nucmer.hpp`, `src/umd/nucmer_main.cc`, `nucmer_cmdline.yaggo` | 新参数，以及聚类步骤的模块分派 |
| `include/mummer/postnuc.hh` | 公开 `computeErrors()`（MUMmer 的错误统计） |
| `configure.ac`, `Makefile.am` | zlib/x86-64 检测、`--disable-minimap2`、两个库的编译规则 |
| `gpu_tests/modules_selftest.sh`, `gpu_tests/check_delta_vs_paf.py` | 自检脚本 |
