# GenoAstra GPU 加速版（nucmer --gpu）

这是在 MUMmer 4.0.1 基础上修改的版本，为 `nucmer` 增加了 NVIDIA GPU（CUDA）加速，支持多卡（例如 2 × RTX A6000）。

- 只需加一个参数：`nucmer --gpu ref.fa qry.fa`
- **输出与原版 CPU nucmer 完全一致**（逐条比对结果相同，不是近似算法）
- 不加 `--gpu` 时，行为和原版完全一样
- 另外集成了 **minimap2 / Winnowmap2** 的全基因组比对引擎（`--aligner`）和共线性链接模块（`--chain`），详见 [README_ALIGNERS.md](README_ALIGNERS.md)

## 1. 加速了哪些部分

在 20 Mbp vs 20 Mbp 的测试数据上，原版 nucmer（单线程）的耗时分布如下：

| 阶段 | 占比 | GPU 版处理方式 |
|---|---|---|
| 构建后缀数组 | 约 5% | CPU（不变） |
| 锚点匹配（MUM/MAM/MEM，essaMEM） | 约 30–40% | **GPU**：把查询序列切成小块，每个 GPU 线程独立处理一块 |
| 聚类（mgaps） | < 2% | CPU（不变） |
| 比对延伸（sw_align 动态规划） | 约 55–90% | **GPU**：一个 CUDA block 计算一个比对，按反对角线并行 |

**锚点匹配**：后缀数组索引（S、SA、ISA、LCP、k-mer 表）在每张卡上各存一份。查询序列被切成若干块，每个 GPU 线程从头开始处理一块。对 MAM/MUM 而言，每个位置的结果只取决于该位置本身，所以分块结果与顺序算法完全相同。少数特殊块（极长匹配超出工作预算、`--maxmatch` 下 essaMEM 后缀链接失败导致的状态、查询中出现的 IUPAC 简并碱基）会自动交回 CPU，按原版顺序算法带状态重算，从而保证结果逐字节一致。大的查询序列会自动拆分到两张卡上并行。

**比对延伸**：`sw_align` 的 X-drop 动态规划被逐行移植到 GPU。并行算法精确复现了原代码中的全局最大值（`>=` 平局规则）、两端修剪、banding 和回溯。延伸阶段本身是顺序依赖的，为此做了两件事：

1. **批量预计算**：簇内相邻锚点之间的比对、以及每个簇末端的向前延伸，其参数不依赖之前的结果。在 CPU 顺序执行之前，就把它们成批（每批几千个）提交到 GPU。测试中这一部分覆盖了 99% 以上的延伸调用。
2. **按需提交**：其余依赖历史的比对（向后搜索等）实时提交。多个 nucmer 线程的请求在每张卡上自动合并成批次。很小的比对仍然留在 CPU 上算，因为这样更快。

## 2. 环境要求

- NVIDIA 驱动 + **CUDA Toolkit ≥ 11.2**（用到 `cudaMallocAsync`）。建议 CUDA 12.x。
- RTX A6000 的计算能力是 **8.6（sm_86）**，默认就按它编译。
- GCC：nvcc 对 GCC 版本有上限。如果编译时报 `unsupported GNU version`，用 `NVCCFLAGS="-ccbin g++-12"` 指定一个较老的 GCC（见第 3 节）。
- 显存：索引大约占用 **参考序列长度 × 10 字节**（参考序列 < 2 Gbp 时）或 **× 14 字节**（≥ 2 Gbp 时），每张卡各存一份：
  - 细菌、真菌、昆虫、大部分植物基因组：没有问题
  - 人类基因组（3.1 Gbp）：约 43 GB，A6000（48 GB）可以放下，但剩余显存较少
  - 参考序列更大时：用 `--batch` 分批，或者交换参考和查询
- 显存不足或 GPU 出错时，程序会打印 Warning，然后**自动退回 CPU 计算**，结果不受影响。索引放不下时，只把精确匹配交给 CPU，比对延伸仍用 GPU。

## 3. 编译安装

本源码包已经生成好 `configure`，不需要 autotools 和 yaggo。

```bash
tar xzf genoastra-4.0.1-gpu27.tar.gz
cd genoastra-4.0.1-gpu27

# CUDA 安装在 /usr/local/cuda（默认位置）时：
./configure --enable-cuda --prefix=$HOME/opt/genoastra
# CUDA 在其他位置时：
#   ./configure --with-cuda=/usr/local/cuda-12.4 --prefix=...
# 默认 GCC 版本太新、nvcc 不支持时：
#   ./configure --enable-cuda NVCCFLAGS="-ccbin g++-12" --prefix=...
# 还需要支持其他型号 GPU 时（例如 A100=80，RTX 4090/L40=89）：
#   ./configure --enable-cuda CUDA_ARCH=80,86,89 --prefix=...

make -j 16
make install
export PATH=$HOME/opt/genoastra/bin:$PATH
```

`configure` 输出中应该能看到 `CUDA enabled: NVCC=..., architectures: 86`。

### Windows 11（WSL 2）

Windows 上的 NVIDIA 驱动通过 WSL 2 把显卡提供给 Linux 程序。双击 `gui\windows\install.bat` 即可：安装程序检测显卡和驱动、确认 WSL 2、在 WSL 中从 NVIDIA 的软件源安装 CUDA 编译器和运行库（不安装 Linux 驱动）、按显卡的计算能力编译，安装后自检。详见 README_GUI.md 的“NVIDIA GPU（Windows 11）”。手动安装时：

```bash
# 在 WSL（Ubuntu 22.04 / 24.04 / 26.04）中；驱动支持 CUDA 13 且显卡为 Turing（RTX 20 / GTX 16）或更新时用 13-x，否则用 12-9
wget https://developer.download.nvidia.com/compute/cuda/repos/ubuntu2404/x86_64/cuda-keyring_1.1-1_all.deb
sudo dpkg -i cuda-keyring_1.1-1_all.deb && sudo apt-get update
sudo apt-get install -y cuda-compiler-12-9 cuda-cudart-dev-12-9      # 不要安装 cuda-drivers、nvidia-*
bash gui/install.sh --gpu yes            # 计算能力由 nvidia-smi 读出；也可以 --cuda-arch 89
```

Windows 的显卡驱动模型（WDDM，WSL 2 中同样适用）与 Linux 服务器有几点不同，nucmer 自动适应：

| Windows / WSL 2 的限制 | nucmer 的做法 |
|---|---|
| 同时负责显示的显卡，单次 GPU 计算超过约 2 秒会被 Windows 中止（TDR） | 设备有内核运行时间上限时，比对延伸的每次启动按估计的工作量切分，目标 0.25 秒（`--gpu-kernel-ms`，0 表示不限）；估计从保守值开始，按实测速度调整 |
| 显存小，且与桌面共用；超出时溢出到系统内存或驱动出错 | 索引上传后，剩余显存分给比对延伸（40%）和各线程的精确匹配与查询序列（60%）；各线程按预算等待，不超用；Windows 上多留 10% 显存 |
| 参考基因组的索引放不下 | 精确匹配改用 CPU，比对延伸仍在 GPU 上（只需上传参考序列） |
| 锁页内存有限，可能没有内存池 | 自动改用普通内存和 `cudaMalloc` |
| GPU 出错（例如被 TDR 中止）后 CUDA 上下文不能再用 | 这块 GPU 停用并提示一次，其余计算在 CPU 上完成，结果不变 |

`nucmer --gpu-info` 显示 CUDA 版本、每块 GPU 的计算能力、显存、是否有运行时间上限，以及 GPU 代码是否为它编译；`mumsyn gpu-test` 比对两个模拟基因组，比较 CPU 和 GPU 的结果并计时（图形界面「环境」页的「检测 GPU」）。

## 4. 安装后先做自检（强烈建议）

```bash
gpu_tests/gpu_selftest.sh $HOME/opt/genoastra/bin/nucmer 3000000 0,1
```

这个脚本会生成模拟基因组，然后在 default / `--mum` / `--maxmatch` / `--nooptimize` 等模式下分别跑 CPU 版和 GPU 版，比较结果。GPU 版同时加了 `--gpu-check`，每一个 GPU 比对都会用 CPU 重算一遍再比较。全部显示 `PASS` 即可，最后会输出 `ALL TESTS PASSED`。

## 5. 使用

```bash
# 自动使用所有可见 GPU（两张 A6000）
nucmer --gpu -p out ref.fa qry.fa

# 指定 GPU，并打印 GPU 使用统计
nucmer --gpu --gpu-devices 0,1 --gpu-stats -p out ref.fa qry.fa

# 其他 nucmer 参数照常使用
nucmer --gpu --maxmatch -l 30 -c 100 -p out ref.fa qry.fa
```

下游工具（`delta-filter`、`show-coords`、`dnadiff`、`mummerplot` 等）直接读 `out.delta` 即可，不需要任何改动。

| 参数 | 说明 |
|---|---|
| `--gpu` | 开启 GPU 加速 |
| `--gpu-devices 0,1` | 使用哪些卡，默认全部 |
| `-t N` | CPU 线程数。加 `--gpu` 时默认是 32。查询序列很多时可以调大（例如 64），让更多比对同时在 GPU 上计算 |
| `--gpu-stats` | 结束时打印统计：匹配块数、交回 CPU 的块数、GPU 比对数等 |
| `--gpu-check` | 每个 GPU 比对都用 CPU 再算一遍并比较（很慢，只用于验证） |
| `--gpu-no-match` / `--gpu-no-extend` | 只让延伸上 GPU / 只让匹配上 GPU（排查问题用） |
| `--gpu-no-speculate` | 关闭批量预计算 |
| `--gpu-chunk N` | 每个 GPU 线程处理的查询位置数（默认自动，128–2048） |
| `--gpu-min-cells N` | 按需比对中，小于 N 个格子的放在 CPU 上算（默认 2048） |
| `--gpu-dp-threads N` | 大比对每个 block 的线程数（默认 128，最大 256） |
| `--gpu-kernel-ms N` | 比对延伸每次启动的目标时长（毫秒）：-1 自动（有内核运行时间上限的显卡，例如 Windows / WSL 中的游戏卡，为 250），0 不限 |
| `--gpu-info` | 显示 CUDA 版本和可用的 GPU（含 PCI 地址），然后退出 |
| `--gpu-dp-kernel v1` | 比对 kernel：v1（默认，每条反对角线的块同步更少）、v0（gpu21 的 kernel）、v2（v1 加片上滚动对角线，实验用）。结果相同 |
| `--gpu-route gpu` | 按需比对（批量预计算之外的比对）放在哪里：gpu（默认，达到 `--gpu-min-cells` 就送 GPU）、cpu（全部在 CPU）、auto（按每类比对实测的 GPU 往返时间和 CPU 时间选快的一边）。结果相同 |
| `--gpu-schedule count` | 多卡分配：count（默认，按队列条数）、work（按估计的 GPU 时间，单条发往预计最早空闲的卡，大批按最长任务优先分摊）。结果相同 |
| `--profile 前缀` | 写出计时表：`前缀.records.tsv`（每条查询序列的各阶段时间与等待）、`前缀.dp_classes.tsv`（按比对类别的设备时间）、`前缀.devices.tsv`（每卡每秒的忙碌时间）、`前缀.summary.txt` |
| `--unordered` | 每条查询序列一算完就写出（旧行为）。默认按查询文件顺序写出：任意线程数、单卡或多卡的输出与单线程逐字节相同 |

用自己的数据对比速度和结果一致性：

```bash
GPU_DEVICES=0,1 gpu_tests/benchmark.sh ref.fa qry.fa 32
```

## 6. 性能说明（请以实测为准）

**136 服务器实测（GPU21 版本，2 × RTX A6000，莲基因组约 870 Mb，32 个 CPU 线程，2026 年 12 月）**：单卡比 CPU 快 1.77–1.87 倍，双卡 1.89–2.05 倍；两个独立查询各占一张卡并绑定本地 CPU 核时，整批吞吐是双卡依次处理的 1.90 倍；874 Mb 参考建索引约 1,000 秒，`--load` 加载约 146 秒。全部结果与 CPU 一致。由此的建议：

- 有多个查询时，每张卡一个查询：`mumsyn run --gpu --gpu-devices 0,1 -j 2 -t 16 ...`（gpu26 起自动把每个 nucmer 绑到其 GPU 本地的 CPU 核，`--pin-cpus none` 关闭，`--cpu-sets '24-39;48-63'` 手工指定）。
- 同一参考反复使用时保存索引：`nucmer --save` / `--load`，或 `mumsyn run --index-cache`。
- 单个查询加第二张卡收益有限（X129 只快 1%）。gpu26 的 `--profile` 用来查看时间花在哪里；`--gpu-route cpu` / `auto` 和 `--gpu-schedule work` 是针对这一点的可选策略，请用 `gpu_tests/gpu_ab_bench.py` 配对测过再作为默认。

开发环境没有 GPU，所以下面这些说明**不是**在 A6000 上测出来的（Windows / WSL 2 的支持同样没有在真实显卡上运行过，请先用 `mumsyn gpu-test` 自检）：

- 正确性：所有 GPU 代码路径都用 CPU 仿真模式（同一份算法源码，按单线程 group 编译）做了验证，包括 20 Mbp 的近缘和远缘基因组对、所有匹配模式和主要参数组合。结果与原版逐字节一致，几百万次比对的逐一核对（`--gpu-check`）也没有一个不一致。MUMmer 自带的 9 项测试全部通过。
- CUDA 编译：kernel 代码已用 clang 18 的 NVPTX 后端为 sm_86 编译通过。在你的机器上用 nvcc 正式编译。

实际加速比取决于数据：

- 锚点匹配属于高度并行的工作，GPU 上预计可以快几十倍。
- 延伸阶段：批量预计算的比对能充分利用 GPU；按需比对受顺序依赖限制，单个比对快几倍。
- 构建后缀数组、聚类和输出仍然在 CPU 上，查询很小、参考很大时这部分会成为主要耗时。可以用 `--save`/`--load` 复用索引。

拿到实测数据（`benchmark.sh` 的输出）后，可以针对你的数据进一步调参或优化。

## 7. 限制

- 只加速 `nucmer` 的 mummer 引擎（也包括搭配 `--chain` 的情况）。`--aligner minimap2/winnowmap2` 在 CPU 上多线程运行。`mummer`（独立的精确匹配程序）、`promer`（蛋白水平比对）和 `show-*` 工具仍然只用 CPU。
- 显存需求见第 2 节。
- `--gpu` 需要编译时开启 `--enable-cuda`。否则程序会报错并提示重新编译。

## 8. gpu26：测量、kernel 变体与配对验收

- **计时**：`--gpu-stats` 增加每张卡的忙碌时间、批次数、平均排队等待、最长单条比对，按需比对的往返时间，以及按"来源（按需 / 预计算）× 模式（搜索 / 回溯）× 短边长度 × 实际平均宽度"分类的设备时间（kernel 内用 `clock64()` 计每个线程块的周期，不需要 CUPTI）。`--profile 前缀` 把这些和每条查询序列的阶段时间写成表格；建索引还分阶段计时（后缀数组、逆数组、LCP、k-mer 表）。
- **kernel**：v1 在活跃宽度不超过线程块时剪枝直接用寄存器中的分数，单 warp 线程块的归约直接用 shuffle 结果，多 warp 的归约只需一次块同步，回溯记账不再同步。v2 另把三条滚动反对角线放在共享内存中（每块 128 个节点，约 10 KB），宽度超出时在对角线边界移回显存。默认参数下 X-drop 带宽最多约 80 个节点。
- **正确性检查**：`gpu_tests/dp_simt_test.cc` 用一组真实的主机线程或纤程模拟 CUDA 线程块（块同步、warp shuffle、随机调度顺序、冻结线程），以 32、64、128 线程运行 v0 / v1 / v2，逐条与 CPU 比对结果比较；故意删去同步或交替缓冲的变体都会被它发现。
- **配对验收**：`gpu_tests/gpu_ab_bench.py` 按预热、轮换顺序、固定卡与绑核、记录负载和同卡其他进程、与 CPU 基线比较记录摘要的流程运行任意几个变体，输出每轮原值、配对比值、中位数和范围。

## 9. 代码改动一览

| 文件 | 内容 |
|---|---|
| `include/mummer/gpu/gpu_compat.hpp` | 主机/设备通用的 group SPMD 抽象（同一份源码既编译为 CUDA，也编译为 CPU 代码） |
| `include/mummer/gpu/sparseSA_gpu_impl.hpp` | essaMEM 匹配算法（MAM/MEM，可分块、可续算的状态机） |
| `include/mummer/gpu/sw_align_gpu_impl.hpp` | sw_align 动态规划和回溯的并行移植 |
| `include/mummer/gpu/gpu_backend.hpp`, `src/gpu/gpu_backend.cc` | 调度：分块、多卡分配、CPU 重算、MUM 过滤、比对批处理服务、预计算、结果缓存 |
| `src/gpu/gpu_engine_cuda.cu` | CUDA 实现：索引上传、匹配 kernel、DP kernel、显存管理（链接进 nucmer 可执行文件） |
| `src/gpu/gpu_engine_host.cc` | CPU 仿真引擎（测试用） |
| `include/mummer/sw_align.hh`, `src/tigr/sw_align.cc` | 增加线程局部的比对钩子（未启用时没有额外开销） |
| `include/mummer/nucmer.hpp`, `src/umd/nucmer_main.cc`, `nucmer_cmdline.yaggo` | 接入 `--gpu` 系列参数 |
| `configure.ac`, `Makefile.am` | `--enable-cuda`、`--with-cuda`、`CUDA_ARCH`、`NVCCFLAGS` |
| `gpu_tests/` | 自检脚本、benchmark 脚本、模拟数据生成器；`dp_simt_test.cc`（线程块模拟）、`gpu_ab_bench.py`（配对验收） |
| `include/jellyfish/whole_sequence_parser.hpp` | 给每条查询序列编号，用于按输入顺序输出 |
| `src/essaMEM/sparseSA.cpp` | 建索引分阶段计时 |
