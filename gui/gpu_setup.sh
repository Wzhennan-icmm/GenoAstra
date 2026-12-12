# GPU (NVIDIA CUDA) part of the GenoAstra installer, sourced by gui/install.sh.
#
#  - NVIDIA GPU: nvidia-smi (in WSL 2 the Windows driver provides it in /usr/lib/wsl/lib, with libcuda)
#  - CUDA compiler: nvcc found, or, in WSL with apt, installed from NVIDIA's repository: the compiler and the runtime
#    library only, never a Linux driver (in WSL the driver is the Windows one). CUDA 13 when the driver supports it
#    and the GPU is a Turing (RTX 20 / GTX 16) or newer; CUDA 12 for older GPUs and older drivers.
#  - the architectures to compile for: those of the GPUs found (native code), plus the PTX of the newest one
#  - a host compiler that nvcc accepts
#
# In: gpu (auto|yes|no), deps (yes|no), wsl (yes|no), cuda_arch (empty: automatic), sudo, say/warn/die.
# Out: gpu_cfg (configure arguments), gpu_found (yes|no), gpu_note (for the summary).
# Overridable for the tests: WSL_LIB, GENOASTRA_CUDA_ROOT (instead of /usr/local), GENOASTRA_OS_RELEASE.

WSL_LIB=${WSL_LIB:-/usr/lib/wsl/lib}
CUDA_ROOT=${GENOASTRA_CUDA_ROOT:-${MUMMERX_CUDA_ROOT:-/usr/local}}
OS_RELEASE=${GENOASTRA_OS_RELEASE:-${MUMMERX_OS_RELEASE:-/etc/os-release}}

# version a >= version b
vge() { [ "$(printf '%s\n%s\n' "$1" "$2" | sort -V | head -1)" = "$2" ]; }

gpu_smi() {
  local s
  s=$(command -v nvidia-smi 2>/dev/null) && { echo "$s"; return 0; }
  [ -x "$WSL_LIB/nvidia-smi" ] && { echo "$WSL_LIB/nvidia-smi"; return 0; }
  return 1
}

# GPUs of the driver: gpu_list (lines "name, cc, driver, memory"), gpu_ccs ("61 86"), gpu_driver, gpu_drv_cuda
gpu_query() {
  local smi q
  gpu_list=""; gpu_ccs=""; gpu_driver=""; gpu_drv_cuda=""
  smi=$(gpu_smi) || return 1
  q=$("$smi" --query-gpu=name,compute_cap,driver_version,memory.total --format=csv,noheader 2>/dev/null) || q=""
  if [ -z "$q" ]; then    # drivers without the compute_cap field
    q=$("$smi" --query-gpu=name,driver_version,memory.total --format=csv,noheader 2>/dev/null \
        | sed 's/^\([^,]*\),/\1, ?,/') || q=""
  fi
  [ -n "$q" ] || return 1
  gpu_list=$q
  gpu_ccs=$(printf '%s\n' "$q" | awk -F', *' '$2 ~ /^[0-9]+\.[0-9]+$/ { split($2, a, "."); print a[1] a[2] }' \
            | sort -un | tr '\n' ' ')
  gpu_driver=$(printf '%s\n' "$q" | head -1 | awk -F', *' '{ print $3 }')
  gpu_drv_cuda=$("$smi" 2>/dev/null | grep -o 'CUDA Version: *[0-9.]*' | head -1 | grep -o '[0-9.]*$') || gpu_drv_cuda=""
  return 0
}

nvcc_find() {
  local n
  n=$(command -v nvcc 2>/dev/null) && { echo "$n"; return 0; }
  [ -x "$CUDA_ROOT/cuda/bin/nvcc" ] && { echo "$CUDA_ROOT/cuda/bin/nvcc"; return 0; }
  n=$(ls -d "$CUDA_ROOT"/cuda-*/bin/nvcc 2>/dev/null | sort -V | tail -1)
  [ -n "$n" ] && [ -x "$n" ] && { echo "$n"; return 0; }
  return 1
}

nvcc_version() { "$1" --version 2>/dev/null | grep -o 'release [0-9.]*' | grep -o '[0-9.]*$'; }

# CUDA series for the GPU (smallest compute capability $1) and the driver (CUDA version $2)
cuda_series() {
  local cc=${1:-75} drv=${2:-0}
  if [ "$cc" -lt 75 ]; then      # Maxwell, Pascal, Volta: CUDA 12 is the last for them
    vge "$drv" 12.0 && { echo 12; return 0; }
  else
    vge "$drv" 13.0 && { echo 13; return 0; }
    vge "$drv" 12.0 && { echo 12; return 0; }
  fi
  return 1
}

cuda_repo_distro() {
  ( . "$OS_RELEASE" 2>/dev/null || exit 1
    case "$ID" in
      ubuntu) echo "ubuntu${VERSION_ID//./}";;
      debian) echo "debian${VERSION_ID%%.*}";;
      *) exit 1;;
    esac )
}

# Newest version X-Y of the series X in the apt sources (12: 12.9 if possible)
cuda_pick_version() {
  apt-cache search --names-only "^cuda-compiler-$1-[0-9]+\$" 2>/dev/null | awk '{ print $1 }' \
    | sed "s/^cuda-compiler-//" | sort -t- -k2 -n | tail -1
}

# Install the CUDA compiler of series $1 in WSL from NVIDIA's apt repository; prints the path of nvcc
cuda_install() {
  local series=$1 distro pkgv t url
  command -v apt-get > /dev/null 2>&1 || { warn "没有 apt-get：请自行安装 CUDA 编译器（CUDA $series）"; return 1; }
  [ "$(uname -m)" = x86_64 ] || { warn "只支持 x86-64 的 WSL"; return 1; }
  distro=$(cuda_repo_distro) || { warn "这个 Linux 发行版没有 NVIDIA 的 CUDA 软件源，请自行安装 CUDA 编译器"; return 1; }
  pkgv=$(cuda_pick_version "$series")
  if [ -z "$pkgv" ]; then
    t=$(mktemp -d)
    url="https://developer.download.nvidia.com/compute/cuda/repos/$distro/x86_64/cuda-keyring_1.1-1_all.deb"
    say "  添加 NVIDIA 的 CUDA 软件源（$distro）" >&2
    if command -v curl > /dev/null 2>&1; then curl -fsSL -o "$t/cuda-keyring.deb" "$url"
    else wget -q -O "$t/cuda-keyring.deb" "$url"; fi || { rm -rf "$t"; warn "无法下载 $url"; return 1; }
    $sudo dpkg -i "$t/cuda-keyring.deb" >&2 || { rm -rf "$t"; return 1; }
    rm -rf "$t"
    $sudo apt-get update >&2 || { warn "apt-get update 失败"; return 1; }
    pkgv=$(cuda_pick_version "$series")
    [ -n "$pkgv" ] || { warn "NVIDIA 的 $distro 软件源中没有 CUDA $series.x"; return 1; }
  fi
  say "  安装 CUDA ${pkgv/-/.} 的编译器和运行库（不安装 Linux 驱动，约 0.5 GB）" >&2
  $sudo apt-get install -y --no-install-recommends "cuda-compiler-$pkgv" "cuda-cudart-dev-$pkgv" >&2 \
    || $sudo apt-get install -y --no-install-recommends "cuda-toolkit-$pkgv" >&2 \
    || { warn "CUDA ${pkgv/-/.} 安装失败"; return 1; }
  [ -x "$CUDA_ROOT/cuda-${pkgv/-/.}/bin/nvcc" ] || { warn "安装后没有找到 $CUDA_ROOT/cuda-${pkgv/-/.}/bin/nvcc"; return 1; }
  echo "$CUDA_ROOT/cuda-${pkgv/-/.}/bin/nvcc"
}

# Architectures (comma separated, in archs_out) for the compute capabilities $2.. among those nvcc $1 supports. A GPU
# newer than nvcc gets the PTX of the newest architecture (compiled by the driver); arch_note says so.
cuda_archs() {
  local nv=$1 sup max cc out=""
  shift
  arch_note=""; archs_out=""
  sup=$("$nv" --list-gpu-arch 2>/dev/null | sed -n 's/^compute_\([0-9]*\)$/\1/p' | sort -n)
  [ -n "$sup" ] || sup=$(printf '%s\n' 50 52 60 61 70 75 80 86)
  max=$(printf '%s\n' "$sup" | tail -1)
  for cc in "$@"; do
    if printf '%s\n' "$sup" | grep -qx "$cc"; then
      out="$out $cc"
    elif [ "$cc" -gt "$max" ]; then
      out="$out $max"
      arch_note="GPU 的计算能力 ${cc:0:${#cc}-1}.${cc: -1} 比 CUDA $(nvcc_version "$nv") 支持的更新：由驱动编译 PTX（第一次运行稍慢；装新版 CUDA 更好）"
    else
      arch_note="CUDA $(nvcc_version "$nv") 不再支持计算能力 ${cc:0:${#cc}-1}.${cc: -1} 的 GPU"
    fi
  done
  archs_out=$(printf '%s\n' $out | sort -un | paste -sd, -)
  [ -n "$archs_out" ]
}

# NVCCFLAGS needed for the host compiler ("" if none); fails if nvcc accepts none of them
nvcc_hostflags() {
  local nv=$1 a=$2 t v
  t=$(mktemp -d)
  printf '__global__ void k(int* p) { *p = 1; }\nint main() { k<<<1, 1>>>(nullptr); return 0; }\n' > "$t/t.cu"
  if "$nv" -std=c++17 -gencode "arch=compute_$a,code=sm_$a" -c "$t/t.cu" -o "$t/t.o" > "$t/err" 2>&1; then
    rm -rf "$t"; return 0
  fi
  for v in 15 14 13 12 11 10 9; do
    command -v "g++-$v" > /dev/null 2>&1 || continue
    if "$nv" -std=c++17 -ccbin "g++-$v" -gencode "arch=compute_$a,code=sm_$a" -c "$t/t.cu" -o "$t/t.o" > /dev/null 2>&1; then
      echo "-ccbin g++-$v"; rm -rf "$t"; return 0
    fi
  done
  if "$nv" -std=c++17 -allow-unsupported-compiler -gencode "arch=compute_$a,code=sm_$a" -c "$t/t.cu" -o "$t/t.o" > /dev/null 2>&1; then
    echo "-allow-unsupported-compiler"; rm -rf "$t"; return 0
  fi
  sed -n 1,6p "$t/err" >&2
  rm -rf "$t"
  return 1
}

# Decide and prepare: fills gpu_cfg, gpu_found, gpu_note
gpu_setup() {
  local nv="" series ccmin archs flags nvv why
  gpu_cfg=(); gpu_found=no; gpu_note=""; arch_note=""
  if [ "$gpu" = no ]; then
    gpu_note="没有启用 GPU（--gpu no）"
    return 0
  fi
  if gpu_query; then
    gpu_found=yes
    say "  NVIDIA GPU：$(printf '%s\n' "$gpu_list" | awk -F', *' '{ printf "%s%s（计算能力 %s，%s）", (NR > 1 ? "；" : ""), $1, $2, $4 }')"
    say "  驱动 $gpu_driver${gpu_drv_cuda:+，支持 CUDA $gpu_drv_cuda}"
  else
    if [ "$wsl" = yes ] && [ ! -e "$WSL_LIB/libcuda.so.1" ]; then
      why="WSL 中没有 NVIDIA GPU（如果电脑有 NVIDIA 显卡：在 Windows 中更新 NVIDIA 驱动，并运行 wsl --update）"
    else
      why="没有检测到 NVIDIA GPU"
    fi
    if [ "$gpu" = auto ]; then
      gpu_note="$why，只使用 CPU"
      return 0
    fi
    warn "--gpu yes：$why；仍然编译 GPU 版本（用于其他电脑）"
  fi

  # CUDA compiler
  ccmin=$(printf '%s\n' $gpu_ccs | head -1)
  nv=$(nvcc_find) || nv=""
  if [ -n "$nv" ]; then
    nvv=$(nvcc_version "$nv") || nvv="?"
    say "  CUDA 编译器：$nv（CUDA $nvv）"
    if [ "$gpu_found" = yes ] && [ -n "$gpu_drv_cuda" ] && ! vge "$gpu_drv_cuda" "${nvv%%.*}.0"; then
      warn "  这个 CUDA $nvv 需要更新的 NVIDIA 驱动（现在的驱动支持到 CUDA $gpu_drv_cuda）：请更新驱动"
    fi
  elif [ "$gpu_found" = yes ] && [ "$wsl" = yes ] && [ "$deps" = yes ]; then
    if series=$(cuda_series "${ccmin:-75}" "$gpu_drv_cuda"); then
      nv=$(cuda_install "$series") || nv=""
    else
      warn "  NVIDIA 驱动太旧（支持到 CUDA ${gpu_drv_cuda:-?}），需要支持 CUDA 12 以上的驱动：请在 Windows 中更新 NVIDIA 驱动后重新安装"
    fi
  fi
  if [ -z "$nv" ]; then
    if [ "$gpu" = yes ]; then
      die "--gpu yes：没有 CUDA 编译器 nvcc。WSL 中会自动安装（需要网络和 apt）；其他 Linux 请先安装 CUDA Toolkit"
    fi
    if [ "$wsl" = yes ]; then
      gpu_note="检测到 NVIDIA GPU，但没有安装 CUDA 编译器，只使用 CPU（联网后重新运行安装程序即可启用 GPU）"
    else
      gpu_note="检测到 NVIDIA GPU，但没有 CUDA 编译器 nvcc，只使用 CPU（安装 CUDA Toolkit 后重新运行 gui/install.sh）"
    fi
    return 0
  fi

  # Architectures
  if [ -n "$cuda_arch" ]; then
    archs=$cuda_arch
  elif [ -n "$gpu_ccs" ]; then
    archs=""
    cuda_archs "$nv" $gpu_ccs && archs=$archs_out
    [ -n "$arch_note" ] && warn "  $arch_note"
    if [ -z "$archs" ]; then
      [ "$gpu" = yes ] && die "--gpu yes：$arch_note"
      gpu_note="$arch_note，只使用 CPU"
      return 0
    fi
  else      # no GPU here, or a driver without compute_cap: the common GPUs
    archs=86
    cuda_archs "$nv" 61 75 80 86 89 120 && archs=$archs_out
  fi
  if ! flags=$(nvcc_hostflags "$nv" "${archs##*,}"); then
    [ "$gpu" = yes ] && die "--gpu yes：nvcc 无法编译（主机编译器不兼容？）"
    gpu_note="nvcc 无法编译（主机编译器不兼容），只使用 CPU"
    return 0
  fi
  gpu_cfg=(--enable-cuda NVCC="$nv" CUDA_ARCH="$archs")
  [ -n "$flags" ] && gpu_cfg+=(NVCCFLAGS="$flags")
  say "  编译 GPU 代码：计算能力 ${archs}${flags:+（$flags）}"
  return 0
}
