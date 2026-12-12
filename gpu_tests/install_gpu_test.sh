#!/bin/bash
# Test of the GPU part of the installer (gui/gpu_setup.sh) with stand-ins for nvidia-smi, nvcc, apt-get, apt-cache,
# dpkg, curl and sudo: which CUDA is installed in WSL for which GPU and driver (never a Linux driver), which
# architectures are compiled, the host compiler fallback, and what happens without GPU, compiler or recent driver.
#   usage: install_gpu_test.sh SRC_DIR
S=$(cd "$1" && pwd)
W=$(mktemp -d)
trap 'rm -rf "$W"' EXIT
fails=0; n=0
check() { n=$((n + 1)); if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; echo "     log: $(tr '\n' ' ' < "$W/log")"; echo "     cfg: ${gpu_cfg[*]} | note: $gpu_note"; fails=$((fails + 1)); fi; }

# ---- stand-ins
M="$W/mock"; mkdir -p "$M"
cat > "$M/nvidia-smi" <<'X'
#!/bin/bash
[ -n "$MOCK_GPUS" ] || exit 9
case "$*" in
  *compute_cap*) [ -n "$MOCK_NO_CC" ] && exit 2; printf '%s\n' "$MOCK_GPUS";;
  *--query-gpu*) printf '%s\n' "$MOCK_GPUS" | awk -F', *' '{ print $1 ", " $3 ", " $4 }';;
  *) echo "| NVIDIA-SMI 575.57  Driver Version: x  CUDA Version: $MOCK_DRV_CUDA |";;
esac
X
cat > "$W/nvcc.mock" <<'X'
#!/bin/bash
echo "nvcc $*" >> "$MOCK_LOG"
case "$*" in
  *--version*) echo "Cuda compilation tools, release ${MOCK_NVCC_VERSION:-12.9}, V0"; exit 0;;
  *--list-gpu-arch*) printf 'compute_%s\n' ${MOCK_NVCC_ARCHS:-50 52 53 60 61 62 70 72 75 80 86 87 89 90 100 120}; exit 0;;
esac
if [ "$MOCK_NVCC_HOST" = reject ]; then
  case "$*" in *-allow-unsupported-compiler*) ;; *) echo "error -- unsupported GNU version!" >&2; exit 1;; esac
fi
out=; while [ $# -gt 0 ]; do [ "$1" = -o ] && out=$2; shift; done
: > "$out"
X
cat > "$M/apt-get" <<'X'
#!/bin/bash
echo "apt-get $*" >> "$MOCK_LOG"
if [ "$1" = install ]; then
  for p in "$@"; do
    case "$p" in nvidia-*|cuda-drivers*|*-driver*) echo "DRIVER PACKAGE $p" >> "$MOCK_LOG";; esac
    case "$p" in cuda-compiler-*) v=${p#cuda-compiler-}; mkdir -p "$GENOASTRA_CUDA_ROOT/cuda-${v/-/.}/bin"
                                  cp "$MOCK_NVCC_SRC" "$GENOASTRA_CUDA_ROOT/cuda-${v/-/.}/bin/nvcc";; esac
  done
fi
exit 0
X
cat > "$M/apt-cache" <<'X'
#!/bin/bash
[ -e "$MOCK_STATE/repo" ] || [ -n "$MOCK_REPO_PRESET" ] || exit 0
pat=$3; series=$(echo "$pat" | sed 's/^\^cuda-compiler-\([0-9]*\)-.*/\1/')
for v in $MOCK_REPO; do case "$v" in "$series"-*) echo "cuda-compiler-$v - CUDA compiler";; esac; done
X
cat > "$M/dpkg" <<'X'
#!/bin/bash
echo "dpkg $*" >> "$MOCK_LOG"; touch "$MOCK_STATE/repo"
X
cat > "$M/curl" <<'X'
#!/bin/bash
echo "curl $*" >> "$MOCK_LOG"; out=; while [ $# -gt 0 ]; do [ "$1" = -o ] && out=$2; shift; done; : > "$out"
X
cat > "$M/sudo" <<'X'
#!/bin/bash
"$@"
X
chmod +x "$M"/* "$W/nvcc.mock"

# Each scenario runs gpu_setup in a fresh shell-like state
scenario() {   # name, then variables
  rm -rf "$W/cuda" "$W/state" "$W/wsllib"; mkdir -p "$W/cuda" "$W/state" "$W/wsllib"
  : > "$W/log"
  export MOCK_LOG="$W/log" MOCK_STATE="$W/state" GENOASTRA_CUDA_ROOT="$W/cuda" MOCK_NVCC_SRC="$W/nvcc.mock"
  printf 'ID=ubuntu\nVERSION_ID="24.04"\n' > "$W/os-release"
  unset MOCK_GPUS MOCK_DRV_CUDA MOCK_NO_CC MOCK_NVCC_VERSION MOCK_NVCC_ARCHS MOCK_NVCC_HOST MOCK_REPO MOCK_REPO_PRESET
  WSL_LIB="$W/wsllib"; CUDA_ROOT="$W/cuda"; OS_RELEASE="$W/os-release"
  gpu=auto; deps=yes; wsl=yes; cuda_arch=""; sudo=sudo
  PATH="$M:/usr/bin:/bin"
}
say() { :; }; warn() { echo "$*" >> "$W/log"; }; die() { echo "DIE $*" >> "$W/log"; return 99; }
. "$S/gui/gpu_setup.sh"
put_nvcc() { mkdir -p "$W/cuda/cuda-$1/bin"; cp "$W/nvcc.mock" "$W/cuda/cuda-$1/bin/nvcc"; }

# 1. WSL, RTX 4070 (8.9), driver supports CUDA 12.9, no compiler: CUDA 12.9 compiler installed from the repository
scenario; touch "$W/wsllib/libcuda.so.1"
export MOCK_GPUS="NVIDIA GeForce RTX 4070, 8.9, 576.80, 12282 MiB" MOCK_DRV_CUDA=12.9 MOCK_REPO="12-8 12-9 13-0 13-5"
gpu_setup
check "WSL, RTX 4070, driver CUDA 12.9: GPU found" '[ "$gpu_found" = yes ]'
check "NVIDIA repository of Ubuntu 24.04 added (cuda-keyring)" 'grep -q "repos/ubuntu2404/x86_64/cuda-keyring_1.1-1_all.deb" "$W/log" && grep -q "dpkg -i" "$W/log"'
check "CUDA 12.9 compiler and runtime installed, no driver package" 'grep -q "apt-get install -y --no-install-recommends cuda-compiler-12-9 cuda-cudart-dev-12-9" "$W/log" && ! grep -q "DRIVER PACKAGE" "$W/log"'
check "configure: --enable-cuda with the installed nvcc, CUDA_ARCH=89" '[ "${gpu_cfg[*]}" = "--enable-cuda NVCC=$W/cuda/cuda-12.9/bin/nvcc CUDA_ARCH=89" ]'

# 2. WSL, RTX 5080 (12.0), driver supports CUDA 13.1: newest CUDA 13 of the repository
scenario; touch "$W/wsllib/libcuda.so.1"
export MOCK_GPUS="NVIDIA GeForce RTX 5080, 12.0, 591.44, 16303 MiB" MOCK_DRV_CUDA=13.1 MOCK_REPO="12-8 12-9 13-0 13-1 13-5"
gpu_setup
check "WSL, RTX 5080, driver CUDA 13.1: CUDA 13.5 (newest 13.x), CUDA_ARCH=120" 'grep -q "install -y --no-install-recommends cuda-compiler-13-5 cuda-cudart-dev-13-5" "$W/log" && [ "${gpu_cfg[*]}" = "--enable-cuda NVCC=$W/cuda/cuda-13.5/bin/nvcc CUDA_ARCH=120" ]'

# 3. WSL, GTX 1080 (6.1) and RTX 3060 (8.6), driver CUDA 13.0: CUDA 12 (the last for Pascal), both architectures
scenario; touch "$W/wsllib/libcuda.so.1"
export MOCK_GPUS="NVIDIA GeForce GTX 1080, 6.1, 581.15, 8192 MiB
NVIDIA GeForce RTX 3060, 8.6, 581.15, 12288 MiB" MOCK_DRV_CUDA=13.0 MOCK_REPO="12-9 13-0"
gpu_setup
check "WSL, GTX 1080 + RTX 3060: CUDA 12.9 for Pascal, CUDA_ARCH=61,86" 'grep -q "cuda-compiler-12-9" "$W/log" && [ "${gpu_cfg[*]}" = "--enable-cuda NVCC=$W/cuda/cuda-12.9/bin/nvcc CUDA_ARCH=61,86" ]'

# 4. Driver too old for CUDA 12: nothing installed, CPU only, advice to update the driver
scenario; touch "$W/wsllib/libcuda.so.1"
export MOCK_GPUS="NVIDIA GeForce RTX 2060, 7.5, 472.12, 6144 MiB" MOCK_DRV_CUDA=11.4 MOCK_REPO="12-9 13-0"
gpu_setup
check "driver for CUDA 11.4: nothing installed, CPU only, update the driver" '[ ${#gpu_cfg[@]} -eq 0 ] && ! grep -q "apt-get install" "$W/log" && grep -q "驱动太旧" "$W/log" && [ -n "$gpu_note" ]'

# 5. WSL without the GPU of Windows: CPU only, advice (driver, wsl --update)
scenario; export MOCK_GPUS=""
gpu_setup
check "WSL without GPU: CPU only, advice to update the driver and WSL" '[ ${#gpu_cfg[@]} -eq 0 ] && [ "$gpu_found" = no ] && echo "$gpu_note" | grep -q "wsl --update"'

# 6. Linux with nvcc already there: nothing installed, the GPU architecture
scenario; wsl=no; put_nvcc 12.6; export MOCK_NVCC_VERSION=12.6
export MOCK_GPUS="NVIDIA RTX A6000, 8.6, 560.35, 49140 MiB" MOCK_DRV_CUDA=12.6
gpu_setup
check "Linux with CUDA 12.6 installed: no apt, CUDA_ARCH=86" '! grep -q apt-get "$W/log" && [ "${gpu_cfg[*]}" = "--enable-cuda NVCC=$W/cuda/cuda-12.6/bin/nvcc CUDA_ARCH=86" ]'

# 7. --gpu yes without GPU: the common architectures nvcc supports
scenario; wsl=no; gpu=yes; put_nvcc 12.9; export MOCK_GPUS=""
gpu_setup
check "--gpu yes without GPU: built for 61,75,80,86,89,120" '[ "${gpu_cfg[*]}" = "--enable-cuda NVCC=$W/cuda/cuda-12.9/bin/nvcc CUDA_ARCH=61,75,80,86,89,120" ]'

# 8. Host compiler refused by nvcc: -allow-unsupported-compiler
scenario; wsl=no; put_nvcc 12.4; export MOCK_NVCC_VERSION=12.4 MOCK_NVCC_HOST=reject
export MOCK_GPUS="NVIDIA GeForce RTX 4090, 8.9, 560.35, 24564 MiB" MOCK_DRV_CUDA=12.6
gpu_setup
check "host compiler refused: NVCCFLAGS=-allow-unsupported-compiler" '[ "${gpu_cfg[*]}" = "--enable-cuda NVCC=$W/cuda/cuda-12.4/bin/nvcc CUDA_ARCH=89 NVCCFLAGS=-allow-unsupported-compiler" ]'

# 9. GPU newer than the installed CUDA: PTX of the newest architecture
scenario; wsl=no; put_nvcc 12.4; export MOCK_NVCC_VERSION=12.4 MOCK_NVCC_ARCHS="50 60 61 70 75 80 86 89 90"
export MOCK_GPUS="NVIDIA GeForce RTX 5090, 12.0, 576.02, 32607 MiB" MOCK_DRV_CUDA=12.9
gpu_setup
check "RTX 5090 with CUDA 12.4: compiled for 90 (PTX for the driver), with a note" '[ "${gpu_cfg[*]}" = "--enable-cuda NVCC=$W/cuda/cuda-12.4/bin/nvcc CUDA_ARCH=90" ] && grep -q "由驱动编译 PTX" "$W/log"'

# 10. Driver without the compute_cap field: common architectures
scenario; wsl=no; put_nvcc 12.9; export MOCK_NO_CC=1 MOCK_GPUS="NVIDIA GeForce RTX 3070, 8.6, 512.15, 8192 MiB" MOCK_DRV_CUDA=12.0
gpu_setup
check "driver without compute_cap: common architectures" 'echo "${gpu_cfg[*]}" | grep -q "CUDA_ARCH=61,75,80,86,89,120"'

# 11. --gpu no, --cuda-arch override
scenario; gpu=no; gpu_setup
check "--gpu no: nothing" '[ ${#gpu_cfg[@]} -eq 0 ] && [ ! -s "$W/log" ]'
scenario; wsl=no; put_nvcc 12.9; cuda_arch=75,86; export MOCK_GPUS="NVIDIA GeForce RTX 3060, 8.6, 560.35, 12288 MiB" MOCK_DRV_CUDA=12.6
gpu_setup
check "--cuda-arch 75,86 used as given" 'echo "${gpu_cfg[*]}" | grep -q "CUDA_ARCH=75,86$"'

# 12. Debian 12 repository name; no network (download fails): CPU only
scenario; touch "$W/wsllib/libcuda.so.1"; printf 'ID=debian\nVERSION_ID="12"\n' > "$W/os-release"
printf '#!/bin/bash\necho "curl $*" >> "$MOCK_LOG"; exit 6\n' > "$M/curl.fail"; mv "$M/curl" "$M/curl.ok"; mv "$M/curl.fail" "$M/curl"; chmod +x "$M/curl"
export MOCK_GPUS="NVIDIA GeForce RTX 4060, 8.9, 576.80, 8188 MiB" MOCK_DRV_CUDA=12.9 MOCK_REPO="12-9"
gpu_setup
mv "$M/curl.ok" "$M/curl"
check "Debian 12 repository, download failing: CPU only, rerun the installer later" 'grep -q "repos/debian12/x86_64/" "$W/log" && [ ${#gpu_cfg[@]} -eq 0 ] && echo "$gpu_note" | grep -q "重新运行安装程序"'

# 13. The installer runs with set -e -o pipefail: gpu_setup must not stop it in the cases without GPU
for c in old-driver no-gpu newer-gpu no-network; do
  scenario; touch "$W/wsllib/libcuda.so.1"
  case $c in
    old-driver) export MOCK_GPUS="NVIDIA GeForce RTX 2060, 7.5, 472.12, 6144 MiB" MOCK_DRV_CUDA=11.4;;
    no-gpu) rm -f "$W/wsllib/libcuda.so.1"; export MOCK_GPUS="";;
    newer-gpu) wsl=no; put_nvcc 12.4; export MOCK_NVCC_VERSION=12.4 MOCK_NVCC_ARCHS="61 75 86 89 90" \
                 MOCK_GPUS="NVIDIA GeForce RTX 5090, 12.0, 576.02, 32607 MiB" MOCK_DRV_CUDA=12.9;;
    no-network) export MOCK_GPUS="NVIDIA GeForce RTX 4060, 8.9, 576.80, 8188 MiB" MOCK_DRV_CUDA=12.9 MOCK_REPO="12-9"
                printf '#!/bin/bash\nexit 6\n' > "$M/curl"; chmod +x "$M/curl";;
  esac
  out=$( set -e -o pipefail; gpu_setup; echo "done ${gpu_cfg[*]}" ) || out="stopped"
  check "set -e -o pipefail ($c): the installer goes on" '[ "${out#done}" != "$out" ]'
done

echo "$((n - fails)) / $n passed"
[ $fails = 0 ]
