#!/bin/bash
# Build-system check of the CUDA build without the CUDA toolkit: configure --enable-cuda with stand-ins for nvcc
# (host code compiled by clang) and libcudart (no device), build nucmer, check that the CUDA engine is linked in
# (nucmer --features, --gpu-info) and that --gpu without a device falls back to the CPU with the same results.
#   usage: cuda_build_check.sh SRC_DIR WORK_DIR [GENOME_A GENOME_B]     (exit 77: no clang)
set -u
S=$(cd "$1" && pwd); W=$2; GA=${3:-}; GB=${4:-}
command -v clang++ > /dev/null 2>&1 || { echo "SKIP: no clang++"; exit 77; }
mkdir -p "$W"; W=$(cd "$W" && pwd)
T="$W/toolkit"
mkdir -p "$T/bin" "$T/include" "$T/lib64"
cp "$S/gpu_tests/cuda_stub/nvcc" "$T/bin/nvcc"
cp "$S/gpu_tests/cuda_stub/cuda_runtime.h" "$T/include/"
cc -shared -fPIC -o "$T/lib64/libcudart.so" "$S/gpu_tests/cuda_stub/cudart_stub.c" || { echo "FAIL: stub runtime"; exit 1; }
fail=0
ok() { echo "ok   $*"; }
bad() { echo "FAIL $*"; fail=1; }
B="$W/build"
mkdir -p "$B"
export FAKE_NVCC_LOG="$W/nvcc.log"
: > "$FAKE_NVCC_LOG"
( cd "$B" && "$S/configure" --enable-cuda --with-cuda="$T" CUDA_ARCH=75,86,89 --disable-python-binding --disable-perl-binding \
    > configure.log 2>&1 ) || { bad "configure --enable-cuda"; tail -5 "$B/configure.log"; exit 1; }
grep -q "CUDA enabled: NVCC=$T/bin/nvcc, architectures: 75,86,89" "$B/configure.log" && ok "configure: CUDA enabled for 75,86,89" \
  || bad "configure: CUDA line"
# (a source checkout generates the command line headers with yaggo; a release has them)
( cd "$B" && { [ -e "$S/src/umd/nucmer_cmdline.hpp" ] || make src/umd/nucmer_cmdline.hpp; } && make -j"${JOBS:-4}" nucmer ) \
  > "$B/make.log" 2>&1 || { bad "make nucmer"; grep -m5 error "$B/make.log"; exit 1; }
grep -q -- "-gencode arch=compute_75,code=sm_75 -gencode arch=compute_86,code=sm_86 -gencode arch=compute_89,code=sm_89 -gencode arch=compute_89,code=compute_89" "$FAKE_NVCC_LOG" \
  && ok "nvcc called with the native code of each architecture and the PTX of the newest" || bad "nvcc arguments: $(cat "$FAKE_NVCC_LOG")"
"$B/nucmer" --features | grep -q "^gpu: cuda" && ok "nucmer --features: gpu: cuda" || bad "nucmer --features"
info=$("$B/nucmer" --gpu-info)
echo "$info" | grep -q "^cuda-runtime: 12.9" && echo "$info" | grep -q "^devices: 0" && echo "$info" | grep -q "^error: cudaErrorNoDevice" \
  && ok "nucmer --gpu-info without a device: $(echo "$info" | tr '\n' ' ')" || bad "nucmer --gpu-info: $info"
if [ -n "$GA" ]; then
  "$B/nucmer" -p "$W/cpu" "$GA" "$GB" 2> /dev/null
  "$B/nucmer" --gpu -p "$W/gpu" "$GA" "$GB" 2> "$W/gpu.err"
  grep -q "Warning: GPU acceleration disabled: no CUDA device found" "$W/gpu.err" \
    && cmp -s <(tail -n +2 "$W/cpu.delta" | sort) <(tail -n +2 "$W/gpu.delta" | sort) \
    && ok "--gpu without a device: warning, CPU results" || bad "--gpu without a device: $(cat "$W/gpu.err")"
fi
exit $fail
