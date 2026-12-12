#!/bin/bash
# Compile check of the CUDA engine (src/gpu/gpu_engine_cuda.cu) with clang, without the CUDA toolkit: the device
# code to PTX for several GPU generations, the host code to an object file, against a minimal stand-in of the CUDA
# runtime header (gpu_tests/cuda_stub). Real builds use nvcc (configure --enable-cuda); this only catches errors in
# the source on machines without a GPU.   usage: cuda_compile_check.sh   (exit 77: no clang)
SRC=$(cd "$(dirname "$0")/.." && pwd)
CLANG=${CLANG:-clang++}
command -v "$CLANG" > /dev/null 2>&1 || { echo "SKIP: no clang++"; exit 77; }
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
inc=(-I"$SRC/gpu_tests/cuda_stub" -I"$SRC/include" -I"$SRC" -I"$SRC/src/gpu")
fail=0
for arch in ${CUDA_CHECK_ARCHS:-sm_61 sm_75 sm_86 sm_89}; do
  if "$CLANG" -x cuda --cuda-device-only -nocudainc -nocudalib --cuda-gpu-arch=$arch -std=c++17 -O2 "${inc[@]}" \
       -Xclang -target-feature -Xclang +ptx78 \
       -Wno-unknown-cuda-version -S "$SRC/src/gpu/gpu_engine_cuda.cu" -o "$out/$arch.ptx" 2> "$out/err"; then
    echo "ok   device code for $arch ($(grep -c '^.entry\|\.entry ' "$out/$arch.ptx") kernels)"
  else
    echo "FAIL device code for $arch"; head -30 "$out/err"; fail=1
  fi
done
if "$CLANG" -x cuda --cuda-host-only -nocudainc -nocudalib --cuda-gpu-arch=sm_86 -std=c++17 -O2 -Wall "${inc[@]}" \
     -Wno-unknown-cuda-version -Wno-unused-function -c "$SRC/src/gpu/gpu_engine_cuda.cu" -o "$out/host.o" 2> "$out/err"; then
  echo "ok   host code"
  [ -s "$out/err" ] && { echo "     warnings:"; head -20 "$out/err"; }
else
  echo "FAIL host code"; head -30 "$out/err"; fail=1
fi
exit $fail
