#!/usr/bin/env bash
# Self test of nucmer --gpu on this machine.
#
# Generates synthetic genomes, runs nucmer on the CPU and on the GPU(s) in
# several modes, and checks that the alignments are identical. With
# --gpu-check, every alignment computed on the GPU is also recomputed on
# the CPU and compared.
#
# Usage: gpu_selftest.sh [path/to/nucmer] [REF_LEN] [GPU_DEVICES]
#   e.g. gpu_selftest.sh ./nucmer 3000000 0,1

set -u
NUCMER=${1:-nucmer}
REF_LEN=${2:-3000000}
DEVICES=${3:-}
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=$(mktemp -d "${TMPDIR:-/tmp}/nucmer_gpu_test.XXXXXX")
DEV_OPT=()
[ -n "$DEVICES" ] && DEV_OPT=(--gpu-devices "$DEVICES")
GPU_FLAG=${GPU_FLAG:---gpu}   # GPU_FLAG=--gpu-emulate tests the GPU code path on the CPU

echo "nucmer: $NUCMER"
echo "work dir: $WORK"
command -v nvidia-smi > /dev/null && nvidia-smi --query-gpu=index,name,memory.total,driver_version --format=csv,noheader

python3 "$HERE/gen_test_genomes.py" "$WORK/close" "$REF_LEN" 0.01 1 || exit 1
python3 "$HERE/gen_test_genomes.py" "$WORK/div" "$REF_LEN" 0.06 2 || exit 1

fail=0
run_case() {
  local name=$1 data=$2; shift 2
  local t0 t1 t2
  t0=$(date +%s.%N)
  "$NUCMER" "$@" -t 8 -p "$WORK/cpu" "$WORK/$data.ref.fa" "$WORK/$data.qry.fa" 2> "$WORK/cpu.err" || { echo "FAIL $name: CPU run failed"; cat "$WORK/cpu.err"; fail=1; return; }
  t1=$(date +%s.%N)
  "$NUCMER" "$@" $GPU_FLAG --gpu-check --gpu-stats "${DEV_OPT[@]}" -p "$WORK/gpu" "$WORK/$data.ref.fa" "$WORK/$data.qry.fa" 2> "$WORK/gpu.err" || { echo "FAIL $name: GPU run failed"; cat "$WORK/gpu.err"; fail=1; return; }
  t2=$(date +%s.%N)
  python3 "$HERE/norm_delta.py" "$WORK/cpu.delta" > "$WORK/cpu.norm"
  python3 "$HERE/norm_delta.py" "$WORK/gpu.delta" > "$WORK/gpu.norm"
  local nrec checkf
  nrec=$(grep -c "^>" "$WORK/cpu.norm")
  checkf=$(grep -o "check failures [0-9]*" "$WORK/gpu.err" | awk '{s += $3} END {print s + 0}')
  if grep -q "Warning" "$WORK/gpu.err"; then
    echo "WARN $name:"; grep "Warning" "$WORK/gpu.err" | head -5
  fi
  if cmp -s "$WORK/cpu.norm" "$WORK/gpu.norm" && [ "$checkf" = "0" ]; then
    printf "PASS %-28s %6d alignments  cpu(-t 8) %6.1fs  gpu(+check) %6.1fs\n" "$name" "$nrec" "$(awk -v a="$t0" -v b="$t1" 'BEGIN{print b-a}')" "$(awk -v a="$t1" -v b="$t2" 'BEGIN{print b-a}')"
  else
    echo "FAIL $name: outputs differ (check failures: $checkf). See $WORK"
    fail=1
  fi
}

run_case "close default"        close
run_case "close --mum"          close --mum
run_case "close --maxmatch"     close --maxmatch
run_case "div default"          div
run_case "div --maxmatch -l 15" div --maxmatch -l 15
run_case "div --nooptimize"     div --nooptimize
run_case "div -b 500 -c 40"     div -b 500 -c 40

echo
grep "GPU stats\|using" "$WORK/gpu.err"
if [ $fail = 0 ]; then
  echo "ALL TESTS PASSED"
  rm -rf "$WORK"
else
  echo "SOME TESTS FAILED (files kept in $WORK)"
fi
exit $fail
