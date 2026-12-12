#!/usr/bin/env bash
# Compare nucmer CPU vs GPU on your own data: run time and identical output.
#
# Usage: benchmark.sh REF.fa QRY.fa [CPU_THREADS] [extra nucmer options...]
#   e.g. benchmark.sh hg38_chr1.fa panTro6_chr1.fa 32 --maxmatch
#
# Environment: NUCMER (default: nucmer in PATH), GPU_DEVICES (e.g. 0,1)

set -u
REF=$1; QRY=$2; THREADS=${3:-16}; shift 3 2> /dev/null || shift $#
NUCMER=${NUCMER:-nucmer}
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${OUT:-bench_$(date +%Y%m%d_%H%M%S)}
mkdir -p "$OUT"
DEV_OPT=()
[ -n "${GPU_DEVICES:-}" ] && DEV_OPT=(--gpu-devices "$GPU_DEVICES")
# GNU time if installed (peak memory), else the bash time keyword
timed() {
  local out=$1; shift
  if [ -x /usr/bin/time ]; then
    /usr/bin/time -v "$@" 2> "$out"
  else
    local TIMEFORMAT="	Elapsed (wall clock) time: %R s"
    { time "$@" 2> "$out" ; } 2>> "$out"
  fi
}

echo "== CPU: $NUCMER -t $THREADS $*"
timed "$OUT/cpu.time" "$NUCMER" -t "$THREADS" "$@" -p "$OUT/cpu" "$REF" "$QRY"
grep -E "Elapsed|Maximum resident" "$OUT/cpu.time"

echo "== GPU: $NUCMER --gpu --gpu-stats $*"
timed "$OUT/gpu.time" "$NUCMER" --gpu --gpu-stats "${DEV_OPT[@]}" "$@" -p "$OUT/gpu" "$REF" "$QRY"
grep -E "nucmer: using|GPU stats|Warning|Elapsed|Maximum resident" "$OUT/gpu.time"

python3 "$HERE/norm_delta.py" "$OUT/cpu.delta" > "$OUT/cpu.norm"
python3 "$HERE/norm_delta.py" "$OUT/gpu.delta" > "$OUT/gpu.norm"
if cmp -s "$OUT/cpu.norm" "$OUT/gpu.norm"; then
  echo "== Output: IDENTICAL ($(grep -c '^>' "$OUT/cpu.norm") alignments)"
else
  echo "== Output: DIFFERENT, please report (files in $OUT)"
  exit 1
fi
