#!/bin/bash
# The GPU code paths under the constraints of a GPU of Windows (WDDM driver model, also used from WSL 2), on the CPU
# emulation of the GPU engine (nucmer --gpu-emulate; the same scheduling code as the CUDA engine):
#   - kernel run time limit: the alignment launches are cut to the target duration (--gpu-kernel-ms)
#   - small device memory: the index does not fit (matching on the CPU, alignments on the GPU), or the query
#     sequences do not fit (their alignments on the CPU)
#   - a device failing (like a kernel stopped by the Windows watchdog): turned off, one message, the CPU goes on
#   - mumsyn gpu-test: identical results; failures reported
# In every case the alignments must be identical to the CPU ones.
#   usage: gpu_windows_test.sh BUILD_DIR REF.fa QRY.fa WORK_DIR
B=$1; R=$2; Q=$3; W=$4
mkdir -p "$W"
fails=0; n=0
ok()  { n=$((n + 1)); echo "ok   $*"; }
bad() { n=$((n + 1)); fails=$((fails + 1)); echo "FAIL $*"; }
canon() {   # alignment records of a delta file, in a canonical order
  python3 - "$1" <<'X'
import sys
recs, hdr, cur = [], None, None
with open(sys.argv[1]) as f:
    f.readline(); f.readline()
    for line in f:
        line = line.rstrip("\n")
        if line.startswith(">"): hdr = line
        elif cur is None:
            if len(line.split()) == 7: cur = [hdr, line]
        else:
            cur.append(line)
            if line == "0": recs.append("\n".join(cur)); cur = None
print("\n".join(sorted(recs)))
X
}
"$B/nucmer" -t 4 -p "$W/cpu" "$R" "$Q" || { echo "FAIL CPU nucmer"; exit 1; }
canon "$W/cpu.delta" > "$W/cpu.canon"
[ -s "$W/cpu.canon" ] || { echo "FAIL no alignment"; exit 1; }
run() {     # name, what, env..., then -- nucmer options
  local name=$1 what=$2; shift 2
  local envs=()
  while [ "$1" != -- ]; do envs+=("$1"); shift; done; shift
  env "${envs[@]}" "$B/nucmer" -t 4 --gpu-emulate --gpu-stats "$@" -p "$W/$name" "$R" "$Q" 2> "$W/$name.err"
  canon "$W/$name.delta" > "$W/$name.canon"
  if cmp -s "$W/cpu.canon" "$W/$name.canon"; then ok "$what: same alignments as the CPU"; else bad "$what: alignments differ"; fi
}
stat() { sed -n "s/.*$2 \([0-9]*\).*/\1/p" "$W/$1.err" | head -1; }

run base "emulated GPU" --
base_launches=$(stat base "alignment kernel launches")
run limit "launches limited to 1 ms" -- --gpu-kernel-ms 1
lim_launches=$(stat limit "alignment kernel launches")
[ "${lim_launches:-0}" -gt $((2 * ${base_launches:-0})) ] && ok "kernel time limit: $lim_launches launches instead of $base_launches" \
  || bad "kernel time limit: $lim_launches launches (without limit $base_launches)"
run tdr "GPU with a kernel time limit (automatic 250 ms)" MUMMER_GPU_EMU_TIMEOUT=1 --
run nomem "index larger than the GPU memory" MUMMER_GPU_EMU_MEM=4M --
grep -q "not enough memory for the index" "$W/nomem.err" && [ "$(stat nomem "match calls")" = 0 ] && [ "$(stat nomem "alignments on GPU")" -gt 0 ] \
  && ok "index larger than the GPU memory: matching on the CPU, alignments on the GPU, one message" \
  || bad "index larger than the GPU memory: $(head -3 "$W/nomem.err")"
# the budget applies to the query sequences on the GPU at the same time (threads): just above the index, and
# up to 3 tries, so that the result does not depend on how the threads happen to overlap
for try in 1 2 3; do
  run lowmem "little GPU memory left for the query sequences" MUMMER_GPU_EMU_MEM=20M --
  [ "$(stat lowmem "alignments on GPU")" -lt "$(stat base "alignments on GPU")" ] && break
done
[ "$(stat lowmem "alignments on GPU")" -lt "$(stat base "alignments on GPU")" ] \
  && ok "query sequences beyond the memory budget: their alignments on the CPU ($(stat lowmem "alignments on GPU") on the GPU instead of $(stat base "alignments on GPU"))" \
  || bad "memory budget of the query sequences not applied"
for f in dp:3 match:2 query:2; do
  k=${f%%:*}
  run "fail_$k" "device failing during the $k step" MUMMER_GPU_EMU_FAIL=$f --
  nmsg=$(grep -c "stopped working: emulated device failure" "$W/fail_$k.err")
  [ "$nmsg" = 2 ] && grep -q "no GPU left, the rest runs on the CPU" "$W/fail_$k.err" && ! grep -q "alignment batch failed" "$W/fail_$k.err" \
    && ok "device failing during the $k step: one message per device, the CPU goes on" \
    || bad "device failing during the $k step: messages: $(cat "$W/fail_$k.err" | head -5)"
done
if "$B/nucmer" --gpu-info | grep -q "^gpu: \(no\|cuda\)"; then ok "nucmer --gpu-info: $("$B/nucmer" --gpu-info | head -1)"; else bad "nucmer --gpu-info"; fi
"$B/mumsyn" gpu-test --emulate --size 600k --json > "$W/gt.json" 2> "$W/gt.err"
python3 -c "import json,sys; d=json.load(open(sys.argv[1])); sys.exit(0 if d['ok'] and d['identical'] and d['check_failures'] == 0 else 1)" "$W/gt.json" \
  && ok "mumsyn gpu-test (emulated): passed" || bad "mumsyn gpu-test (emulated): $(cat "$W/gt.json" "$W/gt.err")"
MUMMER_GPU_EMU_FAIL=dp:2 "$B/mumsyn" gpu-test --emulate --size 600k --json > "$W/gt2.json" 2>&1
rc=$?
python3 -c "import json,sys; d=json.load(open(sys.argv[1])); sys.exit(0 if d['status'] == 'gpu-failed' else 1)" "$W/gt2.json" && [ $rc = 1 ] \
  && ok "mumsyn gpu-test: a failing GPU is reported (exit 1)" || bad "mumsyn gpu-test with a failing GPU: rc $rc $(cat "$W/gt2.json")"
if ! "$B/nucmer" --features | grep -q "^gpu: cuda"; then
  "$B/mumsyn" gpu-test > "$W/gt3.txt" 2>&1
  rc=$?
  [ $rc = 2 ] && grep -q "no-cuda" "$W/gt3.txt" && ok "mumsyn gpu-test without CUDA: exit 2" || bad "mumsyn gpu-test without CUDA: rc $rc"
fi
echo "$((n - fails)) / $n passed"
[ $fails = 0 ]
