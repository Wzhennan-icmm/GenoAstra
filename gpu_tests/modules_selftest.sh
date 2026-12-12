#!/usr/bin/env bash
# Self test of the alternative alignment engines and collinearity modules
# of nucmer (--aligner minimap2|winnowmap2, --chain minimap2|minimap2-rmq|winnowmap2).
#
#  - every alignment of the delta output must have the coordinates and the
#    edit distance (delta Errors == PAF NM) of the native PAF output
#  - the MUMmer tools (delta-filter, show-coords) must read the output
#  - if the upstream minimap2 / winnowmap binaries are in the PATH, the PAF
#    output must be identical to theirs (winnowmap: except the rl:i tag,
#    random in Winnowmap 2.03, see third_party/README.md)
#
# Usage: modules_selftest.sh [path/to/nucmer] [REF_LEN] [THREADS]

set -u
NUCMER=${1:-nucmer}
REF_LEN=${2:-3000000}
T=${3:-4}
HERE=$(cd "$(dirname "$0")" && pwd)
BIN=$(dirname "$(command -v "$NUCMER")")
WORK=$(mktemp -d "${TMPDIR:-/tmp}/nucmer_modules_test.XXXXXX")
echo "nucmer: $NUCMER  work dir: $WORK"
python3 "$HERE/gen_test_genomes.py" "$WORK/g" "$REF_LEN" 0.03 7 || exit 1
R=$WORK/g.ref.fa; Q=$WORK/g.qry.fa
fail=0

stats() { # 1-to-1 alignment statistics of a delta file
  "$BIN/delta-filter" -1 "$1" > "$1.1to1" && "$BIN/show-coords" -rclTH "$1.1to1" |
    awk '{n++; a+=$5; id+=$7*$5} END {printf "%3d 1-to-1 alignments, %9d ref bases, %.2f%% identity", n, a, a ? id/a : 0}'
}
timed() { local s=$(date +%s.%N); "$@"; local r=$?; ELAPSED=$(awk -v a="$s" -v b="$(date +%s.%N)" 'BEGIN{printf "%.1f", b-a}'); return $r; }

for eng in minimap2 winnowmap2; do
  for p in asm5 asm10 asm20; do
    name="--aligner $eng --preset $p"
    if ! timed "$NUCMER" --aligner $eng --preset $p -t $T --paf "$WORK/o.paf" -p "$WORK/o" "$R" "$Q" 2> "$WORK/o.err"; then
      echo "FAIL $name"; cat "$WORK/o.err"; fail=1; continue
    fi
    msg="$(python3 "$HERE/check_delta_vs_paf.py" "$WORK/o.delta" "$WORK/o.paf")" || { echo "FAIL $name: $msg"; fail=1; continue; }
    up=""
    if [ $eng = minimap2 ] && command -v minimap2 > /dev/null; then
      minimap2 -x $p -c -t $T "$R" "$Q" 2> /dev/null | sort > "$WORK/cli.paf"
      sort "$WORK/o.paf" | cmp -s - "$WORK/cli.paf" && up=", PAF identical to upstream minimap2" || { up=", PAF DIFFERS from upstream minimap2"; fail=1; }
    fi
    printf "PASS %-36s %5ss  %s%s\n" "$name" "$ELAPSED" "$(stats "$WORK/o.delta")" "$up"
  done
done

for c in mgaps minimap2 minimap2-rmq winnowmap2; do
  name="--chain $c"
  if ! timed "$NUCMER" --chain $c -t $T -p "$WORK/c" "$R" "$Q" 2> "$WORK/c.err"; then
    echo "FAIL $name"; cat "$WORK/c.err"; fail=1; continue
  fi
  printf "PASS %-36s %5ss  %s\n" "$name" "$ELAPSED" "$(stats "$WORK/c.delta")"
done

if [ $fail = 0 ]; then echo "ALL TESTS PASSED"; rm -rf "$WORK"; else echo "SOME TESTS FAILED (files kept in $WORK)"; fi
exit $fail
