#!/bin/sh
# Compare the three noise distributions on one fixed RMRS construction.
# Arguments: [trials [seed]]
set -eu
BIN=${BIN:-./unified_codes}
TRIALS=${1:-1000}
SEED=${2:-123}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT HUP INT TERM

common="--family classical --code concat --m 8 --len 46 --k 16 --inner drm:3"

run_case() {
  name=$1
  shift
  # Keep the code and message sequence fixed; only the noise model changes.
  # shellcheck disable=SC2086
  "$BIN" $common "$@" -n "$TRIALS" --seed "$SEED" > "$TMP/$name.out"
  echo "=== $name ==="
  grep -E '^# (summary of|simulated DFR|noise model:|effective total error weight:|inner-block error weight:|coordinate-position uniformity:|adjacent-position correlation:)' "$TMP/$name.out"
}

extract_matched_weight() {
  sed -n 's/^# effective total error weight: mean=\([0-9.]*\),.*/\1/p' "$1" |
    awk 'NR == 1 { printf "%d\n", int($1 + 0.5) }'
}

# HQC1-shaped parameter tuple. The ring has 5 more coordinates than the
# shortened RMRS payload; this implementation passes the first 17664 bits.
run_case hqc --error-model hqc --noise-n 17669 --omega 67 --omega-r 76 --omega-e 76
HQC_MEAN=$(extract_matched_weight "$TMP/hqc.out")
if [ -z "$HQC_MEAN" ]; then
  echo "Could not read HQC effective weight" >&2
  exit 1
fi
echo "# uniform baseline matched to HQC mean: --errors $HQC_MEAN"
run_case uniform_hqc --error-model uniform --errors "$HQC_MEAN"

run_case andperm --error-model andperm --noise-n 17669 --omega 67 --omega-r 76 --omega-e 76
AND_MEAN=$(extract_matched_weight "$TMP/andperm.out")
if [ -z "$AND_MEAN" ]; then
  echo "Could not read AND-permutation effective weight" >&2
  exit 1
fi
echo "# uniform baseline matched to AND-permutation mean: --errors $AND_MEAN"
run_case uniform_andperm --error-model uniform --errors "$AND_MEAN"

echo "# comparison complete: trials=$TRIALS seed=$SEED outer=RS[46,16] inner=dRM(1,7)x3"
