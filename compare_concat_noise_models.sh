#!/bin/sh
# Direct, input-weight-matched comparison: HQC convolution vs AND+permutation.
# Arguments: [trials [seed]]
set -eu
BIN=${BIN:-./unified_codes}
TRIALS=${1:-1000}
SEED=${2:-123}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT HUP INT TERM

common="--family classical --code concat --m 8 --len 46 --k 16 --inner drm:3"
params="--noise-n 17669 --omega 67 --omega-r 76 --omega-e 76"

run_case() {
  name=$1
  model=$2
  # Both processes use the same seed and parameter tuple. The generator
  # samples x,y,r1,r2,e before model-specific operations, so supports match.
  # shellcheck disable=SC2086
  "$BIN" $common --error-model "$model" $params -n "$TRIALS" --seed "$SEED" > "$TMP/$name.out"
  echo "=== $name ==="
  grep -E '^# (summary of|simulated DFR|noise model:|effective total error weight:|inner-block error weight:|coordinate-position uniformity:|adjacent-position correlation:)' "$TMP/$name.out"
}

echo "# paired-input comparison: same seed=$SEED and same weights omega=67 omega_r=76 omega_e=76"
run_case hqc hqc
run_case andperm andperm
echo "# comparison complete: trials=$TRIALS seed=$SEED outer=RS[46,16] inner=dRM(1,7)x3"
