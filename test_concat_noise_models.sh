#!/bin/sh
set -eu
BIN=${1:-./unified_codes}

run_case() {
  expected=$1
  shift
  output=$("$BIN" --family classical --code concat --m 8 --len 10 --k 6 \
    --inner drm:2 "$@" -n 4 --seed 123)
  printf '%s\n' "$output" | grep -F "# noise model: $expected" >/dev/null
  printf '%s\n' "$output" | grep -F "# total-weight histogram: weight count" >/dev/null
  printf '%s\n' "$output" | grep -F "# per-block-weight histogram: weight count" >/dev/null
  printf '%s\n' "$output" | grep -F "# coordinate-position uniformity:" >/dev/null
  printf '%s\n' "$output" | grep -F "# adjacent-position correlation:" >/dev/null
}

run_case uniform --error-model uniform --errors 20
run_case hqc --error-model hqc --noise-n 2560 --omega 12 --omega-r 12 --omega-e 6
run_case andperm --error-model andperm --noise-n 2560 --omega 12 --omega-r 12 --omega-e 6

# The structured models must reject an ambiguous explicit fixed-weight option.
if "$BIN" --family classical --code concat --m 8 --len 10 --k 6 \
   --inner drm:2 --error-model hqc --noise-n 2560 --omega 12 \
   --omega-r 12 --omega-e 6 --errors 20 -n 1 --seed 123 >/dev/null 2>&1; then
  echo "ERROR: structured model unexpectedly accepted --errors" >&2
  exit 1
fi

echo "concat noise-model tests: PASS"
