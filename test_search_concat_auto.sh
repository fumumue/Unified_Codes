#!/bin/sh
set -eu
BIN=${1:-./concat_family_search}
TMPDIR_TEST=${TMPDIR:-/tmp}/concat-auto-test.$$
mkdir "$TMPDIR_TEST"
trap 'rm -rf "$TMPDIR_TEST"' EXIT HUP INT TERM

sh ./search_concat_auto.sh --bin "$BIN" \
  --channel-p 0.01 --target-min -1000 --target-max 0 \
  --outer-m-min 3 --outer-m-max 3 \
  --outer-n-min 7 --outer-n-max 7 --outer-n-step 1 \
  --outer-k-min 2 --outer-k-max 4 \
  --inner-m-min 4 --inner-m-max 4 \
  --inner-n-min 12 --inner-n-max 12 \
  --inner-t-min 1 --inner-t-max 1 \
  --max-runs 1 --output "$TMPDIR_TEST/out.csv" >/dev/null

grep -q '^rank,inner_family,m,n,t,' "$TMPDIR_TEST/out.csv"
grep -q 'RS,rs,3,7' "$TMPDIR_TEST/out.csv"
echo "automatic concatenated search test: PASS"
