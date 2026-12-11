#!/bin/sh
set -eu

BIN=${1:-./concat_dfr}
OUT=$("$BIN" --outer-n 1 --outer-k 1 --outer-d 1 \
    --inner-n 3 --inner-d 3 --channel-p 0.01)
printf '%s\n' "$OUT" | grep -q 'log2(DFR)=-11.7124'

OUT=$("$BIN" --search --target-dfr 2^-10 --channel-p 0.01 \
    --inner-n-min 15 --inner-n-max 15 \
    --inner-d-min 3 --inner-d-max 7 \
    --outer-n-min 10 --outer-n-max 10 \
    --outer-k-min 5 --outer-k-max 8 \
    --outer-d-min 3 --outer-d-max 6 --top 5)
printf '%s\n' "$OUT" | grep -q 'Candidates meeting target: 36'

OUT=$("$BIN" --search --target-dfr 2^-10 --p-error 1e-4 --p-erasure 2e-5 \
    --outer-n-min 10 --outer-n-max 10 \
    --outer-k-min 5 --outer-k-max 8 \
    --outer-d-min 3 --outer-d-max 6 --top 3)
printf '%s\n' "$OUT" | grep -q 'given p_e,p_s'

echo "concat_dfr tests: PASS"
