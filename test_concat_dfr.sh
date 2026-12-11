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

OUT=$("$BIN" --search --inner-family alternant --outer-family ag --target-dfr 0.1 --channel-p 0.01 --inner-m-min 4 --inner-m-max 4 --inner-n-min 15 --inner-n-max 15 --inner-t-min 1 --inner-t-max 1 --outer-ag-curve test-curve --outer-ag-m 4 --outer-ag-n 10 --outer-ag-g 1 --outer-ag-M-min 2 --outer-ag-M-max 4)
printf '%s\n' "$OUT" | grep -q 'Candidates meeting target: 3'
printf '%s\n' "$OUT" | grep -q 'inner alternant(m,n,t)'

echo "concat_dfr tests: PASS"

# Direct log2 threshold is needed to compare against the computed HQC-RMRS baseline.
OUT=$("$BIN" --search --target-log2 -10 --channel-p 0.01 \
    --inner-n-min 15 --inner-n-max 15 \
    --inner-d-min 3 --inner-d-max 7 \
    --outer-n-min 10 --outer-n-max 10 \
    --outer-k-min 5 --outer-k-max 8 \
    --outer-d-min 3 --outer-d-max 6 --top 5)
printf '%s\n' "$OUT" | grep -q 'Target: log2(DFR) <= -10'
