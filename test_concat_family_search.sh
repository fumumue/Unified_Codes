#!/bin/sh
set -eu
BIN=${1:-./concat_family_search}
OUT=$("$BIN" --curve hermite --q 2 --channel-p 0.01 --target-log2 -1 \
  --goppa-m-min 3 --goppa-m-max 3 --goppa-n-min 8 --goppa-n-max 8 \
  --goppa-t-min 1 --goppa-t-max 1 --outer-M-min 2 --outer-M-max 3)
printf '%s\n' "$OUT" | grep -q 'curve=hermite'
printf '%s\n' "$OUT" | grep -q 'binary-goppa,3,8,1,5,>=3,hermite,2,8,1'
printf '%s\n' "$OUT" | grep -q 'rank,inner_family'

OUT=$("$BIN" --curve miura --a 2 --b 3 --outer-m 3 --outer-n 10 \
  --channel-p 0.01 --target-log2 -1 --goppa-m-min 4 --goppa-m-max 4 \
  --goppa-n-min 16 --goppa-n-max 16 --goppa-t-min 1 --goppa-t-max 1 \
  --outer-M-min 2 --outer-M-max 3)
printf '%s\n' "$OUT" | grep -q 'curve=miura'
printf '%s\n' "$OUT" | grep -q 'Miura C_ab: a=2,b=3'

OUT=$("$BIN" --curve bbgs --q 4 --outer-m 6 --outer-n 20 --outer-g 2 \
  --channel-p 0.01 --target-log2 -1 --goppa-m-min 6 --goppa-m-max 6 \
  --goppa-n-min 32 --goppa-n-max 32 --goppa-t-min 1 --goppa-t-max 1 \
  --outer-M-min 4 --outer-M-max 5)
printf '%s\n' "$OUT" | grep -q 'curve=bbgs'
printf '%s\n' "$OUT" | grep -q 'BBGS: q=4'

echo "concat family DFR tests: PASS"
