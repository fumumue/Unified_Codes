#!/bin/sh
set -eu
ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
SCRIPT="$ROOT/rmrs_reverse_search.sh"
OUT=$(sh "$SCRIPT" --n 16 --omega 0 --omega-r 0 --omega-e 0 --security-bits 8 \
  --target-dfr 1 --ram-kb 1024 --max-r 1 -- \
  --curve rs --outer-m 3 --outer-n 7 --inner-family rm --rm-m 3 --rm-r 1 --top 5)
printf '%s\n' "$OUT" | grep -Fq '# comparison=RMRS-Model-1-baseline'
printf '%s\n' "$OUT" | grep -Fq '# baseline_pstar='
printf '%s\n' "$OUT" | grep -Fq '# baseline_log2_DFR_upper='
printf '%s\n' "$OUT" | grep -Fq '# acceptance= candidate log2_DFR_upper <= baseline log2_DFR_upper'
printf '%s\n' "$OUT" | grep -Fq 'rank,inner_family,'
echo "RMRS reverse-search wrapper test: PASS"
