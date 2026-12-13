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

# Nonzero HQC-1 reference profile: exercise a real RMRS baseline and a
# Reed-Muller(1,7) inner / RS(255,k) outer candidate search.
OUT=$(sh "$SCRIPT" --preset hqc1 --target-dfr 64 --ram-kb 4096 --max-r 16 -- \
  --curve rs --outer-m 8 --outer-n 255 --inner-family rm \
  --rm-m 7 --rm-r 1 --top 5)
printf '%s\n' "$OUT" | grep -Fq '# comparison=RMRS-Model-1-baseline'
printf '%s\n' "$OUT" | grep -Fq '# baseline_pstar='
printf '%s\n' "$OUT" | grep -Fq 'rank,inner_family,'
echo "=== HQC-1 RMRS baseline vs RM(1,7)+RS(255,k) ==="
printf '%s\n' "$OUT"
echo "RMRS reverse-search real-profile integration: PASS"
