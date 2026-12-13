#!/bin/sh
set -eu
ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
OUT=$(sh "$ROOT/hqc_levels_reverse_search.sh" \
  --curve rs --outer-m 8 --outer-n 255 \
  --inner-family rm --rm-m 7 --rm-r 1 --rm-repeat 3 \
  --outer-k-min 20 --outer-k-max 22 --top 2)
printf '%s\n' "$OUT" | grep -Fq '# level=HQC-1'
printf '%s\n' "$OUT" | grep -Fq '# level=HQC-3'
printf '%s\n' "$OUT" | grep -Fq '# level=HQC-5'
printf '%s\n' "$OUT" | grep -Fq '# official_RMRS=RS[46,16] + duplicated_RM(1,7)[384,8,192]'
printf '%s\n' "$OUT" | grep -Fq '# official_RMRS=RS[56,24] + duplicated_RM(1,7)[640,8,320]'
printf '%s\n' "$OUT" | grep -Fq 'baseline_common_model_log2_DFR_upper='
printf '%s\n' "$OUT" | grep -Fq 'rm_repeat'
printf '%s\n' "$OUT"
echo "HQC levels common-BDD baseline integration: PASS"
