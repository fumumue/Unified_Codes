#!/bin/sh
set -eu
BIN=${1:-./hqc_rmrs_dfr}
OUT=$("$BIN" --preset hqc1 --target-dfr 64 --ram-kb 4096 --max-r 16 --reference)
printf '%s\n' "$OUT" | grep -Eq '^REFERENCE pstar=[0-9.eE+-]+ log2_dfr=-?[0-9.eE+-]+ rs_n=[0-9]+ rm_r=[0-9]+$'
echo "HQC-RMRS reference export: PASS"

# Official HQC level tuples must be evaluated with the Model-1 RM and RS bounds.
for level in hqc1 hqc3 hqc5; do
  LEVEL_OUT=$("$BIN" --preset "$level" --level-baseline)
  printf '%s\n' "$LEVEL_OUT" | grep -Fq 'HQC v5.1 Model-1 official-parameter baseline'
  printf '%s\n' "$LEVEL_OUT" | grep -Eq '^LEVEL_REFERENCE level=hqc[135] pstar=[0-9.eE+-]+ inner_log2_dfr=-?[0-9.eE+-]+ outer_n=[0-9]+ outer_k=[0-9]+ rm_repeat=[0-9]+ log2_dfr=-?[0-9.eE+-]+$'
done
"$BIN" --preset hqc1 --level-baseline | grep -Fq 'Outer shortened RS: [46,16,31]'
"$BIN" --preset hqc3 --level-baseline | grep -Fq 'Outer shortened RS: [56,24,33]'
"$BIN" --preset hqc5 --level-baseline | grep -Fq 'Outer shortened RS: [90,32,59]'
echo "HQC official level Model-1 baseline: PASS"
