#!/bin/sh
set -eu
BIN=${1:-./hqc_rmrs_dfr}
OUT=$("$BIN" --preset hqc1 --target-dfr 2^-64 --ram-kb 4096 --max-r 16 --reference)
printf '%s\n' "$OUT" | grep -Eq '^REFERENCE pstar=[0-9.eE+-]+ log2_dfr=-?[0-9.eE+-]+ rs_n=[0-9]+ rm_r=[0-9]+$'
echo "HQC-RMRS reference export: PASS"
