#!/bin/sh
set -eu
BIN=${1:-./unified_codes}
OUT=$("$BIN" --family classical --code goppa --m 6 --t 2 --len 64 --shorten-prefix 32 1)
printf '%s\n' "$OUT" | grep -q 'retain prefix \[0,32), set suffix \[32,64) to zero'
printf '%s\n' "$OUT" | grep -q 'exact shortened binary dimension: k_short='
printf '%s\n' "$OUT" | grep -q 'deleted coordinates=32'
printf '%s\n' "$OUT" | grep -q 'd_short >= 5'
echo "Goppa prefix-shortening dimension smoke test: PASS"
