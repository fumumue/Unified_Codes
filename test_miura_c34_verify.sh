#!/bin/sh
set -eu
BIN=${1:-./miura_c34_verify}
OUT=$("$BIN")
printf '%s\n' "$OUT" | grep -Fq 'field=GF(256) polynomial=0x11d alpha=0x02'
printf '%s\n' "$OUT" | grep -Fq 'affine_rational_points=352'
printf '%s\n' "$OUT" | grep -Fq 'Miura C_3^4 explicit-curve point-count check: PASS'
echo "Miura C34 point-count tests: PASS"
