#!/bin/sh
set -eu

BIN=${1:-./moffet}
OUT=$("$BIN" --family ag --curve cab --a 3 --b 4 --m 6 --q 4 --M 12 \
    --concat-inner alt:6:63:2 --errors 0)
printf '%s\n' "$OUT" | grep -q 'AG/alternant-family concatenation'
printf '%s\n' "$OUT" | grep -q 'RESULT: PASS'
echo "AG Alternant concatenation test: PASS"
