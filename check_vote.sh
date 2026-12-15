#!/bin/bash
BIN=${1:-./unified_codes}
printf "%-7s %-4s | %-10s %-9s | %-9s %-9s | %-10s\n" errors seed VOTE_wrong FR_wrong VOTE FR-VOTE minmargin
for t in 4 300 319 335 370 450; do
  for s in 1 2 3; do
    out=$($BIN --M 884 --errors $t -vote -frvote $s 2>&1)
    vw=$(echo "$out" | grep -E "^# VOTE:"    | grep -oE "[0-9]+ wrong"  | head -1 | cut -d' ' -f1)
    fw=$(echo "$out" | grep -E "^# FR-VOTE:" | grep -oE "[0-9]+ wrong"  | head -1 | cut -d' ' -f1)
    vr=$(echo "$out" | grep -E "^# VOTE +(FAILED|[0-9]+ of)"    | grep -oE "OK|MISMATCH|FAILED" | head -1)
    fr=$(echo "$out" | grep -E "^# FR-VOTE +(FAILED|[0-9]+ of)" | grep -oE "OK|MISMATCH|FAILED" | head -1)
    mm=$(echo "$out" | grep -E "^# VOTE:"    | grep -oE "margin -?[0-9]+" | head -1 | cut -d' ' -f2)
    printf "%-7s %-4s | %-10s %-9s | %-9s %-9s | %-10s\n" "$t" "$s" "${vw:--}" "${fw:--}" "${vr:--}" "${fr:--}" "${mm:--}"
  done
done
