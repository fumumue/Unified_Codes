#!/bin/sh
# Bounded parameter sweep for Binary Goppa/Alternant inner + RS outer.
# Run with: sh search_concat_auto.sh [options]
set -eu

BIN=./concat_family_search
P=0.01
LO=-132
HI=-128
OMIN=4
OMAX=8
NMIN=32
NMAX=255
NSTEP=1
KMIN=1
KMAX=0
IMIN=6
IMAX=10
INMIN=32
INMAX=255
TMIN=1
TMAX=8
FAMILY=goppa
MAX_RUNS=500
TOP=2048
OUT=concat_auto_results.csv

usage() {
  cat <<'EOF'
Usage: sh search_concat_auto.sh [options]
  --bin PATH             concat_family_search executable
  --channel-p P          BSC bit error probability (default 0.01)
  --target-min L         lower log2(DFR upper bound), default -132
  --target-max U         upper log2(DFR upper bound), default -128
  --outer-m-min/max M    RS extension degree range (default 4..8)
  --outer-n-min/max N    RS length range (default 32..255)
  --outer-n-step S       RS length increment (default 1)
  --outer-k-min/max K    RS dimension range (default 1..n-1)
  --inner-family NAME    goppa or alternant (default goppa)
  --inner-m-min/max M    inner binary field degree (default 6..10)
  --inner-n-min/max N    inner length (default 32..255)
  --inner-t-min/max T    design parameter (default 1..8)
  --max-runs N           maximum (outer m,n) jobs (default 500)
  --top N                rows retained per job (default 2048)
  --output FILE          output CSV (default concat_auto_results.csv)

This is a finite search. If the run cap is reached, output is partial and
the script exits with status 1. Increase --max-runs or narrow ranges.
EOF
}
need_value() { [ "$#" -ge 2 ] || { echo "Missing value for $1" >&2; exit 2; }; }
while [ "$#" -gt 0 ]; do
  opt=$1; shift
  case "$opt" in
    --bin) need_value "$opt" "$@"; BIN=$1; shift ;;
    --channel-p) need_value "$opt" "$@"; P=$1; shift ;;
    --target-min) need_value "$opt" "$@"; LO=$1; shift ;;
    --target-max) need_value "$opt" "$@"; HI=$1; shift ;;
    --outer-m-min) need_value "$opt" "$@"; OMIN=$1; shift ;;
    --outer-m-max) need_value "$opt" "$@"; OMAX=$1; shift ;;
    --outer-n-min) need_value "$opt" "$@"; NMIN=$1; shift ;;
    --outer-n-max) need_value "$opt" "$@"; NMAX=$1; shift ;;
    --outer-n-step) need_value "$opt" "$@"; NSTEP=$1; shift ;;
    --outer-k-min) need_value "$opt" "$@"; KMIN=$1; shift ;;
    --outer-k-max) need_value "$opt" "$@"; KMAX=$1; shift ;;
    --inner-family) need_value "$opt" "$@"; FAMILY=$1; shift ;;
    --inner-m-min) need_value "$opt" "$@"; IMIN=$1; shift ;;
    --inner-m-max) need_value "$opt" "$@"; IMAX=$1; shift ;;
    --inner-n-min) need_value "$opt" "$@"; INMIN=$1; shift ;;
    --inner-n-max) need_value "$opt" "$@"; INMAX=$1; shift ;;
    --inner-t-min) need_value "$opt" "$@"; TMIN=$1; shift ;;
    --inner-t-max) need_value "$opt" "$@"; TMAX=$1; shift ;;
    --max-runs) need_value "$opt" "$@"; MAX_RUNS=$1; shift ;;
    --top) need_value "$opt" "$@"; TOP=$1; shift ;;
    --output) need_value "$opt" "$@"; OUT=$1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown option: $opt" >&2; usage >&2; exit 2 ;;
  esac
done

is_uint() { case "$1" in ''|*[!0-9]*) return 1;; *) return 0;; esac; }
for v in "$OMIN" "$OMAX" "$NMIN" "$NMAX" "$NSTEP" "$KMIN" "$IMIN" "$IMAX" "$INMIN" "$INMAX" "$TMIN" "$TMAX" "$MAX_RUNS" "$TOP"; do
  is_uint "$v" || { echo "Expected a non-negative integer, got: $v" >&2; exit 2; }
done
[ "$OMIN" -ge 2 ] && [ "$OMAX" -le 16 ] && [ "$OMIN" -le "$OMAX" ] || { echo "Invalid outer m range" >&2; exit 2; }
[ "$NMIN" -ge 2 ] && [ "$NMIN" -le "$NMAX" ] && [ "$NSTEP" -ge 1 ] || { echo "Invalid outer n range/step" >&2; exit 2; }
[ "$IMIN" -ge 2 ] && [ "$IMAX" -le 16 ] && [ "$IMIN" -le "$IMAX" ] || { echo "Invalid inner m range" >&2; exit 2; }
[ "$INMIN" -ge 2 ] && [ "$INMIN" -le "$INMAX" ] || { echo "Invalid inner n range" >&2; exit 2; }
[ "$TMIN" -ge 1 ] && [ "$TMIN" -le "$TMAX" ] || { echo "Invalid inner t range" >&2; exit 2; }
[ "$MAX_RUNS" -ge 1 ] && [ "$TOP" -ge 1 ] || { echo "max-runs and top must be positive" >&2; exit 2; }
[ -x "$BIN" ] || { echo "Executable not found or not executable: $BIN (run make concat_family_search)" >&2; exit 2; }
case "$FAMILY" in goppa|alternant) ;; *) echo "inner-family must be goppa or alternant" >&2; exit 2;; esac

TMP=${TMPDIR:-/tmp}/concat-auto.$$
trap 'rm -f "$TMP.raw" "$TMP.sorted" "$TMP.one"' EXIT HUP INT TERM
: > "$TMP.raw"
HEADER='rank,inner_family,m,n,t,k_lower,k_inner_selected,d_inner_lower,outer_family,outer_curve,outer_m,n_outer,g,M_or_k,k_outer,d_outer_lower,concat_n_bits,concat_k_selected,concat_d_lower,log2_DFR_upper,rate'
runs=0
partial=0

om=$OMIN
while [ "$om" -le "$OMAX" ]; do
  maxn=$(( (1 << om) - 1 ))
  first=$NMIN
  last=$NMAX
  [ "$last" -le "$maxn" ] || last=$maxn
  on=$first
  while [ "$on" -le "$last" ]; do
    [ "$runs" -lt "$MAX_RUNS" ] || { partial=1; break 2; }
    kmax=$KMAX
    [ "$kmax" -gt 0 ] || kmax=$((on - 1))
    [ "$kmax" -lt "$on" ] || kmax=$((on - 1))
    if [ "$KMIN" -gt "$kmax" ]; then
      on=$((on + NSTEP))
      continue
    fi
    runs=$((runs + 1))
    echo "[$runs/$MAX_RUNS] RS GF(2^$om), n=$on" >&2
    if "$BIN" --curve rs --outer-m "$om" --outer-n "$on" \
      --outer-k-min "$KMIN" --outer-k-max "$kmax" \
      --inner-family "$FAMILY" --goppa-m-min "$IMIN" --goppa-m-max "$IMAX" \
      --goppa-n-min "$INMIN" --goppa-n-max "$INMAX" \
      --goppa-t-min "$TMIN" --goppa-t-max "$TMAX" \
      --channel-p "$P" --target-log2-min "$LO" --target-log2-max "$HI" \
      --top "$TOP" > "$TMP.one"; then
      :
    else
      status=$?
      if [ "$status" -ne 1 ]; then
        echo "Search program failed (status $status) at outer m=$om n=$on" >&2
        exit "$status"
      fi
      partial=1
      echo "WARNING: the C search hit an internal safety/result limit at m=$om n=$on." >&2
    fi
    awk -F, '$1 ~ /^[0-9]+$/ {print}' "$TMP.one" >> "$TMP.raw"
    on=$((on + NSTEP))
  done
  om=$((om + 1))
done

{
  echo "# automatic bounded search: inner=$FAMILY, RS outer"
  echo "# outer_m=$OMIN..$OMAX, outer_n=$NMIN..$NMAX step $NSTEP, jobs=$runs/$MAX_RUNS"
  echo "# accepted_log2_DFR_upper_interval=[$LO,$HI], channel_p=$P"
  if [ "$partial" -eq 1 ]; then
    echo "# search_status=PARTIAL (one or more safety limits or max-runs reached)"
  else
    echo "# search_status=COMPLETED_WITHIN_CONFIGURED_RANGES"
  fi
  echo "$HEADER"
  if [ -s "$TMP.raw" ]; then
    sort -t, -k20,20nr -k17,17n "$TMP.raw" > "$TMP.sorted"
    awk -F, 'BEGIN{OFS=","} { $1=NR; print }' "$TMP.sorted" | head -n "$TOP"
  else
    echo "# no candidates in the searched parameter ranges"
  fi
} > "$OUT"

echo "Completed jobs: $runs; results: $(wc -l < "$TMP.raw" | tr -d ' ')" >&2
echo "CSV: $OUT" >&2
if [ "$partial" -eq 1 ]; then
  echo "WARNING: a run limit or C safety limit was reached; results are partial. Adjust ranges or limits before treating the sweep as complete." >&2
  exit 1
fi
