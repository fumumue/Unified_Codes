#!/bin/sh
# Compare candidate concatenated codes against the computed HQC-RMRS Model-1 bound.
# Usage: sh compare_hqc_rmrs.sh [hqc1|hqc3|hqc5] <concat_dfr search options...>
set -eu

PRESET=${1:-hqc1}
if [ "$#" -gt 0 ]; then shift; fi

REF=$(./hqc_rmrs_dfr --preset "$PRESET" --reference) || {
    echo "HQC-RMRS reference calculation failed for preset: $PRESET" >&2
    exit 1
}
LINE=$(printf '%s\n' "$REF" | awk '/^REFERENCE / { print; exit }')
if [ -z "$LINE" ]; then
    echo "No REFERENCE line was produced. Check the HQC-RMRS RAM/DFR limits." >&2
    exit 1
fi

PSTAR=$(printf '%s\n' "$LINE" | sed -n 's/.*pstar=\([^ ]*\).*/\1/p')
LOG2_DFR=$(printf '%s\n' "$LINE" | sed -n 's/.*log2_dfr=\([^ ]*\).*/\1/p')
if [ -z "$PSTAR" ] || [ -z "$LOG2_DFR" ]; then
    echo "Could not parse HQC-RMRS reference line: $LINE" >&2
    exit 1
fi

echo "HQC-RMRS reference ($PRESET):"
echo "$LINE"
echo
echo "Searching candidates with the same Model-1 p* and DFR upper bound..."
exec ./concat_dfr --search --target-log2 "$LOG2_DFR" --channel-p "$PSTAR" "$@"
