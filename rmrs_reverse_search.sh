#!/bin/sh
# Compare family-aware concatenated-code candidates against an HQC RMRS Model-1 baseline.
# Usage: rmrs_reverse_search.sh [HQC RMRS options] -- [concat_family_search options]
set -eu

ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
HQC_BIN=${HQC_RMRS_DFR:-"$ROOT/hqc_rmrs_dfr"}
FAMILY_BIN=${CONCAT_FAMILY_SEARCH:-"$ROOT/concat_family_search"}

if [ ! -x "$HQC_BIN" ]; then
    echo "error: HQC RMRS calculator not executable: $HQC_BIN" >&2
    exit 2
fi
if [ ! -x "$FAMILY_BIN" ]; then
    echo "error: family search executable not found: $FAMILY_BIN" >&2
    exit 2
fi

baseline_args=
candidate_args=
side=baseline
for arg do
    if [ "$arg" = "--" ] && [ "$side" = baseline ]; then
        side=candidate
        continue
    fi
    # Preserve arguments without eval; store one argument per line.
    if [ "$side" = baseline ]; then
        baseline_args=${baseline_args}${baseline_args:+'
'}$arg
    else
        candidate_args=${candidate_args}${candidate_args:+'
'}$arg
    fi
done

if [ "$side" = baseline ] || [ -z "$baseline_args" ] || [ -z "$candidate_args" ]; then
    echo "Usage: $0 [HQC RMRS options] -- [family-search options]" >&2
    echo "Example: $0 --preset hqc1 --target-dfr 128 --ram-kb 1024 --max-r 8 -- --curve rs --outer-m 8 --outer-n 255 --inner-family rm --rm-m 7 --rm-r 1 --top 20" >&2
    exit 2
fi

tmp=$(mktemp "${TMPDIR:-/tmp}/rmrs-reverse.XXXXXX")
trap 'rm -f "$tmp"' EXIT HUP INT TERM

# Rebuild positional parameters from newline-delimited arguments. CLI options
# are single tokens; arguments containing literal newlines are unsupported.
set --
old_ifs=$IFS
IFS='
'
for arg in $baseline_args; do set -- "$@" "$arg"; done
IFS=$old_ifs
if "$HQC_BIN" "$@" --reference >"$tmp" 2>&1; then
    :
else
    rc=$?
    cat "$tmp" >&2
    echo "error: RMRS baseline search failed (status $rc); no comparison performed" >&2
    exit "$rc"
fi

reference=$(sed -n 's/^REFERENCE pstar=\([^ ]*\) log2_dfr=\([^ ]*\).*/\1 \2/p' "$tmp" | tail -n 1)
if [ -z "$reference" ]; then
    cat "$tmp" >&2
    echo "error: RMRS calculator did not emit a REFERENCE record" >&2
    exit 1
fi
set -- $reference
pstar=$1
baseline_log2=$2
candidate_target=$baseline_log2
# concat_family_search accepts finite log2 targets only. For a zero-error
# baseline (-inf), use a conservative finite sentinel; with pstar=0 its
# guaranteed-radius candidate bounds are also exactly zero (-inf).
if [ "$candidate_target" = "-inf" ]; then candidate_target=-1000000; fi

echo "# comparison=RMRS-Model-1-baseline"
echo "# baseline_pstar=$pstar"
echo "# baseline_log2_DFR_upper=$baseline_log2"
echo "# acceptance= candidate log2_DFR_upper <= baseline log2_DFR_upper"
echo "# candidate_model=independent-BSC inner guaranteed-radius BDD + outer strict BDD"
echo "# NOTE: this compares conservative upper bounds, not measured DFRs or HQC Model 2."
set --
old_ifs=$IFS
IFS='
'
for arg in $candidate_args; do set -- "$@" "$arg"; done
IFS=$old_ifs
# The baseline determines the channel and DFR threshold; these options are owned here.
exec "$FAMILY_BIN" "$@" --channel-p "$pstar" --target-log2 "$candidate_target" --sort rate
