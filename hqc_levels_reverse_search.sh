#!/bin/sh
# Evaluate the official HQC-1/3/5 RMRS tuples with the same strict-BDD
# concatenated-code bound used by concat_family_search, then search candidates.
# Usage: hqc_levels_reverse_search.sh [concat_family_search options]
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
if [ "$#" -eq 0 ]; then
    echo "Usage: $0 [concat_family_search options]" >&2
    echo "Example: $0 --curve rs --outer-m 8 --outer-n 255 --inner-family goppa --goppa-m-min 8 --goppa-m-max 10 --goppa-n-min 128 --goppa-n-max 255 --goppa-t-min 2 --goppa-t-max 8 --top 20" >&2
    exit 2
fi

# Keep CLI tokens intact without eval. Literal newlines inside an argument
# are unsupported; ordinary command-line option tokens are supported.
candidate_args=
for arg do
    candidate_args=${candidate_args}${candidate_args:+'
'}$arg
done

run_level() {
    level=$1
    n1=$2
    k1=$3
    multiplicity=$4

    pstar=$("$HQC_BIN" --preset "$level" --pstar-only |
        sed -n 's/^PSTAR pstar=//p' | tail -n 1)
    if [ -z "$pstar" ]; then
        echo "error: could not obtain p* for $level" >&2
        exit 1
    fi

    # Evaluate the exact HQC RMRS tuple with the same BDD model as candidates.
    baseline_output=$("$FAMILY_BIN" \
        --curve rs --outer-m 8 --outer-n "$n1" --outer-k "$k1" \
        --channel-p "$pstar" --target-log2 0 \
        --inner-family rm --rm-m 7 --rm-r 1 --rm-repeat "$multiplicity" \
        --top 1)
    baseline_log2=$(printf '%s\n' "$baseline_output" |
        awk -F, '$1 ~ /^[0-9]+$/ { print $21; exit }')
    if [ -z "$baseline_log2" ]; then
        echo "error: common-model baseline evaluation failed for $level" >&2
        printf '%s\n' "$baseline_output" >&2
        exit 1
    fi

    case "$level" in
        hqc1) label=HQC-1 ;;
        hqc3) label=HQC-3 ;;
        hqc5) label=HQC-5 ;;
        *) label=$level ;;
    esac
    echo "# level=$label"
    echo "# official_RMRS=RS[$n1,$k1] + duplicated_RM(1,7)[$((128 * multiplicity)),8,$((64 * multiplicity))]"
    echo "# pstar=$pstar"
    echo "# baseline_common_model=independent-BSC inner strict BDD + outer strict BDD"
    echo "# baseline_common_model_log2_DFR_upper=$baseline_log2"
    if awk -v x="$baseline_log2" 'BEGIN { exit !(x > -1.0e-6) }'; then
        echo "# WARNING: common-model baseline is numerically near 1; this threshold will not meaningfully filter candidates."
    fi

    set --
    old_ifs=$IFS
    IFS='
'
    for arg in $candidate_args; do
        set -- "$@" "$arg"
    done
    IFS=$old_ifs

    "$FAMILY_BIN" "$@" --channel-p "$pstar" --target-log2 "$baseline_log2" --sort rate
}

# HQC v5.1 parameter sets: RS [n1,k1] and duplicated RM(1,7) multiplicity.
run_level hqc1 46 16 3
run_level hqc3 56 24 5
run_level hqc5 90 32 5
