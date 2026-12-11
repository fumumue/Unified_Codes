#!/usr/bin/env bash
# Best candidate for every supported inner/outer family pair.
# "Best" means maximum concatenated rate, then smaller DFR.
# Defaults are an example profile; override variables via the environment.

set -u
BIN=${BIN:-./concat_family_search}
CHANNEL_P=${CHANNEL_P:-0.01}
DFR_MIN=${DFR_MIN:--132}
DFR_MAX=${DFR_MAX:--128}
RATE_MIN=${RATE_MIN:-0.40}
RATE_MAX=${RATE_MAX:-0.50}
TOP=${TOP:-1}

GOPPA_M_MIN=${GOPPA_M_MIN:-8}
GOPPA_M_MAX=${GOPPA_M_MAX:-8}
INNER_N_MIN=${INNER_N_MIN:-16}
INNER_N_MAX=${INNER_N_MAX:-16}
GOPPA_T_MIN=${GOPPA_T_MIN:-1}
GOPPA_T_MAX=${GOPPA_T_MAX:-1}
RM_M=${RM_M:-8}
RM_R=${RM_R:-2}

RS_M=${RS_M:-8}
RS_N=${RS_N:-255}
RS_K_MIN=${RS_K_MIN:-200}
RS_K_MAX=${RS_K_MAX:-230}

HERMITE_Q=${HERMITE_Q:-16}
HERMITE_M_MIN=${HERMITE_M_MIN:-3780}
HERMITE_M_MAX=${HERMITE_M_MAX:-3783}

MIURA_A=${MIURA_A:-3}
MIURA_B=${MIURA_B:-4}
MIURA_FIELD_M=${MIURA_FIELD_M:-8}
MIURA_N=${MIURA_N:-4096}
MIURA_M_MIN=${MIURA_M_MIN:-3780}
MIURA_M_MAX=${MIURA_M_MAX:-3783}

BBGS_Q=${BBGS_Q:-8}
BBGS_FIELD_M=${BBGS_FIELD_M:-8}
BBGS_N=${BBGS_N:-4096}
BBGS_G=${BBGS_G:-120}
BBGS_M_MIN=${BBGS_M_MIN:-3780}
BBGS_M_MAX=${BBGS_M_MAX:-3783}

SUZUKI_Q=${SUZUKI_Q:-8}
SUZUKI_M_MIN=${SUZUKI_M_MIN:-29}
SUZUKI_M_MAX=${SUZUKI_M_MAX:-50}

if [[ ! -x "$BIN" ]]; then
    echo "ERROR: executable not found: $BIN" >&2
    echo "Build first with: make concat_family_search" >&2
    exit 2
fi

common=(--channel-p "$CHANNEL_P" --target-log2-min "$DFR_MIN" --target-log2-max "$DFR_MAX" --rate-min "$RATE_MIN" --rate-max "$RATE_MAX" --sort rate --top "$TOP")
inner_families=(goppa alternant rm)
outer_families=(rs hermite miura bbgs suzuki)

printf '%s\n' 'rank,inner_family,m,n,t,k_lower,k_inner_selected,k_inner_min_required,d_inner_lower,outer_family,outer_curve,outer_m,n_outer,g,M_or_k,k_outer,d_outer_lower,concat_n_bits,concat_k_selected,concat_d_lower,log2_DFR_upper,rate'

for outer in "${outer_families[@]}"; do
    case "$outer" in
        rs) outer_args=(--curve rs --outer-m "$RS_M" --outer-n "$RS_N" --outer-k-min "$RS_K_MIN" --outer-k-max "$RS_K_MAX") ;;
        hermite) outer_args=(--curve hermite --q "$HERMITE_Q" --outer-M-min "$HERMITE_M_MIN" --outer-M-max "$HERMITE_M_MAX") ;;
        miura) outer_args=(--curve miura --a "$MIURA_A" --b "$MIURA_B" --outer-m "$MIURA_FIELD_M" --outer-n "$MIURA_N" --outer-M-min "$MIURA_M_MIN" --outer-M-max "$MIURA_M_MAX") ;;
        bbgs) outer_args=(--curve bbgs --q "$BBGS_Q" --outer-m "$BBGS_FIELD_M" --outer-n "$BBGS_N" --outer-g "$BBGS_G" --outer-M-min "$BBGS_M_MIN" --outer-M-max "$BBGS_M_MAX") ;;
        suzuki) outer_args=(--curve suzuki --q "$SUZUKI_Q" --outer-M-min "$SUZUKI_M_MIN" --outer-M-max "$SUZUKI_M_MAX") ;;
    esac

    for inner in "${inner_families[@]}"; do
        case "$inner" in
            goppa|alternant)
                inner_args=(--inner-family "$inner" --goppa-m-min "$GOPPA_M_MIN" --goppa-m-max "$GOPPA_M_MAX" --goppa-n-min "$INNER_N_MIN" --goppa-n-max "$INNER_N_MAX" --goppa-t-min "$GOPPA_T_MIN" --goppa-t-max "$GOPPA_T_MAX")
                ;;
            rm)
                inner_args=(--inner-family rm --rm-m "$RM_M" --rm-r "$RM_R")
                ;;
        esac

        echo "Searching inner=$inner outer=$outer" >&2
        if output=$("$BIN" "${common[@]}" "${inner_args[@]}" "${outer_args[@]}" 2>/dev/null); then
            row=$(printf '%s\n' "$output" | awk -F, '$1 ~ /^[0-9]+$/ { print; exit }')
            if [[ -n "$row" ]]; then
                printf '%s\n' "$row"
            else
                echo "No candidate: inner=$inner outer=$outer" >&2
            fi
        else
            echo "Search error: inner=$inner outer=$outer; check parameters" >&2
        fi
    done
done
