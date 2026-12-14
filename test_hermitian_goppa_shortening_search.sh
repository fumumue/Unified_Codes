#!/bin/sh
set -eu
bin=${1:-./hermitian_goppa_shortening_search}
tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT HUP INT TERM

# A zero-noise case must produce a valid design-bound candidate.
"$bin" --channel-p 0 --target-log2 -128 \
  --inner-n-min 4096 --inner-n-max 4096 \
  --inner-t-min 300 --inner-t-max 300 \
  --outer-n-min 4032 --outer-n-max 4032 \
  --top 5 >"$tmp" 2>/dev/null
grep -q '^1,4096,300,496,>=601,4032,258112,4031,2016,>=1,' "$tmp"

# n=900,t=300 cannot pass the conservative k_i >= n_i-12t >= 12 filter.
"$bin" --channel-p 0.30 --target-log2 -128 \
  --inner-n-min 900 --inner-n-max 900 \
  --inner-t-min 300 --inner-t-max 300 \
  --outer-n-min 4032 --outer-n-max 4032 \
  --top 5 >"$tmp" 2>/dev/null
grep -q '# no candidates meet' "$tmp"

echo "Hermitian-Goppa search smoke tests: PASS"
