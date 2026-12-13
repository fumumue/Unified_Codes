#!/bin/sh
set -eux
BIN=${1:-./concat_family_search}

# Hermite curve, Binary Goppa inner.
OUT=$("$BIN" --curve hermite --q 2 --channel-p 0.01 --target-log2-min -1000 --target-log2-max 0 \
  --goppa-m 3 --goppa-k 3 --goppa-n-min 7 --goppa-n-max 7 \
  --goppa-t-min 1 --goppa-t-max 1 --outer-M-min 2 --outer-M-max 3)
printf '%s\n' "$OUT" | grep -Fq 'accepted_log2_DFR_interval=[-1000, 0]'
printf '%s\n' "$OUT" | grep -Fq 'inner_decoder=Patterson-guaranteed-radius abstraction; decoder execution is not simulated'
printf '%s\n' "$OUT" | grep -Fq 'inner_DFR_bound=P[Bin(n_inner,channel_p)>t], using binary Goppa d>=2t+1'
printf '%s\n' "$OUT" | grep -Fq 'outer_decoder=one-point-AG designed-distance strict BDD abstraction; Feng-Rao order-bound decoding is not evaluated'
printf '%s\n' "$OUT" | grep -Fq 'outer_distance_bound=d_outer>=n_outer-M'
printf '%s\n' "$OUT" | grep -q 'goppa,3,7,1,4,3,2,>=3,AG,hermite,2,8,1'

# Miura C_ab profile.
OUT=$("$BIN" --curve miura --a 2 --b 3 --outer-m 3 --outer-n 10 \
  --channel-p 0.01 --target-log2 -1 --goppa-m 4 \
  --goppa-n-min 15 --goppa-n-max 15 --goppa-t-min 1 --goppa-t-max 1 \
  --outer-M-min 2 --outer-M-max 3)
printf '%s\n' "$OUT" | grep -q 'curve=miura'
printf '%s\n' "$OUT" | grep -q 'Miura C_ab: a=2,b=3'

# Miura point-count bound: GF(256), genus 3 has at most 352 affine points.
if "$BIN" --curve miura --a 3 --b 4 --outer-m 8 --outer-n 4096 \
  --channel-p 0.01 --target-log2 -128 --goppa-m 8 \
  --goppa-n-min 16 --goppa-n-max 16 --goppa-t-min 1 --goppa-t-max 1 \
  --outer-M-min 250 --outer-M-max 251 >/dev/null 2>miura_bound_test.err; then
    echo "FAIL: impossible Miura point count was accepted" >&2
    rm -f miura_bound_test.err
    exit 1
fi
grep -Fq 'exceeds the Serre upper bound 352' miura_bound_test.err
rm -f miura_bound_test.err

# A point-count-feasible Miura profile is accepted (existence still needs a concrete curve).
OUT=$("$BIN" --curve miura --a 3 --b 4 --outer-m 8 --outer-n 352 \
  --channel-p 0.01 --target-log2-min -132 --target-log2-max -128 \
  --rate-min 0.30 --rate-max 0.40 --goppa-m 8 \
  --goppa-n-min 16 --goppa-n-max 16 --goppa-t-min 1 --goppa-t-max 1 \
  --outer-M-min 250 --outer-M-max 251)
printf '%s\n' "$OUT" | grep -q 'goppa,8,16,1,8,8,8,>=3,AG,miura,8,352,3,251,249,>=101'

# BBGS profile.
OUT=$("$BIN" --curve bbgs --q 4 --outer-m 6 --outer-n 20 --outer-g 2 \
  --channel-p 0.01 --target-log2 -1 --goppa-m 6 \
  --goppa-n-min 32 --goppa-n-max 32 --goppa-t-min 1 --goppa-t-max 1 \
  --outer-M-min 4 --outer-M-max 5)
printf '%s\n' "$OUT" | grep -q 'curve=bbgs'
printf '%s\n' "$OUT" | grep -q 'BBGS: q=4'

# Suzuki curve: q=8, q0=2, n=64, genus=14 over GF(8).
OUT=$("$BIN" --curve suzuki --q 8 --channel-p 0.01 --target-log2 -1 \
  --goppa-m 7 --goppa-n-min 15 --goppa-n-max 15 \
  --goppa-t-min 1 --goppa-t-max 1 --outer-M-min 56 --outer-M-max 56)
printf '%s\n' "$OUT" | grep -q 'Suzuki:.*q=8, q0=2, n=q\^2=64, g=q0(q-1)=14'

# RS outer and requested inner dimension.
OUT=$("$BIN" --curve rs --outer-m 4 --outer-n 15 --outer-k 7 \
  --channel-p 0.01 --target-log2 -1 --goppa-m 4 --goppa-k 5 \
  --goppa-n-min 12 --goppa-n-max 12 --goppa-t-min 1 --goppa-t-max 1)
printf '%s\n' "$OUT" | grep -q 'curve=rs'
printf '%s\n' "$OUT" | grep -q 'RS/GRS: GF(2\^4), n=15'
printf '%s\n' "$OUT" | grep -q 'goppa,4,12,1,8,5,4,>=3,RS,rs,4,15,0,7,7,>=9'

# Alternant inner + RS outer.
OUT=$("$BIN" --inner-family alternant --curve rs --outer-m 3 --outer-n 7 \
  --outer-k 4 --channel-p 0.01 --target-log2 -1 --goppa-m 4 \
  --goppa-n-min 12 --goppa-n-max 12 --goppa-t-min 2 --goppa-t-max 2)
printf '%s\n' "$OUT" | grep -q 'alternant,4,12,2,4,3,3,>=3,RS,rs,3,7,0,4,4,>=4'


# RM(1,5) inner [32,6,16] + BBGS outer over GF(64).
OUT=$("$BIN" --inner-family rm --rm-m 5 --rm-r 1 \
  --curve bbgs --q 4 --outer-m 6 --outer-n 1009 --outer-g 123 \
  --channel-p 0.01 --target-log2 -128 --outer-M-min 246 --outer-M-max 246)
printf '%s\n' "$OUT" | grep -q 'model=rm-inner+AG-outer'
printf '%s\n' "$OUT" | grep -q 'rm,5,32,1,6,6,6,>=16,AG,bbgs,6,1009,123'
printf '%s\n' "$OUT" | grep -q 'RM inner: exact parameters'

# RM inner with the other requested one-point AG families.
OUT=$("$BIN" --inner-family rm --rm-m 2 --rm-r 1 --curve hermite --q 2 \
  --channel-p 0.01 --target-log2 -1 --outer-M-min 2 --outer-M-max 2)
printf '%s\n' "$OUT" | grep -q 'rm,2,4,1,3,2,2,>=2,AG,hermite,2,8,1'
OUT=$("$BIN" --inner-family rm --rm-m 3 --rm-r 1 --curve suzuki --q 8 \
  --channel-p 0.01 --target-log2 -1 --outer-M-min 28 --outer-M-max 28)
printf '%s\n' "$OUT" | grep -q 'rm,3,8,1,4,3,3,>=4,AG,suzuki,3,64,14'
OUT=$("$BIN" --inner-family rm --rm-m 5 --rm-r 1 --curve miura --a 3 --b 4 \
  --outer-m 6 --outer-n 96 --channel-p 0.01 --target-log2 -1 \
  --outer-M-min 6 --outer-M-max 6)
printf '%s\n' "$OUT" | grep -q 'rm,5,32,1,6,6,6,>=16,AG,miura,6,96,3'

echo "concat family DFR tests: PASS"
