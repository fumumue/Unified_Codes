#!/bin/bash
# 復号器が「正解」や「誤りの個数」を使っていないことの検査。
#   使い方:  tests/no_oracle_check.sh [unified_codes の実行ファイル]
#   実行ファイルを省略すると、unified_codes.c をビルドする。
set -u
cd "$(dirname "$0")/.."
BIN=${1:-}
if [ -z "$BIN" ]; then
  BIN=/tmp/unified_codes_check
  gcc -O2 -fopenmp unified_codes.c -o "$BIN" -lm || exit 2
fi
export OMP_NUM_THREADS=1
pass=0; fail=0
check() { # check "説明" "条件が真なら成功する式"
  if eval "$2"; then echo "  OK   $1"; pass=$((pass+1)); else echo "  NG   $1"; fail=$((fail+1)); fi
}
grs() { timeout 120 "$BIN" --family classical --code grs --len 31 --k 15 -n 100 "$@" 2>&1 | grep '^# summary'; }
ag()  { timeout 250 "$BIN" --family ag "$@" 2>&1; }

echo "[1] GRS の ECP: 復号器に誤りの個数を渡さない(設計 t=(n-k)/2=8)"
for w in 0 1 3 8; do
  check "誤り $w 個を全て復号できる" "grs -ecp --errors $w | grep -q 'ok 100,'"
done
check "設計値を超える誤り(10個)は、誤訂正せず失敗として検出する" "grs -ecp --errors 10 | grep -q 'ok 0, detected failure 100, miscorrection 0'"

echo "[2] AG の ECP (Hermitian, M=12): 設計 t=10 を固定して、実際の誤りの個数を変える"
for w in 1 5 10; do
  check "誤り $w 個 / 設計 t=10" "ag --curve hermitian --m 6 --M 12 --errors $w --ecp-t 10 -ecp | grep -q '^# ECP  $w of $w .*OK'"
done
check "誤り 10 個 / 設計 t=12" "ag --curve hermitian --m 6 --M 12 --errors 10 --ecp-t 12 -ecp | grep -q '^# ECP  10 of 10 .*OK'"
check "設計値を超える誤り(11個)は OK と表示しない" "! ag --curve hermitian --m 6 --M 12 --errors 11 --ecp-t 10 -ecp | grep -q '^# ECP  11 of 11 .*OK'"
dt() { ag --curve hermitian --m 6 --M 12 --errors "$1" -ecp | grep -o 'designed for t = [0-9]*'; }
check "--ecp-t 省略時の設計値は、実際の誤りの個数(3個と11個)で変わらない" "[ \"\$(dt 3)\" = \"\$(dt 11)\" ] && [ -n \"\$(dt 3)\" ]"
check "--ecp-t 省略時、設計値の範囲内(誤り 11 個)は復号できる" "ag --curve hermitian --m 6 --M 12 --errors 11 -ecp | grep -q '^# ECP  11 of 11 .*OK'"
check "--ecp-t 省略時、設計値(t=12)を超える誤り(13個)は OK と表示しない" "! ag --curve hermitian --m 6 --M 12 --errors 13 -ecp | grep -q '^# ECP  13 of 13 .*OK'"
check "FR/BMS: 既定では、基本限界(tau=19)を超える誤り(21個)でも実際に復号を試み、失敗は FAILED と数える" "ag --curve hermitian --m 6 --M 56 --errors 21 -fr -bms | grep -q '^# FR    FAILED' && ! ag --curve hermitian --m 6 --M 56 --errors 21 -fr -bms | grep -q 'skipped'"
check "FR/BMS: -strict だけが、注入した誤りの個数と tau を比べて実行を飛ばす" "ag --curve hermitian --m 6 --M 56 --errors 21 -fr -bms -strict | grep -q 'FR   skipped'"

echo "[3] -codeword: 本物の符号語を足して受信語を密にしても、復号結果が変わらない"
for c in "--curve hermitian --m 6 --errors 10 --M 40" "--curve klein --m 3 --errors 2" "--curve bbgs --m 6 --errors 40"; do
  out=$(ag $c -codeword)
  check "FR/BMS/VOTE ($c)" "echo \"\$out\" | grep -c ' -> OK' | grep -q '^3$'"
done
check "FR-VOTE (bbgs, 40個)" "ag --curve bbgs --m 6 --errors 40 -frvote -codeword | grep -q '^# FR-VOTE  *40 of 40 .*OK'"
check "ECP + 符号語 (誤り 7 個, 設計 t=10)" "ag --curve hermitian --m 6 --M 12 --errors 7 --ecp-t 10 -ecp -codeword | grep -q '^# ECP  7 of 7 .*OK'"

echo "[4] VOTE の統計は、本当の誤りから独立に計算した値との比較"
check "投票した高次シンドロームがすべて本物と一致する(0 wrong)" "ag --curve bbgs --m 6 --errors 40 | grep -q ' 0 wrong (vs. simulated truth)'"

echo; echo "合格 $pass / 不合格 $fail"
[ "$fail" -eq 0 ]
