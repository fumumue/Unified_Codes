#!/bin/sh
# リポジトリのルートで実行する。concat_search 一式を取り込み、ビルドして検査する。
#   1. concat_dfr.c に、main() を囲む #ifndef CONCAT_DFR_NO_MAIN を足す(動作は変わらない)
#   2. concat_dfr と concat_search をビルドする
#   3. tests/concat_search_check.sh を走らせる
set -e
[ -f concat_dfr.c ] && [ -f concat_search.c ] || {
    echo "リポジトリのルートで実行してください(concat_dfr.c と concat_search.c が必要)"; exit 1; }
if grep -q CONCAT_DFR_NO_MAIN concat_dfr.c; then
    echo "concat_dfr.c: すでに変更済み"
else
    grep -q '^static void usage(const char \*p)' concat_dfr.c || {
        echo "concat_dfr.c に 'static void usage(const char *p)' が見つかりません。変更しませんでした"; exit 1; }
    cp concat_dfr.c concat_dfr.c.orig
    awk '/^static void usage\(const char \*p\)/ && !d {
             print "#ifndef CONCAT_DFR_NO_MAIN /* concat_search.c が計算部品だけを再利用するための印 */"; d=1 }
         { print }
         END { print "#endif /* CONCAT_DFR_NO_MAIN */" }' concat_dfr.c.orig > concat_dfr.c
    echo "concat_dfr.c: 2 行を足した(元は concat_dfr.c.orig)"
fi
cc -O2 -std=c99 -Wall -Wextra -o concat_dfr concat_dfr.c -lm
cc -O2 -std=c99 -Wall -Wextra -o concat_search concat_search.c -lm
chmod +x tests/concat_search_check.sh
tests/concat_search_check.sh ./concat_dfr ./concat_search
