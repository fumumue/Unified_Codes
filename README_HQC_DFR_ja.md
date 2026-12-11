# HQC-RMRS DFR 計算・パラメータ探索

`hqc_rmrs_dfr.c` は、内符号に複製 Reed--Muller `RM(1,7)`、外符号に短縮 Reed--Solomon `RS[n1,k1]` を使う RMRS 連接符号の理論 DFR 上界を計算し、条件を満たす候補を探索する C プログラムです。

## 理論モデル

HQC Specification v5.1 Section 6.1 の **Model 1** を実装しています。

1. 固定重み `(n, omega, omega_r, omega_e)` から、Proposition 6.1.1/6.1.2 の式で座標誤り確率 `p*` を計算します。
2. 内側の複製 RM 符号について、Proposition 6.1.4 の改良上界を計算します。複製数 `r` に対して長さは `128r`、最小距離は `64r` です。
3. 外側 RS 符号の誤り訂正能力 `t1=floor((n1-k1)/2)` を使い、Theorem 6.1 の二項分布上界を計算します。

確率が非常に小さい場合にも値を失わないよう、内部計算は `log2(DFR)` 領域で行います。

**重要:** これは Model 1 の上界です。HQC v5.1 の公式パラメータ表に記載された DFR は、ブロック間の依存性を扱う改良 Model 2 に基づいています。このプログラムは Model 2 を実装していません。また、DFRだけで暗号安全性全体を評価するものではありません。

## ビルド

通常の GCC:

```sh
make hqc_rmrs_dfr
make test-hqc-rmrs
```

X68000 向け GCC（コンパイラ名は環境に合わせて変更）:

```sh
make hqc_rmrs_dfr-x68000 X68K_CC=m68k-unknown-elf-gcc
```

直接ビルドする場合:

```sh
gcc -O2 -std=c99 -Wall -Wextra hqc_rmrs_dfr.c -lm -o hqc_rmrs_dfr
```

## 実行例

HQC-1 の固定重みを初期値にし、128-bit メッセージ、DFR 上界 2^-128 以下、RAM 計画値 1024 KiB で探索:

```sh
./hqc_rmrs_dfr --preset hqc1 --security-bits 128 --target-dfr 128 --ram-kb 1024 --max-r 8
```

HQC-3 / HQC-5:

```sh
./hqc_rmrs_dfr --preset hqc3 --target-dfr 192 --ram-kb 1024 --max-r 8
./hqc_rmrs_dfr --preset hqc5 --target-dfr 256 --ram-kb 1024 --max-r 8
```

独自の固定重みを指定:

```sh
./hqc_rmrs_dfr --n 17669 --omega 67 --omega-r 76 --omega-e 76 \
  --security-bits 128 --target-dfr 128 --ram-kb 512 --max-r 8
```

## オプション

| オプション | 意味 |
|---|---|
| `--preset hqc1|hqc3|hqc5` | HQC v5.1 の固定重みを設定 |
| `--n N` | QC ベクトルの長さ |
| `--omega W` | `x,y` の重み |
| `--omega-r WR` | `r1,r2` の重み |
| `--omega-e WE` | `e` の重み |
| `--security-bits B` | メッセージ次元を B bit とする。RS 次元は B/8 |
| `--target-dfr BITS` | `DFR <= 2^-BITS` を要求 |
| `--ram-kb KB` | RAM の計画上限 |
| `--max-r R` | 探索する RM 複製数の上限（1～16） |
| `--top N` | 条件を満たす候補を連接長順に最大 N 組表示（1～10、既定5） |

探索対象は `GF(256)` 上の短縮 RS 符号で、`k1=security-bits/8`、`k1<n1<=255` とします。条件を満たす候補のうち、連接符号長 `n1*128*r` が最小（符号化率が最大）になるものを選びます。

## X68000 の RAM・処理量について

表示する RAM 計画値は、連接ビット列を全て保持する想定の `16*n1*r` byte、RS 入出力記号領域 `2*n1` byte、固定作業領域 768 byte の合計です。実際の復号器のメモリ使用量を測定した値ではなく、HQC 全体の `n` bit ベクトルやOS/RTOSの領域も含みません。

処理量表示も比較用の相対指標であり、68000のクロック数や実測時間ではありません。実機のRAMマップ、Cライブラリ、スタック、実行時間を測定してから `--ram-kb` と探索範囲を決めてください。

## 参考

- [HQC Specification v5.1 (2026-11-09)](https://pqc-hqc.org/doc/hqc_specifications_v5.1.pdf), Section 6.1.1–6.1.3（Model 1、Propositions 6.1.1–6.1.4、Theorem 6.1）。
