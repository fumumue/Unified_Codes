# Unified_Codes: 連接符号DFR・符号族探索ブランチガイド

対象ブランチ: `feature/general-concat-dfr-GPT`  
確認したコミット: `340f2467a62bcad53cf26755ae1dafe7fbf47efb`

この文書は、このブランチに含まれる連接符号DFR計算器、符号族別パラメータ探索、HQC-RMRS比較、Miura曲線の点数検査、および関連テストの目的と使い方をまとめたものです。

## 1. このブランチの目的

このブランチは、複数の符号族を組み合わせた連接符号について、設計パラメータとチャネル誤りモデルから理論的な復号失敗率（DFR: Decoding Failure Rate）の上界を評価し、候補を探索するための研究・設計用ツール群です。

主な用途は次のとおりです。

1. 内符号の復号失敗・消失確率から、外符号を含む二段連接符号のDFR上界を計算する。
2. Goppa、Alternant、Reed–Mullerなどの内符号族と、RSおよび複数のAG曲線族に基づく外符号の候補を探索する。
3. HQC v5.1 Model 1を使ったRM-RS連接構成の理論上界を計算し、他の候補と比較する。
4. Miura (C_{3,4}) の具体的なGF(256)曲線について、アフィン有理点数を全数列挙で検査する。
5. 主要計算器とAG連接アダプターの回帰テストを実行する。

**重要:** このブランチのDFR計算器・探索器は、原則として実際の符号語、生成行列、有限体上の評価点集合、復号器を構築するものではありません。設計距離・次元下界・入力された確率モデルから理論上界を計算します。したがって、候補が出たことは、その符号の具体的構成や実測復号性能を証明しません。

## 2. 機能一覧

| プログラム／スクリプト | 役割 |
|---|---|
| `concat_dfr` | 一般的な二段連接符号のDFR計算・抽象パラメータ探索。誤り・消失確率、BSC、重み分布上界に対応 |
| `concat_family_search` | 符号族を指定した内符号×外符号のDFR候補探索 |
| `search_all_concat_families.sh` | 3種類の内符号族×5種類の外符号族、計15組を順番に探索 |
| `search_concat_auto.sh` | Binary GoppaまたはAlternant内符号とRS外符号の範囲指定付き自動探索 |
| `hqc_rmrs_dfr` | HQC v5.1 Model 1に基づくRM-RS連接構成の理論DFR・パラメータ探索 |
| `compare_hqc_rmrs.sh` | HQC-RMRSの基準値を計算し、同じModel 1の入力確率・DFR上界で代替候補を探索 |
| `miura_c34_verify` | 明示されたMiura (C_{3,4}) 曲線のGF(256)アフィン有理点数を全数列挙 |
| `moffet` | Unified_Codes本体のAG・古典符号関連機能をビルドする既存統合プログラム |

## 3. ビルド

リポジトリのルートで実行します。

ホスト環境:

```sh
make clean
make concat_dfr concat_family_search hqc_rmrs_dfr moffet miura_c34_verify
```

全ターゲットをビルドする場合:

```sh
make
```

OpenMPは任意です。DFR計算器の基本ターゲットはC99でコンパイルされます。Makefileの既定コンパイラ設定はGNU C系で、`moffet` 本体はGNU C11設定です。

### X68000／Motorola 68000向けクロスコンパイル

Makefileには次のターゲットがあります。

```sh
make concat_dfr-x68000
make concat_family_search-x68000
make hqc_rmrs_dfr-x68000
```

コンパイラ名・オプションは環境に合わせて上書きできます。

```sh
make concat_dfr-x68000 \
  X68K_CC=m68k-unknown-elf-gcc \
  X68K_CFLAGS="-O2 -std=gnu99 -m68000 -Wall -Wextra"
```

これはコンパイルターゲットの用意を示すものです。実機またはエミュレータ上での実行、実メモリ使用量、実行速度が検証済みという意味ではありません。また、シェルスクリプトによる一括探索はBash等が使えるホスト環境向けです。X68000ではC実行ファイルを直接実行する運用を想定します。

## 4. 一般的な連接符号DFR計算器: concat_dfr

### 4.1 計算モデル

内符号の各ブロックの復号結果を、外符号から見て次の3状態に分類します。

- 正しいシンボル
- 誤りシンボル
- 消失シンボル

外符号の保証最小距離を (d_o)、誤りシンボル数を (e)、消失シンボル数を (s) とすると、strict bounded-distance decoding（strict BDD）の保証条件は

```text
2e + s < d_o
```

です。

内符号ブロックの誤り確率を (p_e)、消失確率を (p_s) として、ブロック間独立同分布モデルの下で外符号のDFRを対数領域の動的計画法により計算します。極小確率でもアンダーフローを避けるため、`log2(DFR)` を出力します。

### 4.2 入力モード

**モードA: 内符号復号器の確率を直接指定**

`--p-error` と `--p-erasure` を指定します。入力された独立同分布の誤り・消失確率に対する外符号strict BDDのDFR計算です。確率値が実際の内符号・復号器に妥当かどうかは別途確認してください。

```sh
./concat_dfr \
  --outer-n 100 --outer-k 80 --outer-d 21 \
  --p-error 1e-5 --p-erasure 2e-6
```

**モードB: 内符号の保証距離とBSCを指定**

内符号の保証訂正半径 (t_i=\lfloor(d_i-1)/2\rfloor) を使います。BSCの誤り重みが (t_i) を超えたブロックをすべて失敗として数えるため、一般に保守的な上界です。

```sh
./concat_dfr \
  --outer-n 100 --outer-k 80 --outer-d 21 \
  --inner-n 63 --inner-d 11 --channel-p 0.01
```

**モードC: 二元線形内符号の重み分布を使う**

`--inner-weight-file` に非零重み分布を指定し、BSC上のML復号に対するペアワイズ誤り事象の和集合上界を計算します。これは一般に厳密なML DFRではありません。

重み分布ファイルは、各行を「重み 個数」の2列にします。例:

```text
# weight  A_weight
3 1
```

```sh
./concat_dfr \
  --outer-n 100 --outer-k 80 --outer-d 21 \
  --inner-n 3 --inner-weight-file examples/repetition3_weight_enumerator.txt \
  --channel-p 0.01
```

### 4.4 concat_dfr内のAlternant×AGアダプター

`concat_dfr` にもfamily-aware探索の初期アダプターがあります。これは `--inner-family alternant --outer-family ag` を指定する経路で、`concat_family_search` とは別の実装です。

このアダプターは内符号に (k_i\ge n_i-2m_it)、(d_i\ge2t+1) を採用し、外符号に入力済みの曲線データと一点AG設計値を使います。現行の `concat_family_search` のAlternantプロファイルは (k_i\ge n_i-m_it)、(d_i\ge t+1) です。**同じ「Alternant」という名前でも採用する下界が異なるため、両方の結果を同一条件として直接比較しないでください。** どの実装経路・数式を使ったかを実験記録に残してください。

### 4.3 抽象パラメータ探索

`--search` で内外符号の ((n,k,d)) 範囲を列挙できます。

```sh
./concat_dfr --search --target-dfr 2^-128 --channel-p 0.01 \
  --inner-n-min 63 --inner-n-max 127 \
  --inner-d-min 7 --inner-d-max 15 \
  --outer-n-min 40 --outer-n-max 100 \
  --outer-k-min 20 --outer-k-max 60 \
  --outer-d-min 9 --outer-d-max 41 --top 20
```

内符号確率を直接与える探索:

```sh
./concat_dfr --search --target-dfr 2^-128 \
  --p-error 1e-12 --p-erasure 1e-14 \
  --outer-n-min 40 --outer-n-max 100 \
  --outer-k-min 20 --outer-k-max 60 \
  --outer-d-min 9 --outer-d-max 41 --top 20
```

この一般探索で得られる ((n,k,d)) は抽象候補です。そのパラメータを持つ符号が存在することや、特定の符号族で構成できることは自動証明されません。

## 5. 符号族別探索: concat_family_search

### 5.1 対応する内符号

| 指定 | 符号族 | この実装で使う設計値 |
|---|---|---|
| `goppa` | 二元Goppa | (k_i\ge n_i-m_it)、(d_i\ge2t+1) |
| `alternant` | 二元Alternant | (k_i\ge n_i-m_it)、(d_i\ge t+1) |
| `rm` | Reed–Muller (RM(r,m)) | (n_i=2^m)、(k_i=\sum_{j=0}^{r}\binom mj)、(d_i=2^{m-r}) |

Goppa・Alternantの値はこの探索器が採用する下界です。具体的な多項式や符号の構成・次元を生成して確認する処理ではありません。

### 5.2 対応する外符号

| `--curve` | 外符号・曲線プロファイル | 入力・算出方法 |
|---|---|---|
| `rs` | RS/GRS | `--outer-m`、`--outer-n`、外符号次元範囲を指定。距離は (n-k+1) |
| `hermite` | Hermite曲線 | (q) からGF((q^2))、(n=q^3)、(g=q(q-1)/2) |
| `suzuki` | Suzuki曲線 | 標準プロファイルから有限体次数、評価点数、属数を算出 |
| `miura` | Miura (C_{a,b}) 型 | 互いに素な (a,b) を指定し (g=(a-1)(b-1)/2)。体次数と評価点数は入力 |
| `bbgs` | BBGS | (q)、体次数、評価点数、属数を入力 |

AG外符号には一点評価符号の設計下界

```text
k_o >= M + 1 - g
d_o >= n_o - M
```

を使用します。RSでは (d_o=n_o-k_o+1) を使います。

Hermite・Suzukiの式はコード内の標準プロファイルです。一方、Miura・BBGSの入力値は曲線そのものを構成して認証した値ではありません。MiuraについてはSerre点数上界を超える入力を拒否しますが、上界以内であることは、その点数を持つ曲線の存在証明ではありません。BBGSについても曲線の存在・非特異性・点数を自動認証しません。

### 5.3 基本例

Binary Goppa内符号とHermite外符号:

```sh
./concat_family_search --curve hermite --q 4 \
  --inner-family goppa \
  --goppa-m 8 --goppa-n-min 128 --goppa-n-max 255 \
  --goppa-t-min 2 --goppa-t-max 8 \
  --channel-p 0.01 --target-log2 -128 --sort rate --top 20
```

Goppa内符号とRS外符号:

```sh
./concat_family_search --curve rs --outer-m 8 --outer-n 255 \
  --outer-k-min 200 --outer-k-max 230 \
  --inner-family goppa \
  --goppa-m 8 --goppa-n-min 128 --goppa-n-max 255 \
  --goppa-t-min 2 --goppa-t-max 8 \
  --channel-p 0.01 --target-log2 -128 --sort rate --top 20
```

RM(1,5)内符号とBBGS外符号の回帰テストに対応する形式:

```sh
./concat_family_search --inner-family rm --rm-m 5 --rm-r 1 \
  --curve bbgs --q 4 --outer-m 6 --outer-n 1009 --outer-g 123 \
  --channel-p 0.01 --target-log2 -128 \
  --outer-M-min 246 --outer-M-max 246
```

Alternant内符号とMiura外符号の指定例:

```sh
./concat_family_search --inner-family alternant \
  --curve miura --a 3 --b 4 --outer-m 6 --outer-n 96 \
  --channel-p 0.01 --target-log2 -128 \
  --goppa-m 6 --goppa-n-min 20 --goppa-n-max 63 \
  --goppa-t-min 1 --goppa-t-max 4 \
  --outer-M-min 6 --outer-M-max 20
```

コマンドの全オプション:

```sh
./concat_family_search --help
```

### 5.4 探索結果の読み方

CSVの主な列:

| 列 | 意味 |
|---|---|
| `inner_family` | 内符号族 |
| `m,n,t` | 内符号の体次数・長さ・設計パラメータ |
| `k_lower` | 内符号の次元下界 |
| `k_inner_selected` | 連接に使うものとして選択した内符号次元 |
| `d_inner_lower` | 内符号の距離下界 |
| `outer_curve` | 外符号の曲線・符号プロファイル |
| `n_outer,g,M_or_k` | 外符号の評価点数・属数・除数次数またはRS次元 |
| `k_outer,d_outer_lower` | 外符号の次元・距離下界 |
| `concat_n_bits` | 連接後のビット長 |
| `concat_k_selected` | 選択次元から得る連接後の次元 |
| `concat_d_lower` | 距離下界の積 |
| `log2_DFR_upper` | DFR上界の二進対数 |
| `rate` | 連接後の符号化率 |

`--sort rate` は符号化率の高い候補を優先し、同率ならDFR上界が小さい候補を優先します。`--sort dfr` は指定DFR区間の上端に近い候補を優先します。`--rate-min`、`--rate-max` で符号化率の範囲を指定できます。

この実装は内符号の選択次元が外符号シンボル幅以上であることを確認し、既定では外符号シンボル幅と同じ次元を選びます。ただし、必要な有限体線形部分符号の具体的な埋め込みを構成・証明するものではありません。

### 5.5 15組のファミリーをまとめて探索

`search_all_concat_families.sh` は、内符号3種類（Goppa、Alternant、RM）と外符号5種類（RS、Hermite、Miura、BBGS、Suzuki）の組み合わせを実行します。

```sh
make concat_family_search
chmod +x search_all_concat_families.sh
./search_all_concat_families.sh > all_best.csv 2> all_search.log
```

既定値は比較用の探索プロファイルであり、全パラメータ空間を網羅する設定ではありません。環境変数で範囲を変更できます。例えば:

```sh
TOP=5 CHANNEL_P=0.01 DFR_MIN=-132 DFR_MAX=-128 \
RATE_MIN=0.40 RATE_MAX=0.50 \
GOPPA_M_MIN=8 GOPPA_M_MAX=8 INNER_N_MIN=16 INNER_N_MAX=32 \
GOPPA_T_MIN=1 GOPPA_T_MAX=2 \
./search_all_concat_families.sh > all_best.csv 2> all_search.log
```

CSVとログを確認します。

```sh
column -s, -t < all_best.csv
cat all_search.log
```

### 5.6 RS外符号の範囲を細かく自動探索

`search_concat_auto.sh` はBinary GoppaまたはAlternant内符号とRS外符号の組み合わせを、外符号の体次数・長さなどを変えながら有限範囲で探索します。

```sh
make concat_family_search
sh search_concat_auto.sh --help
sh search_concat_auto.sh \
  --inner-family goppa \
  --channel-p 0.01 --target-min -132 --target-max -128 \
  --outer-m-min 4 --outer-m-max 8 \
  --outer-n-min 32 --outer-n-max 255 \
  --inner-m-min 6 --inner-m-max 10 \
  --inner-n-min 32 --inner-n-max 255 \
  --inner-t-min 1 --inner-t-max 8 \
  --max-runs 500 --top 100 --output concat_auto_results.csv
```

`--max-runs` またはCプログラム側の安全上限に達すると、結果は部分探索となり、スクリプトは終了コード1を返します。CSV内の `search_status` と標準エラーの警告を確認してください。部分結果を全範囲の最適解と解釈してはいけません。

## 6. HQC-RMRS理論DFR計算器

`hqc_rmrs_dfr` は、HQC v5.1 Model 1の誤りモデルから座標誤り確率 (p^*) を導き、複製RM(1,7)内符号とGF(256)上の短縮RS外符号の連接構成についてDFR上界を探索します。

基本例:

```sh
make hqc_rmrs_dfr
./hqc_rmrs_dfr --preset hqc1 --target-dfr 128 --ram-kb 1024 --max-r 8
```

対応するプリセットは `hqc1`、`hqc3`、`hqc5` です。パラメータを個別指定する場合は `--help` を確認してください。

主なオプション:

| オプション | 意味 |
|---|---|
| `--preset hqc1\|hqc3\|hqc5` | HQCパラメータセット |
| `--security-bits N` | RS側メッセージ長に対応するセキュリティビット数 |
| `--target-dfr N` | 要求するDFR指数（DFR ≤ (2^{-N})） |
| `--ram-kb N` | RAM計画上限（KiB） |
| `--max-r N` | RM反復・複製パラメータの探索上限 |
| `--reference` | 比較用の機械可読REFERENCE行を出力 |

比較用の基準値を出す:

```sh
./hqc_rmrs_dfr --preset hqc1 --reference
```

HQC基準と代替連接候補を連続して比較する:

```sh
make concat_dfr hqc_rmrs_dfr
sh compare_hqc_rmrs.sh hqc1 \
  --inner-family alternant --outer-family ag \
  --inner-m-min 6 --inner-m-max 6 \
  --inner-n-min 20 --inner-n-max 63 \
  --inner-t-min 1 --inner-t-max 4 \
  --outer-ag-curve cab-a3-b4 --outer-ag-m 6 \
  --outer-ag-n 96 --outer-ag-g 3 \
  --outer-ag-M-min 6 --outer-ag-M-max 20
```

この計算器の結果はHQC v5.1 Model 1に基づく独立座標近似の上界です。公式パラメータのDFR評価で使われる相関を扱うModel 2と同一ではありません。暗号安全性全体の証明でもありません。RAM値は計画用見積りであり、対象CPUでの実測値ではありません。

## 7. Miura C_{3,4} の具体的な点数検査

`miura_c34_verify` は次の明示的な曲線をGF(256)上で全数列挙します。

```text
y^3 + alpha^101*y = x^4 + alpha^29*x^2 + alpha^18*x + 1
```

有限体は多項式 (z^8+z^4+z^3+z^2+1)（0x11d）で表現し、(alpha=z) とします。プログラムは原始元の確認を行ったうえで、全256×256組のアフィン点を調べます。期待値はアフィン有理点352個、無限遠点を1個加えた射影有理点353個です。

```sh
make miura_c34_verify
./miura_c34_verify
make test-miura-c34
```

この検査はこの具体的な方程式の点数確認です。任意のMiura (C_{a,b}) 曲線を自動生成・検証するものではなく、AG符号を構成する処理でもありません。

## 8. テスト

このブランチのMakefileにある主なテストターゲット:

```sh
make test-concat-dfr
make test-family-dfr
make test-miura-c34
make test-auto-family-dfr
make test-hqc-rmrs-dfr
make test-ag-concat-alternant
```

まとめて実行する場合:

```sh
make concat_dfr concat_family_search hqc_rmrs_dfr moffet miura_c34_verify
make test-concat-dfr
make test-family-dfr
make test-miura-c34
make test-auto-family-dfr
make test-hqc-rmrs-dfr
make test-ag-concat-alternant
```

テストスクリプトは、DFR計算、Hermite/Miura/BBGS/Suzuki/RSの入力経路、Goppa/Alternant/RM内符号、Miura点数上界の拒否動作、RM-RS基準行、Alternant×AGのスモークテストなどを確認します。

このREADME作成時点ではソースコード・テストスクリプト・Makefileを読んでテスト項目を整理しています。ここに列挙したテストをこの文書作成のために実行した、または全件PASSしたという意味ではありません。実行結果は利用者の環境で上記コマンドを実行して確認してください。

## CIワークフローについて

`.github/workflows/dfr-regression.yml` は、ビルドとDFR/AG連接回帰テストを実行するワークフローです。ただし、確認したファイルではpush/pull_requestの対象ブランチが `feature/general-concat-dfr` に限定されています。したがって、**このREADMEの対象である `feature/general-concat-dfr-GPT` へのpushだけでは、このワークフローが自動起動する設定になっていません。** GPTブランチ上でCIを有効にしたい場合は、workflowのbranches設定を見直してください。

## 9. DFR値を解釈するときの共通注意

- DFRは指定した確率モデルとstrict BDD条件に対する理論上界です。実際の復号器で測定した失敗率ではありません。
- 内符号の保証半径を超えた誤りをすべて失敗と数える方式は、実際の復号器が半径外で訂正できる場合も成功として数えないため保守的です。
- ブロック間独立同分布を仮定します。バースト誤りやブロック間相関は、別途モデル化しない限り含まれません。
- 距離・次元の下界は、具体的な符号構成の存在を自動的に証明しません。
- Miura/BBGSの入力値は、曲線の存在・非特異性・有理点数を完全に認証するものではありません。
- 連接に必要な部分符号の存在・埋め込み、有限体の具体的な基底・写像も、探索器が自動構成するものではありません。
- 探索上限に達した結果は部分探索です。ログと終了コードを必ず確認してください。
- HQC-RMRSはModel 1の比較用モデルであり、Model 2の相関を含む公式DFR値や暗号安全性全体と同一視しないでください。
- X68000向けMakefileターゲットが存在することと、実機での速度・RAM適合が確認済みであることは別です。

## 10. 関連ドキュメント

- [汎用連接符号DFR計算器の詳細](README_CONCAT_DFR_ja.md)
- [HQC-RMRS理論DFR計算器の詳細](README_HQC_DFR_ja.md)
- [曲線族・連接符号パラメータ探索ガイド](CURVE_SEARCH_GUIDE_ja.md)
- [リポジトリ全体の説明](README.md)

## 11. 再現可能な実験記録

実験結果を共有するときは、少なくとも次を一緒に保存してください。

```sh
git rev-parse HEAD
gcc --version | head -n 1
make clean
make concat_dfr concat_family_search hqc_rmrs_dfr miura_c34_verify
make test-concat-dfr
make test-family-dfr
make test-miura-c34
make test-hqc-rmrs-dfr
```

実行コマンド、標準出力、標準エラー、終了コード、使用したパラメータを残してください。探索結果だけでなく、どのコミットのどのモデルで得た値かを追跡できるようにします。
