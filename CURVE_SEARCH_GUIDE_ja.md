# 曲線族・連接符号パラメータ探索ガイド

この文書は、`concat_family_search` を使って、内符号と外符号（RS または一点 AG 評価符号）のパラメータを探索する手順を説明します。

> **重要：このプログラムは有限体上の曲線を自動生成・探索・証明するソフトウェアではありません。**
> 曲線族ごとの既知の公式、または利用者が入力した曲線データから、符号パラメータと理論 DFR 上界を評価します。特に Miura と BBGS では、曲線の存在・非特異性・有理点数を別途確認する必要があります。

## 1. 対応する組み合わせ

### 内符号

| 指定 | 符号 | パラメータ・評価 |
|---|---|---|
| `goppa` | 二元 Goppa | `m,n,t`。次元下界 (k_i\ge n_i-mt)、距離下界 (d_i\ge 2t+1) |
| `alternant` | Alternant | `m,n,t`。この実装の評価は (k_i\ge n_i-mt)、(d_i\ge t+1) |
| `rm` | 二元 Reed--Muller (RM(r,m)) | 長さ・次元・距離を既知の式から計算 |

RM 符号では
[
n_i=2^m,\qquad
k_i=\sum_{j=0}^{r}\binom{m}{j},\qquad
d_i=2^{m-r}.
]

### 外符号

| `--curve` | 曲線族・符号 | パラメータの扱い |
|---|---|---|
| `rs` | Reed--Solomon / GRS | 有限体次数、長さ、次元を指定 |
| `hermite` | Hermite（Hermitian） | (q) から有限体・長さ・属数を標準式で設定 |
| `suzuki` | Suzuki | (q=2^{2s+1}) から有限体・長さ・属数を標準式で設定 |
| `miura` | Miura (C_{a,b}) 型 | (a,b) から属数を計算。有限体次数・長さは利用者が指定 |
| `bbgs` | BBGS | (q)、有限体次数、長さ、属数を利用者が指定 |

一点 AG 評価符号について、プログラムは設計下界
[
k_o\ge M+1-g,\qquad d_o\ge n_o-M
]
を使います。ここで (g) は属数、(n_o) は評価点数、(M) は一点の極因子の次数です。

## 2. ビルドとヘルプ

リポジトリのルートで実行します。

```sh
make concat_family_search
./concat_family_search --help
```

C コンパイラと数学ライブラリを使ってビルドします。探索用シェルスクリプト `search_all_concat_families.sh` は Bash が動作するホスト環境向けです。X68000 など Bash がない環境では、C 実行ファイルを直接実行してください。

## 3. 基本的な実行形式

```sh
./concat_family_search \
  --inner-family goppa \
  --curve hermite \
  --q 16 \
  --channel-p 0.01 \
  --target-log2 -128 \
  --sort rate \
  --top 20
```

上は実行形式の例です。探索範囲を狭めるオプションを省略した場合は、プログラムの既定値が使われます。実際の実験では、内符号・外符号の範囲を明示してください。

主な共通オプション：

| オプション | 意味 |
|---|---|
| `--inner-family goppa\|alternant\|rm` | 内符号族 |
| `--channel-p P` | BSC のビット誤り確率 |
| `--target-log2 X` | DFR 上界を (2^X) 以下にする条件 |
| `--target-log2-min L --target-log2-max U` | (log_2(DFR)) の許容区間 |
| `--rate-min R --rate-max R` | 連接後の符号化率の許容区間 |
| `--sort rate` | 符号化率の高い候補を優先 |
| `--sort dfr` | DFR の上界が許容区間の上端に近い候補を優先 |
| `--top N` | 表示する候補数 |

`--target-log2 -128` は「DFR が (2^{-128}) 以下」という上限制約です。`--target-log2-min -132 --target-log2-max -128` は、その間に入る候補だけを残す区間指定です。後者では、より小さい DFR（例えば (2^{-200})）は区間外として除外されます。

## 4. 曲線族ごとの指定方法

### 4.1 Hermite 曲線

```sh
./concat_family_search \
  --inner-family goppa \
  --curve hermite --q 16 \
  --goppa-m-min 8 --goppa-m-max 8 \
  --goppa-n-min 16 --goppa-n-max 16 \
  --goppa-t-min 1 --goppa-t-max 1 \
  --outer-M-min 3780 --outer-M-max 3783 \
  --channel-p 0.01 --target-log2-min -132 --target-log2-max -128 \
  --rate-min 0.40 --rate-max 0.50 --sort rate --top 10
```

Hermite は (q) を 2 のべきとして指定します。実装では
[
\mathbb F_{q^2},\qquad n_o=q^3,\qquad g=\frac{q(q-1)}2
]
を使用します。したがって `--q 16` の場合、有限体は GF(256)、評価点数は 4096、属数は 120 です。

### 4.2 Suzuki 曲線

```sh
./concat_family_search \
  --inner-family rm --rm-m 5 --rm-r 1 \
  --curve suzuki --q 8 \
  --outer-M-min 28 --outer-M-max 50 \
  --channel-p 0.01 --target-log2 -128 --sort rate --top 10
```

(q=2^{2s+1})、(s\ge1) が必要です。例えば (q=8) では有限体 GF(8)、評価点数 (q^2=64)、(q_0=2)、属数 (g=q_0(q-1)=14) です。Suzuki の (q) は Hermite の (q) と有限体の意味が異なるため、混同しないでください。

### 4.3 Miura (C_{a,b}) 型

一般の Miura 入力では、互いに素な a,b に対して属数の上界
[
g\le\frac{(a-1)(b-1)}2
]
を使います。滑らかなアフィン曲線である場合に等号が成立します。有限体次数と評価点数は入力しますが、任意の入力値が実在する曲線に対応するとは限りません。

**重要：有理点数の上界も検査します。** GF(Q) 上の種数 g の滑らかな射影曲線には Serre の上界
[
#C(\mathbb F_Q)\le Q+1+g\lfloor2\sqrt Q\rfloor
]
があります。Miura の一点モデルでは無限遠点を1個除いて評価するため、
[
n_o\le Q+g\lfloor2\sqrt Q\rfloor
]
でなければなりません。探索プログラムは、この必要条件を超える入力を拒否します。ただし上界以内であっても、曲線の存在や指定数の点の存在を証明したことにはなりません。

#### 具体例：GF(256) 上の Miura C_3^4

文献に掲載された次の具体的な曲線を対象に、専用プログラムで全アフィン点を列挙できます。

[
y^3+\alpha^{101}y=x^4+\alpha^{29}x^2+\alpha^{18}x+1,
]
ここで \alpha は \alpha^8+\alpha^4+\alpha^3+\alpha^2+1=0 を満たす GF(256) の原始元です。この曲線はアフィン有理点352個を持ち、無限遠点を加えた353個は種数3の Serre 上界に一致します。

~~~sh
make miura_c34_verify
./miura_c34_verify
make test-miura-c34
~~~

この確認済み曲線に対する探索例：

~~~sh
./concat_family_search \
  --inner-family goppa \
  --curve miura --a 3 --b 4 \
  --outer-m 8 --outer-n 352 \
  --goppa-m 8 --goppa-k 8 \
  --goppa-n-min 16 --goppa-n-max 16 \
  --goppa-t-min 1 --goppa-t-max 1 \
  --outer-M-min 250 --outer-M-max 251 \
  --channel-p 0.01 --target-log2-min -132 --target-log2-max -128 \
  --rate-min 0.30 --rate-max 0.40 --sort rate --top 10
~~~

この例の符号化率は約35.37%です。したがって、前に使っていた40〜50%の条件には入りません。以前の GF(256)、種数3、評価点4096という入力は点数上界に反するため、候補から除外されます。

点数検査プログラムは、この具体的な方程式の全アフィン点を列挙します。任意の C_{a,b} 曲線の点数を自動探索するものではありません。

### 4.4 BBGS 曲線

```sh
./concat_family_search \
  --inner-family goppa \
  --curve bbgs --q 8 --outer-m 8 --outer-n 4096 --outer-g 120 \
  --goppa-m-min 8 --goppa-m-max 8 \
  --goppa-n-min 16 --goppa-n-max 16 \
  --goppa-t-min 1 --goppa-t-max 1 \
  --outer-M-min 3780 --outer-M-max 3783 \
  --channel-p 0.01 --target-log2-min -132 --target-log2-max -128 \
  --rate-min 0.40 --rate-max 0.50 --sort rate --top 10
```

BBGS では `--q`、`--outer-m`、`--outer-n`、`--outer-g` をすべて指定します。これらは入力値として扱われ、曲線の存在・非特異性・有理点数の整合性はプログラム内で認証されません。文献・既知の構成・別の有限体計算などで入力値の根拠を確認してください。

### 4.5 Reed--Solomon / GRS

```sh
./concat_family_search \
  --inner-family goppa \
  --curve rs --outer-m 8 --outer-n 255 \
  --outer-k-min 200 --outer-k-max 230 \
  --goppa-m-min 8 --goppa-m-max 8 \
  --goppa-n-min 16 --goppa-n-max 16 \
  --goppa-t-min 1 --goppa-t-max 1 \
  --channel-p 0.01 --target-log2 -128 \
  --rate-min 0.40 --rate-max 0.50 --sort rate --top 10
```

RS/GRS は `--outer-m`、`--outer-n` と次元 `--outer-k-min/max` を指定します。長さは (n_o\le 2^m-1) である必要があります。

## 5. 内符号の指定

### Goppa / Alternant

`--goppa-m-min/max`、`--goppa-n-min/max`、`--goppa-t-min/max` で探索範囲を指定します。単一値にしたい場合は min と max に同じ値を指定します。

`--inner-k K`（別名 `--goppa-k K`）を指定すると、連接に使用する内符号の選択次元を指定できます。省略時は外符号のシンボル幅 (m_o) を使用します。選択次元は、内符号の次元下界を超えてはなりません。

### Reed--Muller

```sh
--inner-family rm --rm-m 5 --rm-r 1
```

これは (RM(1,5)=[32,6,16]) を指定する例です。外符号のシンボル幅以上の次元を持つ必要があります。

## 6. 15組の候補をまとめて探索する

`search_all_concat_families.sh` は、内符号3種類（Goppa / Alternant / RM）と外符号5種類（RS / Hermite / Miura / BBGS / Suzuki）の組み合わせを順に実行します。

```sh
make concat_family_search
chmod +x search_all_concat_families.sh
./search_all_concat_families.sh > all_best.csv 2> all_search.log
```

CSV とログを確認します。

```sh
column -s, -t < all_best.csv
cat all_search.log
```

既定値は比較用の一例であり、全パラメータ空間を網羅する設定ではありません。範囲を変更する場合は環境変数を指定します。例えば：

```sh
TOP=5 CHANNEL_P=0.01 DFR_MIN=-132 DFR_MAX=-128 \
RATE_MIN=0.40 RATE_MAX=0.50 \
GOPPA_M_MIN=8 GOPPA_M_MAX=8 INNER_N_MIN=16 INNER_N_MAX=32 \
GOPPA_T_MIN=1 GOPPA_T_MAX=2 \
./search_all_concat_families.sh > all_best.csv 2> all_search.log
```

スクリプトは候補行を標準出力に、各組み合わせの探索状況を標準エラー出力に出します。候補行がない場合は、ログの `No candidate` または `Search error` を確認してください。探索上限に達した場合もログに警告が出ます。

## 7. 出力の読み方

代表的な列：

| 列 | 意味 |
|---|---|
| `inner_family` | 内符号族 |
| `m,n,t` | 内符号の体次数・長さ・設計パラメータ |
| `k_lower` | 内符号の次元下界 |
| `k_inner_selected` | 連接に使用するものとして選択した内符号次元 |
| `d_inner_lower` | 内符号の距離下界 |
| `outer_family` | 外符号族 |
| `outer_m,n_outer,g` | 外符号の体次数・評価点数・属数 |
| `M_or_k` | AG では (M)、RS では外符号次元 (k_o) |
| `k_outer` | 外符号の次元下界または指定次元 |
| `d_outer_lower` | 外符号の距離下界 |
| `concat_n_bits` | 連接後のビット長 |
| `concat_k_selected` | 連接後の選択次元 |
| `concat_d_lower` | 距離下界の積 (d_i d_o) |
| `log2_DFR_upper` | 計算した DFR 上界の (log_2) |
| `rate` | 連接後の符号化率 |

`--sort rate` の場合、条件を満たす候補を符号化率の高い順に表示します。同率なら、より小さい DFR 上界を優先します。

## 8. 理論モデルと解釈上の制約

この探索器の DFR は、独立同分布 BSC のビット誤りを仮定します。

1. 内符号の保証一意復号半径を超えたブロックを失敗として数えます。
2. その内符号ブロック失敗確率を外符号シンボル誤り確率として扱います。
3. 外符号は設計距離下界から得られる strict bounded-distance decoding 半径を使います。
4. 外符号の復号失敗確率を二項分布の尾確率で上から評価します。

従って、表示される DFR はこのモデルにおける理論上界であり、実測値でも、HQC の固定重み誤りモデルの DFR でもありません。HQC-RMRS の固定重みモデルは別プログラム `hqc_rmrs_dfr` で扱います。

さらに、次の点に注意してください。

- `k_i\ge n_i-mt` や AG の (k_o\ge M+1-g) は次元の下界です。実際の符号の次元を構成して確認した結果ではありません。
- プログラムは具体的な Goppa 多項式、評価点、曲線方程式、生成行列、部分符号を構成しません。
- 内符号の次元がシンボル幅以上であることだけでは、必要な有限体線形部分符号の存在・埋め込みが自動的に証明されるわけではありません。
- Miura / BBGS は入力された曲線データの妥当性を検査・認証しません。評価点数をそのまま実現可能な有理点数と解釈しないでください。
- 探索上限に達した場合、結果は探索範囲全体の最適解とは限りません。
- DFR 区間を狭く指定すると、区間より良い（さらに小さい）DFR の候補も除外されます。

## 9. 再現可能な結果を残す

コマンド、CSV、ログ、ソースのコミットを一緒に保存してください。

```sh
git rev-parse HEAD
./concat_family_search --help > concat_family_search_help.txt
./search_all_concat_families.sh > all_best.csv 2> all_search.log
```

パラメータ候補を設計資料として使う前に、曲線の存在・有理点数、有限体の定義、内符号の具体的構成、部分符号の埋め込み、復号器の保証を個別に確認してください。
