# 汎用連接符号 DFR 計算器

## 目的

`concat_dfr.c` は、特定の符号族（RM、RS、BCH、Goppa、AGなど）に固定せず、内符号と外符号を組み合わせた二段連接符号の理論的な復号失敗率（DFR）を計算します。

## モデル

内符号の復号結果を「正しいシンボル」「誤りシンボル」「消失シンボル」の3種類に分けます。外符号の最小距離を d_o とすると、有界距離復号が保証される条件は

`2e+s < d_o`

です。ここで e は外符号入力の誤りシンボル数、s は消失シンボル数です。

内符号ブロックの結果が独立同分布で、誤り確率を p_e、消失確率を p_s とすると、プログラムは対数領域の動的計画法で外符号のDFRを計算します。極小確率でも通常の浮動小数点表示がゼロになる問題を避けるため、`log2(DFR)` も出力します。

### 入力モード1：内符号復号器の確率を直接指定

`--p-error` と `--p-erasure` で、内符号復号器のブロック単位の出力確率を与えます。このモデルの下では、外符号段のDFRは厳密計算です。ただし、入力した確率が対象復号器の実際の確率であることは利用者側で保証してください。

### 入力モード2：内符号の距離とBSCを指定

`--inner-n`、`--inner-d`、`--channel-p` を指定すると、内符号の保証訂正半径 `t_i=floor((d_i-1)/2)` を使い、BSCで誤り重みが `t_i` を超える確率を計算します。保証半径を超えたパターンはすべて内符号失敗として扱うため、これは一般に保守的な上界です。実際の復号器が半径外でも正しく復号する場合、その成功は数えません。


### 入力モード3：内符号の重み分布からML復号の上界を計算

二元線形内符号の非零重み分布をファイルで与えます。各行は「重み 個数」の2列で、重みと個数は正の整数で、重みの昇順に記載します。空行と `#` で始まるコメント行は無視します。

例として、二元反復符号 [3,1,3] の非零重み分布は次のファイルです。

```text
# weight  A_weight
3 1
```

実行例：

```sh
./concat_dfr --outer-n 1 --outer-k 1 --outer-d 1 \\
  --inner-n 3 --inner-weight-file repetition_wt.txt --channel-p 0.01
```

このモードは、各非零符号語とのペアワイズ誤り事象を合計するML復号の和集合上界を使います。二元線形符号とBSCを対象とし、チャネル反転確率は0.5以下に制限します。これは一般に厳密なML DFRではなく上界です。

## 符号族を指定した探索：Alternant 内符号 + AG 外符号

今回追加した family-aware 探索の第1段階は、Alternant 系内符号と one-point AG 外符号の組み合わせです。まだ全符号族の全組み合わせを網羅した段階ではありません。

例：Unified_Codes で使っている C_ab 曲線のデータ（GF(2^6)、n=96、g=3）を入力する場合：

```sh
./concat_dfr --search --inner-family alternant --outer-family ag --target-dfr 2^-128 --channel-p 0.01 --inner-m-min 6 --inner-m-max 6 --inner-n-min 20 --inner-n-max 63 --inner-t-min 1 --inner-t-max 4 --outer-ag-curve cab-a3-b4 --outer-ag-m 6 --outer-ag-n 96 --outer-ag-g 3 --outer-ag-M-min 6 --outer-ag-M-max 20
```

- 内符号は Unified_Codes の alt:m:n:t に対応します。設計距離は d_i >= 2t+1、二元次元の安全な下界として k_i >= n-2mt を使い、外符号のシンボル幅 m_outer 以上である候補だけを残します。
- 現在の Unified_Codes の AG 連接アダプターに合わせ、内外の有限体次数は同じ値に制限しています。
- 外符号は one-point AG のパラメータ k_outer=M+1-g、設計距離 d_outer >= M-2g+2 を使います。既定の探索下限は、実装側の one-point FR-VOTE が使う M >= 2g です。
- 内符号の BSC 失敗確率は P[Bin(n_i,p)>t] として上から評価し、その確率を使って外符号の strict BDD の DFR 上界を計算します。
- 一致する候補は、指定範囲内で安全上限に達するまで全件表示します。必要なら --top N で表示数を制限できます。

実際の AG 連接復号器側でも Alternant 系内符号を指定できます。たとえば：

```sh
./moffet --family ag --curve cab --a 3 --b 4 --m 6 --M 12 --concat-inner alt:6:63:2 --errors 20
```

**重要：** --outer-ag-n と --outer-ag-g は、実際に構成した曲線から確認した評価点数と種数を入力してください。この探索器自体は曲線の存在・非特異性・有理点数を再検証しません。したがって、候補一覧は入力された AG 曲線データが正しいことを前提とします。また、出力は復号器の実測DFRではなく、設計距離と保証訂正半径に基づく保守的な上界です。

## 目標DFRからのパラメータ探索

**--search** を指定すると、内符号・外符号のパラメータ範囲を列挙し、指定した目標DFR以下になる候補を探します。探索には2方式あります。BSCモードでは内符号の保証訂正半径から保守的な失敗上界を計算し、確率入力モードでは任意の内符号復号器について与えられたブロック誤り・消失確率を使います。どちらも外符号はstrict BDDとして評価します。

```sh
./concat_dfr --search --target-dfr 2^-128 --channel-p 0.01 \
  --inner-n-min 63 --inner-n-max 127 \
  --inner-d-min 7 --inner-d-max 15 \
  --outer-n-min 40 --outer-n-max 100 \
  --outer-k-min 20 --outer-k-max 60 \
  --outer-d-min 9 --outer-d-max 41 \
  --top 20
```

**--target-dfr** は **2^-128** のような2のべき乗表記、または **1e-30** のような通常の確率表記を受け付けます。出力はDFR上界が小さい順です。

内符号の種類をプログラムが知らなくても、内符号復号器についてブロック誤り・消失確率が分かっていれば、その値を直接渡して外符号の候補を探索できます。

```sh
./concat_dfr --search --target-dfr 2^-128 \
  --p-error 1e-12 --p-erasure 1e-14 \
  --outer-n-min 40 --outer-n-max 100 \
  --outer-k-min 20 --outer-k-max 60 \
  --outer-d-min 9 --outer-d-max 41 --top 20
```

この確率入力モードでは、指定された内符号復号器の確率モデルの下で外符号のDFRを厳密に計算します（独立同分布ブロック、strict BDD）。入力確率自体の妥当性は、対象の内符号・復号器に対して別途確認してください。


| オプション | 意味 |
|---|---|
| **--search** | パラメータ探索モード |
| **--target-dfr P** | 探索するDFR上限 |
| **--channel-p P** | BSCのビット反転確率 |
| **--inner-n-min/max** | 内符号長の探索範囲 |
| **--inner-d-min/max** | 内符号の保証最小距離の探索範囲 |
| **--outer-n-min/max** | 外符号長の探索範囲 |
| **--outer-k-min/max** | 外符号次元の探索範囲 |
| **--outer-d-min/max** | 外符号の保証最小距離の探索範囲 |
| **--top N** | 表示する上位候補数（既定50） |

### 探索結果の重要な注意

この探索は、指定された (n,k,d) の組を数学的な候補として評価するものです。**そのパラメータを持つ符号が実在することや、指定した符号族で構成可能であることを自動証明する機能ではありません。** 候補を実際のRS、BCH、Goppa、AGなどに対応付けるには、各符号族の構成条件・有限体サイズ・次元・距離公式を別途検査してください。

内符号のBSCモードは、保証訂正半径を超えた誤りパターンをすべて失敗として数える保守的な上界です。したがって探索結果もこのモデルに対するDFR上界であり、復号器の実測DFRそのものではありません。現段階の探索は二段連接・独立ブロック・BSCを対象とし、任意段数の連接、ブロック間相関、バースト誤り、メモリ制約、実機速度は探索していません。

探索量には安全上限（最大100万候補評価、外符号DPの合計1億セル、結果保存1万件）があります。上限に達した場合はその旨を表示します。範囲を狭めて再実行してください。結果保存数を1万件に制限し、メモリの大きくない環境でも使いやすくしています。

## ビルド

ホストGCC：

```sh
gcc -O2 -std=c99 -Wall -Wextra -pedantic concat_dfr.c -lm -o concat_dfr
```

X68000向けクロスGCCの例（コンパイラ名・オプションは環境依存）：

```sh
m68k-unknown-elf-gcc -O2 -std=gnu99 -m68000 -Wall -Wextra concat_dfr.c -lm -o concat_dfr.x
```

## 実行例

### 任意の内符号・外符号の復号確率を指定

```sh
./concat_dfr --outer-n 100 --outer-k 80 --outer-d 21 \
  --p-error 1e-5 --p-erasure 2e-6
```

### 内符号の距離とBSCから上界を計算

```sh
./concat_dfr --outer-n 100 --outer-k 80 --outer-d 21 \
  --inner-n 63 --inner-d 11 --channel-p 0.01
```

### オプション一覧

```sh
./concat_dfr --help
```

| オプション | 意味 |
|---|---|
| `--outer-n N` | 外符号長（シンボル数） |
| `--outer-k K` | 外符号次元（パラメータ表示・検査用） |
| `--outer-d D` | 外符号の保証最小距離。N,Kから自動推定しない |
| `--p-error P` | 内符号出力のシンボル誤り確率 |
| `--p-erasure P` | 内符号出力の消失確率 |
| `--inner-n N` | 内符号長（BSCモード） |
| `--inner-d D` | 内符号の保証最小距離（BSCモード） |
| `--inner-weight-file FILE` | 二元線形内符号の非零重み分布ファイル（ML上界モード） |
| `--channel-p P` | BSCのビット反転確率 |

外符号の d_o は実際に保証できる最小距離を入力してください。符号長 n と次元 k だけから、一般の符号の最小距離を確定することはできません。RSなど、特定の符号族で距離公式が成立する場合は、その公式で得た値を指定します。

## 計算上の仮定と限界

外符号側は、距離から保証される誤り・消失訂正半径を使う厳密な有界距離復号（strict BDD）としてモデル化します。したがって、実際の復号器が保証半径外でも正しく復号する場合、その追加成功分はこのモデルには含まれません。計算量は O(ND)、作業メモリは O(D) で、暴走防止のため N*D は1億以下に制限しています。

- 外符号に入る各シンボルの誤り・消失は独立同分布と仮定します。
- バースト誤り、ブロック間相関、インターリーブの影響はまだモデル化していません。
- 距離だけを指定するBSCモードは保証訂正半径を使う上界です。
- 重み分布だけでは、一般の復号器の厳密なDFRは決まりません。厳密な復号器DFRには、コセット分布・復号領域または復号器の遷移確率が必要です。
- したがって、結果は入力モデルに対する値であり、任意の符号や復号器の実性能を自動的に証明するものではありません。

この初版は「独立な内符号ブロック出力」という基準モデルです。次段階では、相関・バースト誤り、重み分布やコセット情報の読み込み、複数段連接への拡張を追加できます。

 
## HQC-RMRS を基準にした比較

まず HQC-RMRS の Model 1 上界を計算し、最後に機械可読な `REFERENCE` 行を出します。

```sh
./hqc_rmrs_dfr --preset hqc1 --reference
```

出力形式：

```text
REFERENCE pstar=... log2_dfr=... rs_n=... rm_r=...
```

- `pstar` は HQC Model 1 から導いた座標誤り確率です。
- `log2_dfr` は探索で選ばれた RM-RS 構成の DFR 上界です。
- `rs_n` と `rm_r` は比較基準となった RM-RS のパラメータです。

この値を比較対象に指定するには、`concat_dfr` の探索で `--target-log2` を使います。たとえば、REFERENCE 行から数値を読み取り、

```sh
./concat_dfr --search --target-log2 -128 --channel-p 0.0001 \
  --inner-n-min 31 --inner-n-max 127 \
  --inner-d-min 5 --inner-d-max 31 \
  --outer-n-min 20 --outer-n-max 100 \
  --outer-k-min 8 --outer-k-max 64 \
  --outer-d-min 5 --outer-d-max 37 --top 50
```

のように実行します。上記の `-128` と `0.0001` は説明用の仮値です。実際には REFERENCE 行の `pstar` を `--channel-p` に、`log2_dfr` を `--target-log2` にそのまま指定してください。これにより、RM-RS の計算上界以下を満たす候補だけを表示します。

注意：一般探索の (n,k,d) は抽象パラメータで、符号の存在や符号族への対応は証明しません。構成条件まで検査する family-aware 探索は、現段階では Alternant 内符号＋one-point AG 外符号に限られます。比較は同じ Model 1 の独立座標近似に基づく上界比較であり、公式HQC v5.1の相関を考慮したModel 2と同一ではありません。


### 比較を一括実行するスクリプト

`compare_hqc_rmrs.sh` は、HQC-RMRS の基準計算、`pstar` と `log2_dfr` の抽出、代替候補の探索を続けて実行します。

例（HQC-1 の RMRS 基準と、Alternant 内符号＋AG 外符号を比較）：

```sh
sh compare_hqc_rmrs.sh hqc1 \
  --inner-family alternant --outer-family ag \
  --inner-m-min 6 --inner-m-max 6 \
  --inner-n-min 20 --inner-n-max 63 \
  --inner-t-min 1 --inner-t-max 4 \
  --outer-ag-curve cab-a3-b4 --outer-ag-m 6 \
  --outer-ag-n 96 --outer-ag-g 3 \
  --outer-ag-M-min 6 --outer-ag-M-max 20
```

HQC-3/HQC-5 は先頭の preset 名を `hqc3` / `hqc5` に変更します。スクリプトは `hqc_rmrs_dfr` と `concat_dfr` の実行ファイルがカレントディレクトリにあることを前提とします。

このスクリプトが行うのは、HQC-RMRS の Model 1 上界と同じ `pstar` を使った比較です。代替符号の DFR も保証距離に基づく保守的な上界なので、実測値や公式 Model 2 の値ではありません。現時点で符号族の構成条件まで確認する探索は Alternant×AG アダプターだけです。一般探索は (n,k,d) の抽象候補です。


## 符号族を指定する理論DFR探索（Binary Goppa × AG）

実際の生成行列・符号語・曲線上の点を構成せず、設計距離と次元の理論的下界から、Binary Goppa内符号とAG外符号の組を探索する補助プログラムです。

ビルド：

```sh
make concat_family_search
```

### Hermite曲線

```sh
./concat_family_search --curve hermite --q 4 \
  --channel-p 0.01 --target-log2 -128 \
  --goppa-m-min 8 --goppa-m-max 10 \
  --goppa-n-min 128 --goppa-n-max 255 \
  --goppa-t-min 2 --goppa-t-max 8 \
  --outer-M-min 24 --outer-M-max 60 --top 100
```

Hermite曲線 (y^q+y=x^{q+1}) は GF(q^2) 上で扱い、(n=q^3)、(g=q(q-1)/2) とします。ここで n は無限遠点を除いた評価点数です。q は2のべき乗に限ります。

### Miura の (C_{a,b}) 型

```sh
./concat_family_search --curve miura --a 3 --b 4 \
  --outer-m 6 --outer-n 96 \
  --channel-p 0.01 --target-log2 -128 \
  --goppa-m-min 8 --goppa-m-max 10 \
  --goppa-n-min 128 --goppa-n-max 255 \
  --goppa-t-min 2 --goppa-t-max 8
```

互いに素な a,b を指定し、(g=(a-1)(b-1)/2) を使います。これは一つの無限遠点を持つ標準的な (C_{a,b}) 型の滑らかなモデルを仮定した種数式です。外符号の評価点数 n と有限体次数 m は明示指定します。

### BBGS曲線

```sh
./concat_family_search --curve bbgs --q 4 \
  --outer-m 6 --outer-n 1009 --outer-g 123 \
  --channel-p 0.01 --target-log2 -128 \
  --goppa-m-min 8 --goppa-m-max 10 \
  --goppa-n-min 128 --goppa-n-max 255 \
  --goppa-t-min 2 --goppa-t-max 8
```

BBGSでは q、有限体次数、評価点数 n、種数 g を入力します。プログラムは曲線の存在・非特異性・有理点数を再証明しません。入力した曲線データの出典と条件を別途確認してください。上の数値はCLI形式を示す例であり、任意の q に対する一般公式を意味しません。

### 数学モデルとCSV出力

- Binary Goppa内符号：(k_i\ge n_i-m_i t)、(d_i\ge 2t+1)。
  支持集合はGoppa多項式の根を除く必要があるため、この探索では保守的に `n_i <= 2^m_i - t` も要求します。
- AG外符号：一点評価符号 (C_L(D,MP)) の標準的な評価として (k_o\ge M+1-g)、(d_o\ge n_o-M)。(2g-2<M<n_o) の範囲で探索します。
- 連接符号：外符号のGF(2^{m_o})シンボルを内符号の (m_o) 次元部分符号へ写すため、(k_i\ge m_o) を要求します。選択した連接符号の次元は (m_o k_o) 以上、距離下界は (d_i d_o) です。
- 内符号の失敗確率は BSC(p) に対する保証半径 t の外側の二項分布確率で上から評価し、外符号もその誤り確率に対する厳密な二項尾確率で評価します。独立ブロック誤り・strict BDDの理論上界であり、実際の復号器の測定DFRではありません。
- 出力はCSV形式です。標準出力をファイルへ保存すれば表計算ソフトでも扱えます。

```sh
./concat_family_search ... > candidates.csv
```

この初版で符号族を直接指定できる組み合わせは Binary Goppa内符号 × Hermite/Miura/BBGS外符号です。Alternant内符号との組み合わせやAG内符号、AG同士などの全組み合わせ探索は、まだ実装対象として残っています。


## 符号族を選択する連接DFR探索（拡張）

concat_family_search は、内符号と外符号のファミリーを選択して、固定した条件以外を自動探索します。現在の対応範囲は次の組み合わせです。

| 内符号 | 外符号 | 対応 |
|---|---|---|
| Binary Goppa | one-point AG（Hermite / Miura C_ab / BBGS / Suzuki） | 対応 |
| Binary Goppa | RS | 対応 |
| Binary Alternant | one-point AG（同上） | 対応 |
| Binary Alternant | RS | 対応 |
| その他の符号族 | 任意 | 未対応。個別アダプターの追加が必要 |

### 内符号の条件を固定する

--goppa-m M で拡大次数を固定できます。--goppa-k K は内符号として使用する二元次元を指定します。プログラムは次元下界を満たす候補だけを残し、必要ならその次元以下の部分符号を内符号として選ぶ設計として扱います（座標短縮とは区別します）。符号の実際の次元を生成・ランク計算して確認する機能ではありません。

```sh
./concat_family_search --curve rs --outer-m 8 --outer-n 255 \
  --outer-k-min 80 --outer-k-max 180 \
  --channel-p 0.01 --target-log2 -128 \
  --goppa-m 8 --goppa-k 80 \
  --goppa-n-min 128 --goppa-n-max 255 \
  --goppa-t-min 2 --goppa-t-max 8 --top 50
```

--goppa-m-min/max を使えば拡大次数自体も探索できます。--goppa-k を省略すると、外符号のシンボル幅 m_outer を選択次元として推奨します。これが連接に必要な最小次元です。

### RS外符号

RS外符号では有限体を GF(2^m) とし、--outer-m、--outer-n を指定します。通常のRSの長さ条件として n <= 2^m-1 を検査します。--outer-k で次元を固定するか、--outer-k-min/max で次元を探索します。距離は d=n-k+1 です。

```sh
./concat_family_search --curve rs \
  --outer-m 8 --outer-n 255 --outer-k-min 160 --outer-k-max 220 \
  --channel-p 0.01 --target-log2 -128 \
  --goppa-m 8 --goppa-k 80 \
  --goppa-n-min 128 --goppa-n-max 255 \
  --goppa-t-min 2 --goppa-t-max 8 --top 50
```



### Goppaの定義体と符号長を分け、内符号次元を自動推奨する

定義体 GF(2^m) の大きさと、二元Goppa符号の符号長 n は別の量です。たとえば外符号を GF(2^8) 上のRS [255,k] とし、内符号を GF(2^8) 上のGoppa多項式で定義した長さ32の二元符号にできます。

```sh
./concat_family_search --curve rs \
  --outer-m 8 --outer-n 255 --outer-k-min 160 --outer-k-max 220 \
  --channel-p 0.01 --target-log2 -128 \
  --goppa-m 8 --goppa-n-min 32 --goppa-n-max 32 \
  --goppa-t-min 1 --goppa-t-max 8 \
  --sort rate --top 10 > goppa32_rs.csv
```

この場合、プログラムは `k_i >= n_i-m_i t` の下界を検査し、外符号の1シンボル幅 `m_outer=8` を収容できる候補だけを残します。`--goppa-k` を省略した場合、内符号の使用次元は自動的に8を選びます。CSVには次の2列が出ます。

- `k_lower`: Goppa符号の次元に対する保守的な下界。
- `k_inner_selected`: 連接に実際に使うものとして選択した部分符号の次元。既定値は `m_outer`。
- `k_inner_min_required`: 外符号シンボルを表現するために必要な最小次元（`m_outer`）。

GF(2^8)、n=32 の場合、Goppa次数 t=1,2,3 に対する次元下界はそれぞれ24,16,8です。したがって、この下界だけで8次元を保証できるのは t<=3 です。t>=4 は、実際の次元が8以上である可能性があっても、この下界だけでは保証できないため除外されます。

ここでいう「8次元を選ぶ」は、既存のGoppa符号から8次元部分符号を選択するモデルです。座標を削除する通常の短縮操作ではありません。部分符号を実際に構成する生成行列の計算や、実際のGoppa符号のランク検証はこの探索器では行いません。したがって出力は、次元下界に基づく理論候補です。

### Suzuki曲線

Suzuki曲線は q=2^(2s+1)、q0=2^s とし、GF(q) 上の曲線 y^q+y=x^q0(x^q+x) を使います。種数は g=q0(q-1)、有理点数は q^2+1 です。一点評価符号では無限遠点を除いた n=q^2 点を評価点に使います。

```sh
./concat_family_search --curve suzuki --q 8 \
  --channel-p 0.01 --target-log2 -128 \
  --goppa-m 7 --goppa-k 8 \
  --goppa-n-min 15 --goppa-n-max 40 \
  --goppa-t-min 1 --goppa-t-max 3 \
  --outer-M-min 28 --outer-M-max 50 --top 50
```

q=8 では q0=2、g=14、評価点数 n=64、外符号の体は GF(8) です。現在の実装上限は q^2 <= 65535 です。

### Alternant内符号

--inner-family alternant を指定します。設計下界として k >= n-mt、d >= t+1 を使用し、内符号の保証半径は floor(t/2) としてBSC尾確率を評価します。Binary Goppaでは k >= n-mt、d >= 2t+1、保証半径 t を使用します。

### 計算上の注意

- 連接には内符号の使用次元が外符号のシンボル幅 m_outer 以上であることが必要です。
- Goppaの --goppa-k K は、次元下界が K 以上の候補を選び、K 次元部分符号を使う前提です（座標短縮ではありません）。省略時は m_outer 次元を自動選択します。実際の生成行列・符号語・有限体演算は構成しません。
- RS外符号は d=n-k+1、AG外符号は k>=M+1-g、d>=n-M の設計下界を使います。
- HermiteとSuzukiは標準公式から体次数・評価点数・種数を計算します。MiuraとBBGSは入力データを使い、曲線の存在・非特異性・有理点数を独立には証明しません。
- DFRは独立ブロックBSCとstrict BDDに基づく保守的な上界です。復号器の実測DFRではありません。
- この段階で任意の符号族を自由に組み合わせられるわけではありません。表に示した4通りを実装済みとし、他の符号族は個別の理論アダプターが必要です。


### DFRを指定範囲に限定する

DFRが目標値より小さすぎる候補を除き、指定した区間内だけを表示するには次を使います。

```sh
./concat_family_search --curve rs \
  --outer-m 8 --outer-n 255 \
  --outer-k-min 160 --outer-k-max 168 \
  --channel-p 0.01 \
  --target-log2-min -132 --target-log2-max -128 \
  --goppa-m 8 --goppa-k 80 \
  --goppa-n-min 136 --goppa-n-max 144 \
  --goppa-t-min 7 --goppa-t-max 8 \
  --top 50 > goppa_rs_near_128.csv
```

`--target-log2-min` と `--target-log2-max` は両端を含む区間です。上の例では `-132 <= log2_DFR_upper <= -128` の候補だけを表示します。区間内では `-128` に近い（値が大きい）候補から並べます。従来の `--target-log2 -128` は、従来どおり `log2_DFR_upper <= -128` の上限指定として使えます。


## パラメータを自動で探すスクリプト（RS外符号）

毎回コマンドの数値を手で変える代わりに、`search_concat_auto.sh` でRS外符号の拡大体次数・符号長を順番に走査し、各組み合わせについて内符号の拡大体次数・符号長・設計パラメータ・外符号次元を探索できます。結果は一つのCSVに集約し、DFR上界が指定区間の上端に近い順に並べます。

ビルドと実行：

```sh
make concat_family_search
sh search_concat_auto.sh \
  --channel-p 0.01 \
  --target-min -132 --target-max -128 \
  --outer-m-min 6 --outer-m-max 8 \
  --outer-n-min 32 --outer-n-max 255 \
  --inner-m-min 6 --inner-m-max 10 \
  --inner-n-min 32 --inner-n-max 255 \
  --inner-t-min 1 --inner-t-max 8 \
  --max-runs 500 \
  --output goppa_rs_auto.csv
```

この例ではBinary Goppa内符号が既定です。Alternant内符号に切り替える場合は `--inner-family alternant` を追加します。探索結果は次のように確認できます。

```sh
grep -v '^#' goppa_rs_auto.csv
libreoffice --calc goppa_rs_auto.csv
```

主な制御項目：

- `--outer-m-min/max`、`--outer-n-min/max`：RS外符号の有限体次数と符号長の範囲。
- `--outer-n-step`：外符号長の刻み幅。既定値1なら範囲内の全長を調べます。
- `--outer-k-min/max`：RS外符号の次元。最大値0（既定）は各符号長の (n-1) まで。
- `--inner-m-min/max`、`--inner-n-min/max`、`--inner-t-min/max`：内符号の探索範囲。
- `--max-runs`：外符号の ((m_o,n_o)) 組を何組まで調べるかの上限。無限実行を防ぎます。
- `--top`：各ジョブから一時保存する候補数。最終CSVでは全ジョブの結果をDFR上界順に再整列します。

**探索の限界：** このスクリプトの初版が自動走査する外符号族はRSです。各ジョブ内部にはCプログラム既定の評価回数・DPセル数・結果保存数の安全上限があります。いずれかに達したジョブがあると警告し、CSVは部分結果として出力して終了コード1を返します。その場合、完全探索とは扱わず、範囲を狭めるか、C側の安全上限を見直す必要があります。既定の `--max-runs 500` も探索対象を制限する上限であり、数学的な不存在判定ではありません。

この出力が示すのは、指定した独立BSC・保証訂正半径・strict BDDモデルで計算した **DFR上界** です。実際のDFRが ([-132,-128]) の範囲にあることを証明するものではありません。また、符号の実際の生成行列や復号器は構成・実行しません。


### 外符号を固定し、符号化率の高い候補を上位表示

外符号のパラメータが決まっている場合は、自動走査スクリプトではなく `concat_family_search` に外符号を直接指定します。`--target-log2 -128` は DFR 上界が `2^-128` 以下の候補を残し、`--sort rate` は連接符号全体の符号化率が高い順に並べます。`--top 10` なら上位10件だけを表示します。

例（RS外符号を GF(2^8)、長さ255、次元160～220に固定範囲指定）：

```sh
./concat_family_search --curve rs \
  --outer-m 8 --outer-n 255 \
  --outer-k-min 160 --outer-k-max 220 \
  --channel-p 0.01 --target-log2 -128 \
  --goppa-m-min 6 --goppa-m-max 10 \
  --goppa-n-min 32 --goppa-n-max 255 \
  --goppa-t-min 1 --goppa-t-max 8 \
  --sort rate --top 10
```

内符号をAlternantにする場合は `--inner-family alternant` を追加します。外符号の次元も一つに固定するなら、`--outer-k-min K --outer-k-max K` と同じ値を指定します。

`--sort rate` の順位は `(m_outer * k_outer)/(n_inner * n_outer)` で計算する連接符号全体の設計符号化率です。同率の場合はDFR上界が `-128` に近い候補を先にします。候補の保存数は `--top N` に制限するため、条件を満たす候補がN件を超えても、結果保存数の上限で検索を打ち切りません（評価回数・DPセル数など別の計算安全上限は残ります）。

ここでの `log2_DFR_upper <= -128` は、指定した独立BSC・内符号の保証訂正半径・外符号strict BDDモデルに基づく上界条件です。実際の復号器のDFRを測定した値ではありません。


## RMRSを基準にした連接符号の逆設計探索

`rmrs_reverse_search.sh` は、HQC-RMRS計算機の Model 1 出力を基準にして、別の内符号・外符号の組み合わせを探索するラッパーです。既存の `hqc_rmrs_dfr.c` と `concat_family_search.c` は変更せず、両方の計算結果を接続します。

ビルドとテスト：

```sh
make hqc_rmrs_dfr concat_family_search
make test-rmrs-reverse-search
```

実行例（HQC-1を基準にし、RS外符号とBinary Goppa内符号の候補を探索）：

```sh
sh rmrs_reverse_search.sh \
  --preset hqc1 --target-dfr 128 --ram-kb 1024 --max-r 8 \
  -- \
  --curve rs --outer-m 8 --outer-n 255 \
  --inner-family goppa \
  --goppa-m-min 6 --goppa-m-max 10 \
  --goppa-n-min 32 --goppa-n-max 255 \
  --goppa-t-min 1 --goppa-t-max 8 \
  --top 20
```

最初の `--` より前は `hqc_rmrs_dfr` に渡す基準RMRSの引数、後ろは `concat_family_search` に渡す候補探索の引数です。基準計算が出力する `pstar` と `log2_DFR_upper` を候補探索に渡すため、候補側で `--channel-p` や `--target-log2` を指定する必要はありません。候補は基準RMRSのDFR上界以下を満たすものに絞り、既定では符号化率の高い順に表示します。

候補探索で指定できる符号族は、現時点の `concat_family_search` が実装している範囲です。

- 内符号：Binary Goppa、Binary Alternant、Reed–Muller
- 外符号：RS/GRS、Hermite、Miura C_ab、BBGS、Suzuki

**評価上の重要な制限：**

1. 基準値はHQC仕様 v5.1の Model 1 によるRMRSの理論上界です。Model 2の公式DFR値ではありません。
2. 代替候補は独立BSC・内符号の保証訂正半径・外符号strict BDDに基づく保守的な上界です。RM内符号も一般の保証半径による二項尾確率で評価するため、RMRS側の改良RM上界と評価の鋭さは同一ではありません。
3. したがって、この探索は「候補の計算上界がRMRSの計算上界以下」という候補抽出です。実際のDFRが同等であること、復号器の実測性能、暗号学的安全性を証明するものではありません。
4. Binary Goppa/AlternantやAG曲線の実際の生成行列・復号器・有限体上の評価点は構成しません。特にMiura/BBGSの入力曲線データは別途検証が必要です。
5. この段階では、全てのUnified_Codes復号器・符号族を自動的に探索できるわけではありません。未対応の組み合わせは個別アダプターが必要です。

基準RMRSの探索条件を変えると基準パラメータも変わります。比較結果を再現できるよう、実行時の全引数と出力ヘッダーを保存してください。


### 初回のHQC-1比較試験結果（2026-12-13）

GitHub Actions上で、次の条件の統合試験を実行しました。

- 基準：`hqc_rmrs_dfr --preset hqc1 --target-dfr 64 --ram-kb 4096 --max-r 16`
- 候補：RM(1,7)内符号＋GF(256)上のRS[255,k]外符号（`k=1..254` を探索）
- RMRS Model-1から取得した値：`pstar=0.34493511345857408`
- RMRSのDFR上界：`log2_DFR=-71.295325054292377`
- 結果：この候補範囲では、基準上界以下を満たす候補はありませんでした。

この結果は「RM(1,7)+RS[255,k]の組み合わせが不可能」という証明ではありません。候補側は独立BSCと保証訂正半径によるBDD上界で評価しており、HQC-RMRS側のProposition 6.1.4に基づくRM内符号上界とは評価方法が異なります。候補の上界が目標に届かない場合、実際のDFRも届かないと断定できるわけではなく、評価上界が粗すぎる可能性があります。

次の改善点は、RM候補に対してもRMRS側と整合する重み分布・復号失敗上界を導入することです。その後にBinary Goppa/AlternantやAG外符号へ範囲を広げます。現時点の探索結果を、符号族全体に対する否定的結論として解釈しないでください。


## HQC Level 1・3・5のModel 1上界を基準にした逆探索

`hqc_levels_reverse_search.sh` は、HQC v5.1のLevel 1・3・5それぞれについて、**公式パラメータのRMRS構成をModel 1の式で評価したDFR上界**を計算し、その値を候補構成のDFR上界と比較します。以前の「HQC構成にも汎用strict BDDを適用する」方式は廃止しました。HQCのRM内符号はFHT復号であり、汎用BDD半径ではHQCの復号性能を表せないためです。

### HQC基準側の評価

- 内符号：duplicated RM(1,7) に対して、HQC v5.1 Proposition 6.1.4 の改善上界を適用。
- 外符号：短縮RSに対して、HQC v5.1 Theorem 6.1 の二項分布上界を適用。
- 通信路：各レベルの固定重みパラメータから Proposition 6.1.2 で求める (p^*) を使った独立BSC近似。
- Model 2：HQC固有の相関を含むため、今回の共通比較基準には使いません。

| レベル | 外符号 | 内符号 |
|---|---|---|
| HQC-1 | RS[46,16,31] over GF(256) | duplicated RM(1,7) [384,8,192] |
| HQC-3 | RS[56,24,33] over GF(256) | duplicated RM(1,7) [640,8,320] |
| HQC-5 | RS[90,32,59] over GF(256) | duplicated RM(1,7) [640,8,320] |

### 実行方法

```sh
make hqc_rmrs_dfr concat_family_search
make test-hqc-rmrs-dfr
make test-hqc-levels-reverse-search

sh hqc_levels_reverse_search.sh \
  --curve rs --outer-m 8 --outer-n 255 \
  --inner-family goppa \
  --goppa-m-min 8 --goppa-m-max 10 \
  --goppa-n-min 128 --goppa-n-max 255 \
  --goppa-t-min 2 --goppa-t-max 8 \
  --top 20
```

スクリプトはHQC-1、HQC-3、HQC-5の順に、各レベルの (p^*) とModel 1 DFR上界を計算してから、同じ (p^*) と基準上界を候補探索器に渡します。候補側の `--channel-p` と `--target-log2` はスクリプトが設定するため、利用者が重ねて指定する必要はありません。

単一レベルの基準値だけを確認する場合：

```sh
./hqc_rmrs_dfr --preset hqc1 --level-baseline
./hqc_rmrs_dfr --preset hqc3 --level-baseline
./hqc_rmrs_dfr --preset hqc5 --level-baseline
```

出力の `LEVEL_REFERENCE` 行には、機械処理用に (p^*)、内符号DFR上界、外符号の長さ・次元、RM複製数、連接DFR上界が含まれます。

### 比較結果の読み方と限界

この機能が比較するのは、**HQC Model 1の理論上界と、候補側の理論上界**です。候補側は現在、内符号の保証訂正半径による二項尾確率と、外符号strict BDDの二項尾確率を使います。GoppaではPatterson保証半径 (t)、AGでは設計距離下界 (d_o\ge n_o-M) を使います。Feng–Rao order boundはまだ候補側に導入されていません。

重要な注意：

1. 2つの上界を比較しているのであり、実際のDFR同士の大小を証明するものではありません。候補上界がHQC上界以下でも、候補の実DFRがHQCの実DFR以下だとは結論できません。
2. 候補上界が基準を超えても、候補が劣ると証明されたわけではありません。候補側の保証半径モデルが粗い可能性があります。
3. Model 1は (p^*) による独立BSC近似です。HQC v5.1のModel 2に掲載されたLevel 1/3/5のDFR値とは異なる評価モデルです。Model 2の値を今回の比較に混ぜてはいけません。
4. 候補側のPatterson/Feng–Rao復号器の実行・実測は行いません。AG側は現状、Feng–Raoの順序境界ではなく設計距離によるstrict BDD上界です。
5. Goppa多項式、AG評価点集合、符号の具体的な埋め込みや生成行列は構成・検証しません。候補の数値は、これらの存在と次元条件を別途確認する必要があります。

したがって、この探索の役割は「同じ (p^*) の下で、明示した保証モデルによる上界を使って候補を絞る」ことです。最終的な優劣を判断するには、候補復号器固有の失敗上界を導入し、必要に応じて実装・実験でも確認する必要があります。


## Binary Goppa（Patterson保証半径）+ one-point AG 外符号

\`concat_family_search\` は、Binary Goppa 内符号と one-point AG 外符号の組み合わせを評価できます。次の例は、Hermite 曲線上の AG 外符号と Binary Goppa 内符号を探索します。

\`\`\`sh
make concat_family_search
./concat_family_search --curve hermite --q 4 \
  --channel-p 0.01 --target-log2 -128 \
  --inner-family goppa \
  --goppa-m-min 7 --goppa-m-max 8 \
  --goppa-n-min 64 --goppa-n-max 128 \
  --goppa-t-min 2 --goppa-t-max 4 \
  --outer-M-min 12 --outer-M-max 20 \
  --sort rate --top 20
\`\`\`

BBGS のように曲線の有限体次数・評価点数・種数を別途確認して入力する場合は、例えば次の形です（数値は実在曲線・評価点集合について独立に確認した値を指定してください）。

\`\`\`sh
./concat_family_search --curve bbgs --q 4 --outer-m 6 \
  --outer-n 1009 --outer-g 123 \
  --channel-p 0.01 --target-log2 -128 \
  --inner-family goppa \
  --goppa-m 8 --goppa-n-min 128 --goppa-n-max 160 \
  --goppa-t-min 2 --goppa-t-max 4 \
  --outer-M-min 246 --outer-M-max 300 \
  --sort rate --top 20
\`\`\`

### DFR上界の意味

この組み合わせで使う評価は、Patterson 復号器や Feng–Rao 復号器を実行して得る実測DFRではありません。保証訂正半径に基づく、明示的な保守上界です。

1. Binary Goppa 符号は設計パラメータ \(m,t\) に対して \(d_i\ge 2t+1\) の距離保証を使います。Patterson 復号が保証する半径は \(t\) です。
2. 独立BSCの下で、内符号ブロックの失敗確率を
   \[
   p_i\le\Pr[\operatorname{Bin}(n_i,p)>t]
   \]
   と評価します。保証半径を超えた誤りをすべて失敗として数えるため、半径外で Patterson 復号が成功する場合は評価に含めません。
3. one-point AG 外符号は、入力した \(n_o,g,M\) に対して \(d_o\ge n_o-M\) という設計距離下界を使い、strict BDD の保証半径 \(\lfloor(d_o-1)/2\rfloor\) で評価します。
4. 内符号ブロックの誤り事象が独立同分布であると仮定し、外符号の失敗確率を二項分布の裾確率で上から評価します。

### 現時点で含めていないもの

- **Patterson の実装・実測：** 現在は Patterson の保証訂正半径を使う確率上界です。シンドローム計算、鍵方程式、実際の復号失敗挙動は実行しません。
- **Feng–Rao の order bound：** AG の Weierstrass 半群・順序集合などの情報を用いた改善訂正能力はまだ計算しません。現状は \(n_o-M\) の設計距離下界を使います。
- **具体的な符号の構成証明：** BBGS/Miura の入力値や評価点集合、Goppa 多項式、内符号から外符号アルファベットへの部分符号埋め込みは、この探索器だけでは構成・証明しません。特に既定の内符号次元選択は、外符号シンボル幅を収容する二元部分符号が取れることを仮定します。
- **ブロック間相関：** 内符号ブロックの誤りが独立でない通信路・インターリーブ構成には、この二項裾確率をそのまま適用できません。

出力には \`inner_decoder\`、\`outer_decoder\`、\`channel_model\` と各段の確率上界の説明が表示されます。これにより、候補のDFR値だけでなく、どの保証を使った数値なのかをCSV/ログと一緒に確認できます。

この段階で「Goppa + AG が評価できる」と言えるのは、上記の設計距離・独立BSCモデルによる理論上界です。Feng–Rao の実際の訂正能力まで含む評価は、次の独立した拡張課題です。



## GF(4096) Hermitian 外符号 + Binary Goppa 内符号の短縮探索

`hermitian_goppa_shortening_search` は、Hermitian 曲線
\[
y^{64}+y=x^{65}
\]
上の外符号（GF(4096)、評価位置数 \(n_0=64^3=262144\)、種数 \(g=2016\)）と、
GF(4096) を拡大体とする Binary Goppa 内符号の設計パラメータを同時に探索します。

ビルド：

```sh
make hermitian_goppa_shortening_search
```

実行例（内符号長4096、Goppa次数を1～300、外符号の短縮後長を8192に固定）：

```sh
./hermitian_goppa_shortening_search \
  --channel-p 0.01 --target-log2 -128 \
  --inner-n-min 4096 --inner-n-max 4096 \
  --inner-t-min 1 --inner-t-max 300 \
  --outer-n-min 8192 --outer-n-max 8192 \
  --top 20
```

主な探索引数：

- `--channel-p P`：ビット反転確率。
- `--target-log2 X`：DFR上界の目標（例：`-128` は \(2^{-128}\) 以下）。
- `--inner-n-min/max`、`--inner-t-min/max`：Goppa 内符号の支持長・多項式次数。
- `--outer-n-min/max`：短縮後に残す Hermitian 評価位置数。
- `--outer-n-step`、`--outer-a-step`：探索刻み幅。
- `--top N`：表示候補数。`--sort rate`（既定）は符号化率順、`--sort dfr` はDFR上界順です。

### 短縮と設計下界

内符号には Binary Goppa の設計下界
\[
k_i\ge n_i-12t,\qquad d_i\ge 2t+1
\]
を使い、Patterson の保証半径 \(t\) を使います。外符号の GF(4096) シンボルを内符号に格納するには、少なくとも \(k_i\ge12\) が必要です。そのため、探索では \(n_i-12t\ge12\) を満たさない候補を除外します。

したがって、例えば \(n_i=900,t=300\) は \(k_i\ge900-3600\) という下界から12ビットの埋め込みを保証できず、この探索では採用しません。これは「実際の符号次元が必ず0」という主張ではありません。具体的なGoppa多項式・支持集合を構成し、二元検査行列の階数を計算するまでは、実次元は未確認です。

外符号では、元の評価位置数 \(n_0=262144\) から \(s=n_0-n_o\) 位置を短縮します。削除位置で符号語が0になる条件を課し、元の除数次数を \(M=a+s\) とすると、短縮後の残余除数次数は \(a\) です。\(a>2g-2\) の範囲で、Riemann--Roch と設計距離から
\[
k_o\ge a+1-g,\qquad d_o\ge n_o-a
\]
を使います。短縮後の距離下界は、短縮位置数を増やしただけでは自動的に増えるわけではありません。候補ごとに \(n_o-a\) を再計算します。

連接後の設計下界は
\[
N=n_i n_o,\quad K\ge12k_o,\quad d\ge(2t+1)(n_o-a)
\]
です。DFR上界は、独立BSCブロックを仮定し、内符号の失敗確率を
\[
p_i\le\Pr[\operatorname{Bin}(n_i,p)>t]
\]
で上から評価し、外符号の保証半径 \(\lfloor(d_o-1)/2\rfloor\) を超えるシンボル誤りの確率を計算します。

### 結果の限界

このプログラムは理論パラメータ探索器です。Goppa多項式、支持集合、Hermitian評価点、生成行列・検査行列を構成せず、Patterson復号器やAG復号器も実行しません。従って、出力は設計下界に基づく保守的なDFR上界であり、実測DFRではありません。

また、内符号の \(k_i\ge n_i-12t\) は次元の下界です。12次元部分符号の実在・具体的な基底と、外符号シンボルから内符号への埋め込みは、次段階で実際の有限体・行列を構成して確認する必要があります。内符号の `inner-n` は選択したGoppa支持長であり、固定された親符号の座標短縮とは区別しています。

## 誤り生成方式の比較

連接符号の誤り生成モデル（従来の固定重み一様方式、HQC型巡回畳み込み、AND＋独立ランダム置換）と実験方法は [README_NOISE_MODELS_ja.md](README_NOISE_MODELS_ja.md) を参照してください。
