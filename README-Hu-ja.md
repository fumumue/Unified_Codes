# Hu–Zhao基底計算（moffet）

## 今回の変更

- `--basis-hu-list` を追加。Hu–Zhaoの格子点集合から得た単項式基底を表示する。
- 既存の `--basis-range A:B` をHu基底の表示範囲にも適用する（1始まり、表示だけを制限）。
- 基底要素ごとに `vP`, `vQ`, `vV` の値を表示する。
- 評価行列の階数計算が時間切れ・メモリ不足などで省略された場合、誤って完全PASSと表示せず `PARTIAL` とする。
- 曲線の種数がHuの公式と一致しない場合はFAILにする。
- 配列確保失敗・サイズオーバーフローのチェックを追加。
- 既存の `--basis-timeout` と他のデコーダ経路は変更していない。

## 適用条件

このHu–Zhao実装は、次の形の曲線に対するものです。

$$
 x^{q^2}+x^{q^2-1}y^q+x^{q^2-q}y^{q^2}+y=0.
$$

このソースの組み込みBBGS設定では `--a 1 --b 2` が該当します。任意のBBGSパラメータにそのまま適用できるわけではありません。たとえば `--a 2 --b 1` はこの実装の適用対象外です。

Huの命題に対応する基底候補は

$$
 x^i y^j,\quad (i,j)\in\Omega_{r,s,t}
$$

で、コード中では

$$
-t\le (q+1)i-qj<q^3+q^2+q-t,
$$
$$
-i-q^2j\le s,\qquad qi+j\le r
$$

を満たす整数対を列挙します。ここで

$$
\deg(rQ+sP+tV)=qr+s+(q-1)t.
$$

## ビルド

```sh
make
```

OpenMPを使う場合：

```sh
make clean
make OPENMP=1
```

## 再現テスト

q=4、GF(2^6)、`g=123` の例です。

```sh
./moffet --family ag --curve bbgs \\
  --a 1 --b 2 --m 6 --q 4 \\
  --basis-hu 64 0 0 --basis-hu-list --basis-range 1:10 \\
  --basis-timeout 60 --M 250 --errors 1
```

末尾5個だけ表示する場合：

```sh
./moffet --family ag --curve bbgs \\
  --a 1 --b 2 --m 6 --q 4 \\
  --basis-hu 64 0 0 --basis-hu-list --basis-range 130:134 \\
  --basis-timeout 60 --M 250 --errors 1
```

この設定では

- divisor degree = `4*64 = 256`
- genus = `123`
- RR dimension = `256 + 1 - 123 = 134`
- Huの格子点数 = `134`
- P,Q,Vの付値条件 = PASS
- 非零座標を持つ有理点1008点上の評価行列の階数 = `134`

を確認しました。

## 結果の読み方と限界

- `|Omega| = RR dimension -> PASS` は、`deg(D)>2g-2` の場合にRR次元と候補数が一致したことを示します。
- `valuations -> PASS` は、コードが識別したNewton辺の重みを使って各候補の付値不等式を確認したものです。
- `evaluation rank N of N -> PASS` は、表示された有理点集合上で候補関数が一次独立であることを確認します。評価点数が次数以下の場合などは判定を省略し、最終結果を `PARTIAL` とします。
- これらの検査は、曲線モデル・種数・場所の同定がHu論文の仮定と一致することを前提とした計算検証です。異なるBBGSモデルへの一般化を証明したものではありません。

今回の変更はHu方式の一覧出力と検証表示を整えた段階です。論文の仮定と場所の対応を独立に照合する作業は引き続き必要です。

## BBGS の a, b に関する制限

現在の `--basis-hu` は組み込みBBGSで `a > b` の場合、警告を表示して処理を終了します。
