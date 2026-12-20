# Hu BBGS 基底列挙プログラム

Hu, “Explicit Construction of AG Codes From a Curve in the Tower of Bassa-Beelen-Garcia-Stichtenoth”, IEEE TIT 63(11), 7237–7246 (2017) の Proposition 6 / Equation (10) と Corollary 7 に基づき、
\(L(vP_1+rP_0+sQ+tV)\) の基底添字集合 \(\Omega_{v,r,s,t}\) を列挙する独立した C プログラムです。

## ビルド

```sh
make
```

## Hu 論文 Example 20 の再現

```sh
./hu_bbgs_basis
```

既定値は `q=2, c=5, a=3, b=2, v=60, r=s=t=0` です。論文 Example 20 に記載された8個の基底添字を再現します。

## パラメータ指定

```sh
./hu_bbgs_basis q c a b v r s t
```

例:

```sh
./hu_bbgs_basis 2 5 3 2 324 0 0 0
```

## 出力の意味

- 左側 `(i,j,k)` は \(x^i z^j w^k\)。
- 右側 `(i',j',k')` は Corollary 7 による同じ関数の表示 \(x^{i'}y^{j'}u^{k'}\)。
- `P1` 付値は `i` であり、列挙された `i` は相異なるため、Hu の証明と同じ一次独立性の判定を表示します。
- `j` と `k` は、論文の半開区間条件から天井関数で一意に決めます。
- 各項の4つの除数係数が、指定した除数の許容範囲を満たすか確認します。

## 対応範囲と注意

この版は Hu 論文の特別な族 `c=a+b`, `a=b+1`, `c>=5` を対象にし、さらに `p` が `a` を割らない場合の `P1` 表現を前提にしています。`q` が素数冪であることや標数 `p` が `a` を割らないことは、現版では利用者が確認してください。

このプログラムは論文の既知の定理に基づく**基底添字の列挙器**です。有限体演算、元の射影方程式からの特異点検出、正規化の独立構成、局所枝の計算、評価行列、シンドローム、復号はまだ実装していません。また、個々の関数の形式的な divisor は論文の Proposition 2 と 4 をそのまま用いています。したがって、これは Hu の定理の実装再現であり、一般の特異曲線に対する汎用 RR 計算器ではありません。

## 参照

C. Hu, “Explicit Construction of AG Codes From a Curve in the Tower of Bassa-Beelen-Garcia-Stichtenoth,” IEEE Transactions on Information Theory, 63(11), 7237–7246 (2017), Proposition 2, Proposition 4, Proposition 6, Corollary 7, Example 20.
