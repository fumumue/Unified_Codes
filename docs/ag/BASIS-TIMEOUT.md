# unified_codes: 基底検証の時間制限と復号継続

## 変更内容

`--basis-compare` の基底比較を子プロセスで実行し、既定60秒で打ち切れるようにしました。

- 60秒以内に完了: 比較結果を表示し、その後もシンドローム生成・復号へ進みます。
- 60秒を超過: 比較プロセスだけを停止し、`BASIS CHECK: SKIPPED` と理由を表示して、シンドローム生成・復号へ進みます。
- 比較がFAIL/PARTIAL: その結果を表示したうえで復号へ進みます。
- 対応する有理点がない: 基底比較をスキップしたことを表示し、復号へ進みます。

時間制限は基底比較だけに適用します。シンドローム生成・復号そのものの実行時間制限ではありません。

## ビルド

`unified_codes` はルートの `Makefile` の既定ターゲットには含まれません。次のように個別にコンパイルしてください。

```sh
gcc -O2 -std=gnu11 -Wall -Wextra -fopenmp unified_codes.c -lm -o unified_codes
```

OpenMP を使わない場合：

```sh
gcc -O2 -std=gnu11 -Wall -Wextra unified_codes.c -lm -o unified_codes
```

ルートの `make` は `moffet`、`hqc_rmrs_dfr`、`concat_dfr` をビルドします。

## 使い方

既定は60秒です。

```sh
./unified_codes --curve bbgs --m 9 --poly 0x211 --q 8 --a 2 --b 1 \
  --len 9000 --errors 1 --M 4075 --basis-compare -vote
```

明示的に60秒を指定する場合:

```sh
./unified_codes --curve bbgs --m 9 --poly 0x211 --q 8 --a 2 --b 1 \
  --len 9000 --errors 1 --M 4075 --basis-compare --basis-timeout 60 -vote
```

短い時間でタイムアウト経路を試す場合（1秒の例）:

```sh
./unified_codes --curve bbgs --m 9 --poly 0x211 --q 8 --a 2 --b 1 \
  --len 9000 --errors 1 --M 4075 --basis-compare --basis-timeout 1 -vote
```

`--basis-timeout` は1〜3600秒を指定できます。

## 検証した実行

上記の1秒テストを実行し、次を確認しました。

```text
# BASIS CHECK: SKIPPED after 1-second time limit; continuing to syndrome/decoder.
# WARNING: no basis verification PASS is claimed; syndrome/decoding output is experimental.
# one-point code: M = 4075, g = 2037, ...
# monomial syndrome tables on 4582 lattice points ...
# setup ...
# VOTE  1 of 1 errors recovered with the correct value, 1 reported -> OK
```

この試験はタイムアウト後にVOTE復号まで進むことを確認したものです。任意の曲線で基底が正しいことや、復号保証を証明したものではありません。

## 重要な注意

基底検証をスキップした場合でも、後段の既存デコーダは現在の曲線エンジンが構成した基底・シンドロームを使って動作します。そのため、出力された復号成功は実験結果であり、数学的な正当性の保証ではありません。`BASIS CHECK: SKIPPED` の警告は消さずに残してください。
