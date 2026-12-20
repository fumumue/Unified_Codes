# Unified Codes

代数幾何（AG）符号と古典的誤り訂正符号を中心に、符号の構成・復号・誤り耐性を C で調べる研究・実験用リポジトリです。

このリポジトリには複数の独立した実行プログラムがあります。**すべてが1つの実行ファイルに統合されているわけではありません。**

## 収録プログラム

| プログラム | ソース | 用途 |
|---|---|---|
| `unified_codes` | `unified_codes.c` | AG符号・古典符号の構成、復号、ランダム誤り実験 |
| `moffet` | `moffet_hu_complete_integrated.c` | AG符号・基底検証などの別実装 |
| `concat_dfr` | `concat_dfr.c` | 一般的な二段連接符号の理論DFR計算 |
| `hqc_rmrs_dfr` | `hqc_rmrs_dfr.c` | HQC-RMRS Model 1 に基づく理論DFR上界とパラメータ探索 |

## ビルド

リポジトリ直下で `make` を実行すると、Makefile の既定ターゲットである `moffet`、`hqc_rmrs_dfr`、`concat_dfr` をビルドします。

```sh
make
```

**既定の `make` は `unified_codes` をビルドしません。** `unified_codes.c` は次のように個別にコンパイルします。

```sh
cc -O2 -std=gnu11 -Wall -Wextra unified_codes.c -lm -o unified_codes
```

OpenMP を使う環境では、必要に応じて `-fopenmp` を追加してください。各ターゲットの詳細は [Makefile](Makefile) を参照してください。

## ドキュメント

詳しい説明・実行例・制約は [ドキュメント目次](docs/README.md) にまとめています。

- [unified_codes の機能・使い方](docs/UNIFIED_CODES.md)
- [汎用連接符号 DFR 計算器](docs/tools/CONCAT-DFR.md)
- [HQC-RMRS DFR 計算器](docs/tools/HQC-RMRS-DFR.md)
- [AG 基底検証の時間制限](docs/ag/BASIS-TIMEOUT.md)
- [moffet の基底検証資料](docs/moffet/)

過去の実験記録や、現在の main ブランチに対応するソース・スクリプトが確認できない資料は [アーカイブ](docs/archive/) に分けています。アーカイブ内のコマンド例は、現行ブランチでそのまま実行できるとは限りません。

## 実験結果の注意

理論上の訂正保証と、有限回のランダム試行で観測した成功率は区別してください。DFR の数値は使用した確率モデルや独立性などの仮定に依存します。基底検証が `SKIPPED` または `PARTIAL` の場合、復号成功を数学的な正当性の証明として扱わないでください。

本リポジトリの実装・実験結果は、暗号方式としての安全性や本番用途の信頼性を保証するものではありません。

## ライセンス

[LICENSE](LICENSE) を参照してください。
