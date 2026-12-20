# ドキュメント目次

プログラム別・目的別に資料を整理しています。

## 現行ソースに対応する資料

### 統合符号実験プログラム

- [unified_codes の機能・ビルド・実行例](UNIFIED_CODES.md) — `unified_codes.c` の概要と CLI の説明。
- [基底検証の時間制限と復号継続](ag/BASIS-TIMEOUT.md) — `unified_codes` の基底比較に関する実装メモ。利用前に現行バイナリの `--help` と照合してください。

### 独立した計算プログラム

- [汎用連接符号 DFR 計算器](tools/CONCAT-DFR.md) — `concat_dfr.c` の入力モデル、計算仮定、ビルド方法。
- [HQC-RMRS DFR 計算器](tools/HQC-RMRS-DFR.md) — `hqc_rmrs_dfr.c` の Model 1 上界と探索条件。

### moffet

- [Laurent 展開・局所正則性チェック](moffet/LAURENT-EXPANSION-CHECK.md)
- [Hu–Zhao 基底計算](moffet/HU-ZHAO-BASIS.md)

これらは `moffet_hu_complete_integrated.c` を対象とする資料です。`unified_codes` の説明と混同しないでください。

## アーカイブ・過去の実験記録

[archive/](archive/) 以下には、古い README、別版の機能説明、または現在の main ブランチに対応するソース／スクリプトが確認できない実験メモを置いています。

- [旧統合 README](archive/README2-LEGACY.md)
- [Hu BBGS 基底添字列挙プログラムの資料](archive/HU-BBGS-BASIS-ENUMERATOR.md)
- [Srivastava / Generalized Srivastava 追加版の資料](archive/SRIVASTAVA-ADDITION.md)
- [高レート比較メモ](archive/HIGH-RATE-SWEEP-EXPERIMENT.md)
- [BBGS+Goppa と RS+RM の比較メモ](archive/RATE-COMPARISON-EXPERIMENT.md)
- [連接符号の手動レート指定メモ](archive/RATE-MANUAL-EXPERIMENT.md)

**注意:** アーカイブ資料に記載された実行ファイル名・ソース名・シェルスクリプトが、現在の main ブランチに存在するとは限りません。実行前に各資料の注意書きと現行のファイル一覧を確認してください。
