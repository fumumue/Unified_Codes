# ビルド手順（Make不要・ITRON/組み込み向け）

このブランチは GNU Make、Automake、Autoconf に依存しません。
ソースファイルを開発環境のプロジェクトへ登録し、コンパイラとリンカを直接実行してください。
専用IDEしかない環境では、以下のソース一覧をそのままプロジェクトへ登録します。

## 1. 有限体演算モジュールの単体テスト

登録するファイル：

- `embedded/core/uc_gf.c`
- `embedded/tests/gf_test.c`

インクルードパス：

- `embedded/core`

ホストGCCまたはコマンドライン型のGCCなら、リポジトリのルートで次を実行します。

```sh
gcc -O2 -std=c99 -Wall -Wextra -Iembedded/core \
  embedded/core/uc_gf.c embedded/tests/gf_test.c \
  -o gf_test
./gf_test
```

ITRON用IDEでは、同じ2つのCファイルをプロジェクトに登録してビルドし、生成したテストプログラムをターゲットで実行してください。
テストは標準入出力を使用するため、標準出力がない環境ではテスト用の `printf/puts` をシリアル出力等に置き換える必要があります。

## 2. 統合プログラム

対象ソース：

- `unified_codes.c`

GCCコマンドラインでのコンパイル例（実際のクロスGCC名・オプションは環境に合わせて変更）：

```sh
m68k-elf-gcc -O2 -std=gnu99 -Wall -Wextra \
  -DUC_X68000 -DMAXB=4096 -DMAXT=256 -DMAXGENUS=4096 \
  unified_codes.c -lm -o unified_codes
```

ITRON用IDEでは、上記のマクロ定義をプリプロセッサ設定へ、`-lm` 相当をリンク設定へ登録します。
コンパイラがGNU C99の一部機能に対応していない場合は、ソース側の互換修正が別途必要です。

## 3. OS非依存のタスク入口

追加した `embedded/port/uc_task.h` / `uc_task.c` は、OSタスクの中から呼び出す共通ライフサイクルです。ITRONのタスク生成APIそのものは呼びません。OS固有のタスクエントリ関数から `uc_task_entry(&ops, argument)` を呼びます。

- `init`: タスク開始時に一度実行
- `step`: 処理単位ごとに繰り返し実行。0で継続、正数で正常終了、負数でエラー
- `wait`: 継続時の待機・休止フック。ITRON側ではイベント待ちや周期待ちなどを接続
- `shutdown`: 初期化成功後、終了時に一度実行

RTOSではCPUを占有しないよう、通常は `wait` を実装してください。

単体テストの直接ビルド例：

```sh
gcc -std=c99 -Wall -Wextra -Iembedded/port \\
  embedded/port/uc_task.c embedded/tests/task_test.c -o task_test
./task_test
```

## 4. ITRON移植についての重要な制限

現時点の `unified_codes.c` は、ITRONアプリケーションとして完成していません。
コマンドライン引数、標準入出力、動的メモリ確保などを使用しています。
ITRONのタスク起動関数、メールボックス、メモリプール、周期処理などに接続するには、使用するITRON仕様・実装に合わせたラッパーとOS依存層が必要です。

有限体モジュール `embedded/core/uc_gf.c` はヒープ、POSIX、OS APIに依存しない独立部品です。
ただし `uc_gf_ctx` は最大設定で約96 KiBを使用するため、小さなタスクスタックには置かず、静的領域または専用メモリ領域に配置してください。

## 5. まだ確認できていないこと

- 特定のITRON製品・開発IDEでのビルド
- 実機でのリンク・起動・実行
- タスクスタック、メモリプール、割り込みとの整合性
- 対象CPU・コンパイラのABIと整数サイズ

したがって、このブランチは「Make不要のソース構成と直接ビルド手順」を用意した段階です。ITRON実機対応済みとは扱いません。
