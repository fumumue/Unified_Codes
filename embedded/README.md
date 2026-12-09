# Unified Codes — 組み込み向け開発ブランチ

## 1. このブランチの目的

このブランチは、Unified_Codes の符号理論・有限体演算を、デスクトップPCだけでなく、メモリやCPU時間に制約のある組み込み環境へ移植するための開発領域です。

目標は次のとおりです。

- 演算コアを標準C中心に整理し、OSへの依存を分離する。
- ITRON系RTOSやX68000など、異なる環境へ移植しやすくする。
- 固定長メモリを基本にし、動的メモリ確保やホストOS機能への依存を段階的に減らす。
- 小さな単体テストを用意し、ターゲットへ持ち込む前にホストPCでも確認できるようにする。
- GNU Make、Automake、Autoconfを使えない開発環境でも、IDEまたはコンパイラの直接呼び出しでビルドできるようにする。

現時点では移植の土台を整備している段階です。統合復号プログラム全体がITRON上で動作する完成版ではありません。

## 2. 現在の構成

| パス | 役割 |
|---|---|
| `core/uc_gf.h`, `core/uc_gf.c` | GF(2^m) の有限体演算モジュール |
| `port/uc_port.h` | メモリ確保、時刻、ログ出力などのOS依存機能の抽象インターフェース |
| `port/uc_port_posix.c` | POSIX環境向けのポート実装 |
| `port/uc_task.h`, `port/uc_task.c` | OS非依存のタスク・ライフサイクル入口 |
| `tests/gf_test.c` | 有限体演算の単体テスト |
| `tests/task_test.c` | タスク・ライフサイクルの単体テスト |
| `BUILDING_NO_MAKE.md` | Makeを使わないビルド手順 |
| ルートの `unified_codes.c` | 既存の統合プログラム。組み込み移植は継続中 |

## 3. 使い方と具体例

### 3.1 有限体演算を使う

`uc_gf_ctx` に有限体のテーブルを保持します。例えば GF(2^4) を多項式 x^4+x+1（0x13）で初期化し、3と5の積を計算する例です。

```c
#include "uc_gf.h"
#include <stdio.h>

int main(void)
{
    /* 約96 KiBになり得るため、小さなタスクスタックには置かないこと。
       実機では静的領域などに配置する。 */
    static uc_gf_ctx gf;
    uc_gf_elem product;

    if (uc_gf_init(&gf, 4u, 0x13u) != 0) {
        return 1;
    }

    if (uc_gf_mul(&gf, 3u, 5u, &product) != 0) {
        return 1;
    }

    printf("3 * 5 = %u in GF(2^4)\\n", (unsigned)product);
    return 0;
}
```

このモジュールは既定で GF(2^m), 1 <= m <= 14 を対象にします。指定する多項式は、その次数に対する原始多項式である必要があります。最大次数を変更する場合は、全ソースで同じ `UC_GF_MAX_M` を指定して再ビルドしてください。

### 3.2 RTOSタスクから処理を呼び出す

`uc_task_entry()` はタスクを生成する関数ではありません。ITRONなどのOSが起動したタスクエントリ関数の中から呼び出し、アプリケーション処理の開始・反復・待機・終了を共通化するための関数です。

```c
#include "uc_task.h"

static int app_init(void *arg)
{
    (void)arg;
    return 0;
}

static int app_step(void *arg)
{
    (void)arg;
    /* ここに1回分の演算処理を記述する。
       0: 続行、正数: 正常終了、負数: エラー */
    return 1; /* この例では1回で終了 */
}

static void app_wait(void *arg)
{
    (void)arg;
    /* 継続処理を行う場合、ここを対象RTOSの待ち処理に接続する。
       例: イベント待ち、周期待ち、タスク休止など。 */
}

static void app_shutdown(void *arg)
{
    (void)arg;
}

void application_task(void)
{
    const uc_task_ops ops = {
        app_init,
        app_step,
        app_wait,
        app_shutdown
    };

    (void)uc_task_entry(&ops, 0);
}
```

実際のITRONタスクエントリの引数・戻り値・終了方法は、採用するITRON実装に合わせて調整してください。上記の `application_task` は接続イメージであり、特定のITRON製品向けの完成コードではありません。継続処理を行う場合は `wait` で待機または休止し、タスクがCPUを占有しないようにしてください。

## 4. 推奨開発環境

用途に応じて、次の環境を推奨します。

| 用途 | 推奨環境 | 備考 |
|---|---|---|
| まず動作を確認する | LinuxまたはWindows上のGCC | ホスト側で単体テストを実行 |
| ITRONへ移植する | 使用するRTOSに対応したクロスGCCとベンダー/RTOS付属IDE | ITRON仕様・実装ごとのタスクAPIやリンク設定が必要 |
| X68000向けに移植する | 68000対応GCCクロスコンパイラとX68000用実行環境 | CPU、ABI、ライブラリ、実機またはエミュレータで確認 |
| ソース編集 | Vim、Emacs、Visual Studio Code等 | エディタは任意。Makeは不要 |

### メモリ・CPUについて

- 有限体コンテキスト `uc_gf_ctx` は、最大設定で約96 KiBです。小さなタスクスタックではなく、静的領域または専用メモリ領域に配置してください。
- 組み込みターゲットでは、配列サイズ・スタックサイズ・ヒープサイズ・整数幅をコンパイラとリンカの設定で確認してください。
- 最初は GF(2^4) や GF(2^6) など小さな設定で動作を確認し、その後に必要な体の次数へ広げる方法を推奨します。
- 割り込みハンドラ内で重い復号処理を直接実行せず、タスクへ処理を渡す構成を基本にしてください。

## 5. Makeを使わないビルド

このブランチでは GNU Make、Automake、Autoconfを前提にしません。ファイルをIDEのプロジェクトへ登録するか、コンパイラを直接呼び出してください。

有限体テストの例（リポジトリのルートで実行）：

```sh
gcc -O2 -std=c99 -Wall -Wextra -Iembedded/core \
  embedded/core/uc_gf.c embedded/tests/gf_test.c \
  -o gf_test
./gf_test
```

タスクライフサイクルテストの例：

```sh
gcc -std=c99 -Wall -Wextra -Iembedded/port \
  embedded/port/uc_task.c embedded/tests/task_test.c \
  -o task_test
./task_test
```

統合プログラムのコンパイル例やIDEへの登録方法は [BUILDING_NO_MAKE.md](BUILDING_NO_MAKE.md) を参照してください。上記のGCCコマンドはホスト側での例です。ターゲット用コンパイラ名、CPUオプション、リンカスクリプト、ライブラリ指定は実際の環境に合わせる必要があります。

## 6. 現在の制限・未検証事項

- `uc_task` はOS非依存のライフサイクル部品であり、ITRONのタスク生成・イベント待ちAPIを直接呼び出す実装ではありません。
- `uc_port.h` の抽象APIはありますが、既存の `unified_codes.c` 全体がこのAPIを通じて動作する状態にはなっていません。
- `unified_codes.c` にはコマンドライン引数、標準入出力、動的メモリ確保などのホスト環境依存が残っています。
- `moffet_hu_complete_integrated.c` など他の大型開発用ソースは、このブランチの組み込み構成へまだ統合・監査されていません。
- 特定のITRON実装、クロスコンパイラ、X68000実機・エミュレータでのビルドや実行は、まだ確認済みとはしていません。

したがって、現時点で提供しているのは「組み込み移植のための部品と、Make不要のビルド手順」です。実機対応済み・リアルタイム動作保証済みという意味ではありません。対象OSとCPUが決まった段階で、OSアダプター、メモリ配置、入出力、タスク周期を個別に実装・検証します。
