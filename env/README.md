# DRIFT Build Environments

`env/` は、OS、クラスタ、Docker、コンパイラごとの差分を閉じ込めるための
ビルド設定置き場です。`install.sh` は `BUILD_ENV=<name>` または
`BUILD_PROFILE=<name>` から `env/<name>.env` を読み込み、fpm で Fortran core を
build/install した後、Python wrapper 用の `drift/libdrift.*` を更新します。

## 使い方

| 目的 | コマンド例 |
|---|---|
| ホスト名から自動判定して共有ライブラリを更新 | `make` |
| 環境を明示して共有ライブラリを更新 | `make BUILD_ENV=generic` |
| 旧名の profile 変数で指定 | `make INSTALL_PROFILE=camphor` |
| install script を直接呼ぶ | `BUILD_ENV=generic ./install.sh` |
| Fortran test だけ実行 | `make test` |

Windows では `.venv/Scripts/python.exe` と `.venv/Scripts/fpm.exe` を優先します。
Linux/WSL では `.venv/bin/python` と `.venv/bin/fpm` を優先します。

## 既存環境

| ファイル | 想定環境 | 備考 |
|---|---|---|
| `common.env` | 全環境 | すべての env の前に読む共通既定値。 |
| `generic.env` | ローカル gfortran | module を使わない標準設定。 |
| `camphor.env` | Camphor または Camphor 互換 | 現状は placeholder。必要になった時点で module と flags を実機に合わせる。 |
| `template.env` | 新規環境の雛形 | 新しいクラスタ、Docker、cross build 設定を追加するときにコピーする。 |

## `env/*.env` の契約

各 env ファイルは bash として `source` されます。環境依存の module load、
コンパイラ名、最適化フラグ、共有ライブラリ link flag はここに置き、
`Makefile` や `install.sh` にホスト固有パスを増やさないでください。

| 変数 | 必須 | 役割 |
|---|---:|---|
| `USE_MODULES` | No | `1` なら `MODULES_TO_UNLOAD` / `MODULES_TO_LOAD` を `install.sh` が処理する。 |
| `MODULES_TO_UNLOAD` | No | build 前に unload する module 名の空白区切りリスト。 |
| `MODULES_TO_LOAD` | No | build 前に load する module 名の空白区切りリスト。 |
| `FC` | Yes | Fortran compiler。fpm の `--compiler` と共有ライブラリ link に使う。 |
| `FFLAGS` | Yes | Fortran compile flags。共有ライブラリ化するため `-fPIC` 相当を含める。 |
| `SHARED_LDFLAGS` | No | `libdrift.*` を link するときだけ使う runtime/RPATH/static link flags。 |
| `FPM` | No | `.venv` や PATH 以外の fpm 実行ファイルを使う場合に指定する。 |

## 新しい環境の追加手順

1. `env/template.env` を `env/<name>.env` にコピーする。
2. `FC`, `FFLAGS`, `SHARED_LDFLAGS`, module 設定を実機に合わせる。
3. `make BUILD_ENV=<name>` で `drift/libdrift.*` が更新されることを確認する。
4. `make test` または `.venv/Scripts/python.exe -m drift.cli validate --case all` で軽い検証を行う。
5. ホスト名から自動判定したい場合だけ、`install.sh` の `detect_host_profile` に `<name>` を追加する。

## 方針

- Python の prepare、出力解析、可視化は `.venv` の Python を使う。
- シミュレーション本体と共有ライブラリは Fortran/fpm で build する。
- コンパイラや module の差分は `env/<name>.env` に閉じ込める。
- `build/`, `lib/`, `include/`, `drift/libdrift.*` は生成物であり、env 切り替え後は必要に応じて clean build する。
