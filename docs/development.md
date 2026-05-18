# 開発ガイド

## 環境

```bash
python3.11 -m venv .venv
.venv/bin/python -m pip install --upgrade pip setuptools wheel
.venv/bin/python -m pip install -e .
```

Fortran だけ確認する場合は Python 環境なしでも進められます。

```bash
fpm build
fpm test
```

共有ライブラリを Python package に同期する場合は:

```bash
make
```

環境依存の compiler、module、link flag は `env/<name>.env` に分離します。
`make BUILD_ENV=generic` または `make INSTALL_PROFILE=camphor` のように指定でき、
詳細な env ファイルの契約は [`../env/README.md`](../env/README.md) を参照してください。

## Windows での開発

Windows では WSL2 上の Ubuntu 24.04 以降で進めるのが最も素直です。リポジトリは
`/mnt/c/...` ではなく WSL 側のホームディレクトリ配下に clone すると、Fortran
build と Python virtualenv の I/O が安定します。

```bash
sudo apt update
sudo apt install -y build-essential gfortran make git python3.12 python3.12-venv python3-pip
git clone https://github.com/Nkzono99/DRIFT.git
cd DRIFT
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install --upgrade pip setuptools wheel fpm
python -m pip install -e ".[plot]"
python -m drift.cli validate --case all
```

`fpm` は PyPI からも入れられます。

```bash
python3 -m pip install --user --upgrade fpm
~/.local/bin/fpm --version
```

Docker Desktop を使う場合は、クリーンな Linux 環境で smoke check する用途に
向いています。PowerShell では次のように作業ツリーを mount します。

```powershell
docker run --rm -it -v ${PWD}:/work -w /work gcc:12 bash
```

Fortran test と共有ライブラリ更新だけなら、container 内で Python venv を作らず
次のように実行できます。

```powershell
docker run --rm -v "${PWD}:/work" -w /work gcc:12 bash -lc `
  "apt-get update >/dev/null && apt-get install -y python3-pip >/dev/null && python3 -m pip install --break-system-packages fpm >/dev/null && make test"

docker run --rm -v "${PWD}:/work" -w /work gcc:12 bash -lc `
  "apt-get update >/dev/null && apt-get install -y python3-pip >/dev/null && python3 -m pip install --break-system-packages fpm >/dev/null && make"
```

Docker での `make` は Linux 用 `drift/libdrift.so` を更新します。Windows Python が
読む `drift/libdrift.dll` は Docker では更新されません。Windows DLL を更新するには
Windows/MinGW の Fortran toolchain か cross build 設定が必要です。
`include/` に古い `.mod` が残っていると fpm が stale module を読むことがあります。
その場合は `build/` と `include/` を削除してから cold build してください。

ログインノードでは、ソース確認、軽い単体テスト、push までに留めます。
粒子数を増やす実行や大量 HDF5 を読む検証は、ローカルの WSL2/Docker か
スパコンの計算ノードに投げてください。

## テスト

`test/test_*.f90` を 1 ファイル 1 program の単位で追加します。小さな数値
挙動は `test/test_helpers.f90` の assertion helper を使って検証します。

## 仕様追加時の方針

1. 仕様から公開 API を先に決める。
2. Fortran core に閉じる型と手続きを追加する。
3. 必要なものだけ `src/api/` の `bind(c)` に出す。
4. Python wrapper の `argtypes`、dtype、配列形状を同時に更新する。
5. docs と README の例を実装と同じタイミングで更新する。
