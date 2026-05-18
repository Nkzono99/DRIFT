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

Docker Desktop を使う場合は、クリーンな Linux 環境で smoke check する用途に
向いています。PowerShell では次のように作業ツリーを mount します。

```powershell
docker run --rm -it -v ${PWD}:/work -w /work ubuntu:24.04 bash
```

container 内では WSL2 と同じ依存関係を入れてから `.venv` を作ります。

```bash
apt-get update
apt-get install -y build-essential gfortran make git python3 python3-venv python3-pip
python3 -m venv .venv
. .venv/bin/activate
python -c "import sys; assert sys.version_info >= (3, 11)"
python -m pip install --upgrade pip setuptools wheel fpm
python -m pip install -e .
python -m drift.cli validate --case all
```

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
