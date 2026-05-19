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

`make build` と `make test` は fpm の wrapper です。既定の `BUILD_ENV=auto` では、
hostname が `camphor*` の場合だけ `env/camphor.env` を読み、Intel MPI wrapper と
MPIEMSES3D と同系統の最適化 flag で build します。それ以外の環境では native fpm
として動きます。`ENABLE_HDF5=auto` では camphor build だけ Fortran HDF5 I/O を
有効化し、native build では HDF5 なしで通します。

```bash
make build
make test
make opt-report BUILD_ENV=camphor
make build BUILD_ENV=camphor OPENMP=1
make check BUILD_ENV=camphor   # IPO を切った確認 build
```

camphor 以外で明示的に同じ設定を試す場合は `BUILD_ENV=camphor` を指定します。
module 環境が無い場合は失敗します。

Fortran HDF5 I/O を native 環境で有効化する場合は、HDF5 Fortran module と library
を見えるようにしてから `ENABLE_HDF5=1` を指定します。

```bash
HDF5_FFLAGS="-I/path/to/hdf5/include" \
HDF5_LDFLAGS="-L/path/to/hdf5/lib -lhdf5_fortran -lhdf5" \
make test ENABLE_HDF5=1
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
python -m pip install -e .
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

Fortran test だけなら、container 内で Python venv を作らず次のように実行できます。

```powershell
docker run --rm -v "${PWD}:/work" -w /work gcc:12 bash -lc `
  "apt-get update >/dev/null && apt-get install -y python3-pip >/dev/null && python3 -m pip install --break-system-packages fpm >/dev/null && make test"
```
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
3. Fortran runner の入力に必要なものだけ `drift/bridge/fortran/` の CSV bridge に出す。
4. CSV 列、dtype、単位、配列形状を Fortran reader/writer と同時に更新する。
5. docs と README の例を実装と同じタイミングで更新する。
