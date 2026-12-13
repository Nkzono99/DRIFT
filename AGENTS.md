# AGENTS.md

DRIFT（Dust Release, Impact, and Flight Tracker）は、forward のテスト粒子手法で帯電ダスト粒子の放出・飛翔・衝突を追う
simulator です。Fortran の runner（`src/`、`app/`）と、入力の準備・解析・出力変換の Python 層（`drift/`）から成ります。
仕様は [SPEC.md](SPEC.md)、構成・物理・入力キーの文書は `docs/`（一覧は `docs/README.md`）にあります。

## 変えるときに守ること

- canonical HDF5 product（field snapshot、charging LUT、release kernel、出力）は Python と Fortran の両方が読み書きする。
  dataset、dtype、単位、配列次元を変えるときは、両側の reader/writer を同じ変更で直す。
- DRIFT は release から impact までを時間の正方向に追う。backtrace や確率評価（`vdist-solver-fortran` の役割）は持ち込まない。
- SPEC で決まっていない項目（放出分布、帯電モデル、表面衝突、出力形式）は差し替えられる形にし、値や形を埋め込まない。
  SPEC に無い公開 API を足すときは `docs/` に「暫定」と書く。
- 挙動を変えたら、同じ変更で README と `docs/` を直す。物理の仮定は `docs/physics.md` か `SPEC.md` に残す。
- `drift/agent_context/skills/drift-runops/SKILL.md` は wheel に入り（`pyproject.toml` の package-data と `MANIFEST.in`。
  入るのは `*.md` だけ）、次の release から runops が利用者の project に配る。drift-sim の入力・出力・完了の約束
  （行単位の TOML、`drift_diagnostics.txt`、`[parallel] nodes`）を変えたら、`drift/runops_adapter.py` とこの skill を合わせて直す。
  `tests/test_runops_adapter.py` は、この file が `---\nname: drift-runops\n` で始まることを確かめる。

## 環境

- テストの置き場は 2 つある: `test/test_*.f90`（Fortran、fpm が自動検出）と `tests/test_*.py`（Python、unittest）。
- Python は 3.11 以上で、可能ならリポジトリ直下の `.venv/`（`.venv/bin/python`）を使う。
  `make` は `.venv/bin/python` と `.venv/bin/fpm` があればそれを使い、Fortran の
  `test_hdf5_io` は `.venv/bin/python`（無ければ `/usr/bin/python3`）で Python の contract
  script を実行する。その Python に drift と h5py が入っていないと、この test は Python 側で落ちる
  （KUDPC の `/usr/bin/python3` は 3.6）。
- Fortran test は `make test`（CI と同じ。`scripts/fpm-env.sh` 経由の `fpm test`）。
  wrapper は hostname が `camphor*` / `gardenia*` なら `env/<name>.env` で Intel MPI と HDF5 の
  module を読み、中断した build が残した古い digest を消してから fpm を呼ぶ。直接の `fpm test` は
  この 2 つを通らないので、HDF5 が見えている native 環境だけで使う（詳細は `docs/development.md`）。
- camphor/gardenia では wrapper が MPI runtime を有効にして build する（`ENABLE_MPI_RUNTIME=auto`）。
  `MPI_Init` を呼ぶ `test_mpi_spatial_runner` と `test_mpi_spatial_large_runner` は fpm の直接起動では
  確認にならないので、`.agents/skills/run-mpi-tests/SKILL.md` の runner で実行する。native 環境ではこの 2 つは
  skip を表示して終わる。

## チェック

| 変えたもの | 走らせるもの |
|---|---|
| Fortran | `make test` |
| Python と Fortran の HDF5 interface | `make test` と `python -m drift.cli validate --case all` |
| Python、runops adapter、`drift/agent_context/skills/` | `python -m unittest discover -s tests -v`（runops が無いと adapter の render test は skip） |
| OhHelp、MPI-HDF5、粒子 storage、streaming record | 上に加えて `.agents/skills/run-mpi-tests/SKILL.md` の runner |
