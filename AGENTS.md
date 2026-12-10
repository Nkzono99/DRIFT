# AGENTS.md

このリポジトリで作業するエージェント向けの入口です。KUDPC/HPC や
フィードバック管理の反復手順はユーザー環境の Codex plugin を優先し、
ここには DRIFT 固有の前提、判断基準、repo-local 補助だけを残します。

## プロジェクト概要

- プロジェクト名: `DRIFT` (`Dust Release, Impact, and Flight Tracker`)
- 目的: forward のテスト粒子手法で、帯電ダスト粒子の放出、飛翔、衝突を
  追跡するシミュレーター。
- 詳細仕様: [SPEC.md](SPEC.md) を一次ドラフトとする。実装時はこの仕様との
  対応を崩さない。
- 主要構成:
  - Fortran コア/runner: `src/core/`, `src/main/`, `src/physics/`, `src/io/`, `src/mpi/`, `app/`
  - Python prepare/解析/出力変換層: `drift/`
  - 入出力 schema と設定例: `schemas/`, `configs/`
  - テスト: `test/test_*.f90`
  - ビルド: `fpm.toml`, `Makefile`, `pyproject.toml`
  - repo-local agent 補助: `.agents/skills/`

## Plugin とスキルの使い分け

- `$kudpc-hpc-safe-workflows`, `$kudpc-host-role-routing`:
  京大スパコン上での host 判定、ログインノードと計算ノードの使い分け、ストレージ方針などの
  一般運用に使う。
- `$kudpc-slurm-jobs`: `tssrun`/`sbatch`、`--rsc`、MPI direct-launch の
  PMI エラーの扱いなど、計算ノード実行の一般手順に使う。
- `$kudpc-env-compile`: Modules、コンパイラ、MPI、HDF5 などの環境確認と
  build 方針に使う。
- `$run-mpi-tests`: DRIFT 固有の MPI runtime test runner
  `.agents/skills/run-mpi-tests/scripts/run_mpi_test.sh` を使うときだけ使う。
  一般的な Slurm/MPI 判断は KUDPC plugin に従う。
- `$improve-agent-harness`: `AGENTS.md` と `.agents/skills/` 自体を更新する。
- HarnessOps plugin (`$hops-*`): 作業摩擦、上流フィードバック、issue triage、
  lab/eval loop を HarnessOps に記録・整理するときに使う。

## 重要ファイル

- `src/core/types/drift_particle.f90`
  - ダスト粒子の最小データモデル。
- `src/core/utils/drift_integrator.f90`
  - forward 積分器。現状は一様場用の 1 step 更新。
- `drift/io/field_snapshot.py`, `drift/io/charging_lut.py`,
  `drift/io/release_kernel.py`
  - SPEC の canonical HDF5 product を読む。
- `app/drift_sim.f90`, `src/main/driver/drift_simulator.f90`
  - Fortran runner の入口と公開 façade。dust simulation は `drift-sim drift.toml` で直接実行する。
- `drift/runops_adapter.py`, `drift/agent_context/skills/`
  - runops の adapter と、runops が project に配る skill。drift-sim の入力・出力・完了の
    約束（行単位の TOML、`drift_diagnostics.txt`、`[parallel] nodes`）を変えたら合わせて直す。
- `docs/architecture.md`, `docs/physics.md`, `docs/inputs.md`
  - 仕様確定後に更新する設計文書。
- `SPEC.md`
  - DRIFT の目的、責務、canonical HDF5 product、CLI、検証項目の一次ドラフト。

## 開発環境

- Python は可能ならリポジトリ直下の `.venv/` を使う。
  - `.venv/bin/python`
  - `.venv/bin/pip`
- Fortran test:
  ```bash
  fpm test
  ```
- Python smoke test:
  ```bash
  python -m drift.cli validate --case all
  ```

## 変更時のルール

1. `SPEC.md` にない公開 API を広げすぎない。
   - 仮実装は `docs/` に「暫定」と明記する。
   - 物理モデルの仮定は `docs/physics.md` と `SPEC.md` のどちらに属するか
     判断して残す。
2. Python と Fortran の HDF5 product 整合を最優先する。
   - canonical HDF5 の dataset、dtype、単位、配列次元を変える場合は、
     対応する Fortran reader/writer 側も同時に確認する。
3. forward シミュレーターとしての責務を保つ。
   - `vdist-solver-fortran` は backtrace/確率評価が中心だが、DRIFT は release
     から impact までを時間正方向に追う。
4. 詳細仕様でまだ固定されていない項目をハードコードしない。
   - ダスト放出分布、帯電モデル、表面衝突、出力形式は差し替え可能にする。
5. 外部ユーザー向け挙動を変更したら README と docs を更新する。

## 推奨チェック

- Fortran のみ:
  - `fpm test`
- Fortran または Python/Fortran HDF5 interface の変更:
  - `fpm test`
  - `python -m drift.cli validate --case all`
- ドキュメントや agent harness の変更:
  - `$improve-agent-harness`
