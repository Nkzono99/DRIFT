# AGENTS.md

このリポジトリで作業するエージェント向けの入口です。詳細な反復手順は
`.agents/skills/` に置き、ここにはプロジェクト固有の前提と判断基準だけを
残します。

## プロジェクト概要

- プロジェクト名: `DRIFT` (`Dust Release, Impact, and Flight Tracker`)
- 目的: forward のテスト粒子手法で、帯電ダスト粒子の放出、飛翔、衝突を
  追跡するシミュレーター。
- 詳細仕様: [SPEC.md](SPEC.md) を一次ドラフトとする。実装時はこの仕様との
  対応を崩さない。
- 主要構成:
  - Fortran コア: `src/core/`, `src/io/`, `src/api/`
  - Python ラッパー/ワークフロー層: `drift/`
  - 入出力 schema と設定例: `schemas/`, `configs/`
  - テスト: `test/test_*.f90`
  - ビルド: `fpm.toml`, `Makefile`, `setup.py`, `install.sh`
  - エージェント用スキル: `.agents/skills/`

## スキルの使い分け

- `$build-lib`: Fortran 変更後に共有ライブラリを再ビルドし、
  `drift/libdrift.*` を更新する。
- `$run-fortran-tests`: `fpm test` または `fpm test --target ...` で
  Fortran 回帰を確認する。
- `$sync-wrapper-interface`: `drift/wrapper.py` と `src/api/*.f90` の
  `bind(c)` ABI を突き合わせる。
- `$improve-agent-harness`: `AGENTS.md` と `.agents/skills/` 自体を更新する。

## 重要ファイル

- `src/core/drift_particle.f90`
  - ダスト粒子の最小データモデル。
- `src/core/drift_integrator.f90`
  - forward 積分器。現状は一様場用の 1 step 更新。
- `src/api/drift_c_api.f90`
  - Python から呼ぶ `bind(c)` エントリポイント。
- `drift/wrapper.py`
  - `ctypes` で共有ライブラリをロードし、Fortran の C API を呼び出す。
- `drift/io/field_snapshot.py`, `drift/io/charging_lut.py`,
  `drift/io/release_kernel.py`
  - SPEC の canonical HDF5 product を読む。
- `drift/trajectory/integrator.py`
  - Python MVP の velocity Verlet trajectory integration。
- `drift/cli/run.py`
  - `field_snapshot.h5`, `charging_lut.h5`, `release_kernel.h5` から
    `dust_output.h5` を生成する最小実行経路。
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
- 共有ライブラリ更新:
  ```bash
  make
  ```
- Python smoke test:
  ```bash
  python -c "from drift import Particle, advance_uniform; print('ok')"
  ```

## 変更時のルール

1. `SPEC.md` にない公開 API を広げすぎない。
   - 仮実装は `docs/` に「暫定」と明記する。
   - 物理モデルの仮定は `docs/physics.md` と `SPEC.md` のどちらに属するか
     判断して残す。
2. Python と Fortran の I/F 整合を最優先する。
   - `wrapper.py` の `argtypes`, `restype`, dtype, 配列次元、呼び出し順を
     変える場合は、対応する `bind(c)` 側も同時に確認する。
3. forward シミュレーターとしての責務を保つ。
   - `vdist-solver-fortran` は backtrace/確率評価が中心だが、DRIFT は release
     から impact までを時間正方向に追う。
4. 詳細仕様でまだ固定されていない項目をハードコードしない。
   - ダスト放出分布、帯電モデル、表面衝突、出力形式は差し替え可能にする。
5. 外部ユーザー向け挙動を変更したら README と docs を更新する。

## 推奨チェック

- Fortran のみ:
  - `fpm test`
- Fortran または ABI の変更:
  - `$sync-wrapper-interface`
  - `fpm test`
  - `$build-lib`
  - Python smoke test
- ドキュメントや agent harness の変更:
  - `$improve-agent-harness`
