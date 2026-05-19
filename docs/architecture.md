# アーキテクチャ

DRIFT は `vdist-solver-fortran` と同様に、数値計算の主処理を Fortran に置きます。
`drift.toml` の読み込みから粒子発生、時間発展、raw 出力までを Fortran が担当し、
Python は prepare、外部シミュレーター出力の整形、HDF5 変換、可視化、実行管理、
解析補助の層にします。`drift run` も Fortran pipeline を呼び、Python 側には
シミュレーション backend を置きません。

## レイアウト

- `src/core/`: 粒子、場、積分器、シミュレータ状態など、外部形式に依存しない
  Fortran コア。
- `src/io/`: `drift.toml`、場データ、軌道出力の読み書き。HDF5 有効ビルドでは
  `field_snapshot.h5` の格子電場もここで読みます。
- `drift/`: Python パッケージ。canonical HDF5 データモデル、
  MPIEMSES3D import、CSV/HDF5 bridge、prepare workflow、可視化・解析・実行管理の実装層。
  - `drift/io/`: canonical HDF5 product と schema/metadata 周辺。
  - `drift/bridge/fortran/`: Fortran runner 用 CSV bridge、raw 出力変換、pipeline。
  - `drift/prepare/`: vdist/BEACH/release kernel 生成など prepare phase の workflow。
  - `drift/cli/`: argparse と command dispatch。
- `schemas/`: canonical HDF5 product の機械可読 schema 置き場。
- `configs/`: `drift.toml` と `release_kernel.toml` の例。
- `test/`: `fpm test` で自動検出される Fortran テスト。
- `.agents/skills/`: 反復手順を分離したエージェント用スキル。

## 拡張ポイント

- ダスト放出モデル: 初期位置、初期速度、サイズ分布、放出時刻を生成する層。
- 帯電モデル: 一定電荷、電流バランス、場・プラズマ依存の動的帯電。
- 外部場接続: 一様場、格子場、EMSES などのシミュレーション出力。
- 境界・衝突: 物体表面、計算領域境界、付着・反射・再放出。
- 出力: 粒子軌道、衝突ログ、統計量、再スタートデータ。

## SPEC.md との対応

[SPEC.md](../SPEC.md) の「主要モジュール構成」は維持しますが、実行責務は
Fortran 側に寄せます。`src/io/` が `drift.toml` と HDF5 入出力を扱い、
`src/core/` が粒子発生、場補間、帯電、衝突判定、時間発展を担当する方針です。
Python 側の `drift/io/` は canonical product、`drift/bridge/fortran/` は Fortran
runner との format 変換、`drift/prepare/` は MPIEMSES3D/vdist/BEACH など外部連携の
workflow として扱います。

## 現在の実行 API

本線の実行 API は `drift_run` と `drift run` / `drift run-fortran-pipeline` です。
Python から Fortran の 1 step C ABI を直接呼ぶ wrapper は置かず、Python は
canonical HDF5 product、CSV bridge、raw 出力変換、解析を担当します。

Fortran 側では `drift_run` が `drift.toml` のサブセットを読み、一様場または
格子電場中でダストを連続注入し、粒子並列の時間発展を行い、CSV 診断を書けます。これは
MPI + OpenMP 版へ拡張するための最小ランナーです。OpenMP 粒子ループと、
MPI launcher の rank/world 環境変数を使ったrank別粒子分割・rank別CSV出力に
対応しています。rank別CSVは `drift convert-fortran-output` でHDF5へ集約できます。
HDF5 有効ビルドでは `fields.field_snapshot` から `/grid/x,y,z,Ex,Ey,Ez` を直接読めます。
HDF5 出力 product は引き続き Python 変換で作ります。

Fortran runner は `src/core/drift_simulator.f90` を公開 façade とし、内部責務を
次のモジュールへ分けています。

- `drift_simulation_types`: runner 内部型。
- `drift_parallel_runtime`: rank/world size と rank 別出力 directory。
- `drift_runtime_tables`: Python prepare が生成する CSV bridge の読み込み。
- `drift_simulation_source`: 粒子注入、粒径 sampling、質量計算。
- `drift_simulation_particles`: active 粒子ループ。
- `drift_simulation_fields`: 格子電場補間と charging table lookup。
- `drift_simulation_forces`: Lorentz、重力、polarization、image、ion drag、near-surface、photoemission。
- `drift_simulation_geometry`: surface/domain 幾何、周期境界、交差判定。
- `drift_simulation_accumulators`: flux、生成量、衝突量、統計量。
- `drift_simulation_output`: CSV/text raw 出力。

Python 側では `FieldSnapshot`, `ChargingLUT`, `ReleaseKernel`,
`BeachChargeHistory`、bridge table 生成、Fortran raw 出力の HDF5 変換、
解析 accessor を実装しています。BEACH の z-sweep と Monte Carlo release kernel
生成も Python 後処理として実装済みです。時間発展、帯電更新、追加力、衝突判定は
Fortran runner 側に一本化しています。
