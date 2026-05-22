# アーキテクチャ

DRIFT は `vdist-solver-fortran` と同様に、数値計算の主処理を Fortran に置きます。
`drift.toml` の読み込みから粒子発生、時間発展、raw/HDF5 出力までを Fortran が担当し、
Python は prepare、外部シミュレーター出力の整形、可視化、実行管理、
解析補助の層にします。ダスト飛翔シミュレーションは `drift-sim` が直接実行し、
Python 側にはシミュレーション backend を置きません。

## レイアウト

- `src/`: Fortran runner。MPIEMSES3D と同じく、低レベル型、実行 driver、
  物理モデル、I/O、MPI runtime を directory で分けます。
  - `src/core/common/`: kind、定数など全層で使う最小共通 module。
  - `src/core/types/`: particle、field、runner state などの型定義。
  - `src/core/utils/`: 積分器など小さな再利用可能 numerical utility。
  - `src/main/config/`: `drift.toml` parser と runner config。
  - `src/main/driver/`: `run_configured_simulation` を持つ top-level driver。
  - `src/physics/fields/`: 格子電場補間、charging LUT lookup。
  - `src/physics/forces/`: Lorentz、重力、polarization、image、ion drag、near-surface、photoemission。
  - `src/physics/particles/`: 粒子注入、active 粒子 loop、history、flux/accumulation。
  - `src/physics/collision/`: finbound、surface geometry、衝突判定 helper。
  - `src/io/hdf5/`: canonical HDF5 product の読み書き。
  - `src/io/diagnostics/`: human-readable text diagnostics。
  - `src/mpi/runtime/`: MPI startup、spatial ownership、output policy。
  - `src/mpi/ohhelp/`: OhHelp 領域分割 wrapper。
  - `src/mpi/domain/`: 静的 Cartesian 空間分割 helper。設計方針は
    [parallelization.md](parallelization.md) に置きます。
- `drift/`: Python パッケージ。canonical HDF5 データモデル、
  MPIEMSES3D import、prepare workflow、可視化・解析の実装層。
  - `drift/io/`: canonical HDF5 product と schema/metadata 周辺。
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
Fortran 側に寄せます。`src/main/` が runner の設定と orchestration、
`src/physics/` が粒子発生、場補間、帯電、衝突判定、時間発展、
`src/io/` が HDF5/text の境界、`src/mpi/` が rank/runtime 方針を担当します。
Python 側の `drift/io/` は canonical product、`drift/prepare/` は
MPIEMSES3D/vdist/BEACH など外部連携の workflow として扱います。

## 現在の実行 API

本線の実行 API は Fortran executable の `drift-sim` です。
Python から Fortran の 1 step C ABI を直接呼ぶ wrapper は置かず、Python は
canonical HDF5 product、解析を担当します。

Fortran 側では `drift-sim` が `drift.toml` のサブセットを読み、canonical
`fields.field_snapshot` の格子電場中でダストを連続注入し、粒子並列の時間発展を行い、
combined HDF5 と text diagnostics を書けます。configured runner は MPI/OhHelp-only です。
`parallel.nodes` の product は MPI world size と一致させます。OpenMP 粒子ループ、
OhHelp MPI 空間分割、MPI runtime startup、MPI-HDF5 shared output に対応しています。
MPI-HDF5 が使えない場合は rank 別 HDF5 出力を使います。combined HDF5 が標準出力です。
HDF5 は常時有効で、`fields.field_snapshot`、`source.release_kernels`、
`charging.charging_lut` を直接読み、combined `dust_output.h5` を直接書けます。
大規模実行では OhHelp による MPI 空間領域分割と rank-local HDF5 hyperslab output を
使います。field input は HDF5 hyperslab read、charging input は HDF5 batched row-block local read で
rank-local 化しています。OhHelp secondary region の field/charging refresh は runtime 本線では
filesystem reload ではなく OhHelp broadcast 経路を使います。

Fortran runner は `src/main/driver/drift_simulator.f90` を公開 façade とし、内部責務を
次のモジュールへ分けています。

- `drift_simulation_types` (`src/core/types/`): runner 内部型。
- `drift_parallel_runtime` (`src/mpi/runtime/`): rank/world size と rank 別出力 directory。
- `drift_hdf5_io` (`src/io/hdf5/`): canonical HDF5 product の直接読み書き façade。
  field、geometry、table、flux の reader/writer は同 directory の小 module へ分離する。
- `drift_finbound_collision` (`src/physics/collision/`): HDF5 由来 finbound primitives と `finbound%check_collision`。
- `drift_simulation_source` (`src/physics/particles/`): 粒子注入、粒径 sampling、質量計算。
- `drift_simulation_particles` (`src/physics/particles/`): active 粒子ループ。
- `drift_simulation_fields` (`src/physics/fields/`): 格子電場補間と charging LUT lookup。
- `drift_simulation_forces` (`src/physics/forces/`): Lorentz、重力、polarization、image、ion drag、near-surface、photoemission。
- `drift_simulation_geometry` (`src/physics/collision/`): surface/domain 幾何、周期境界、交差判定。
- `drift_simulation_accumulators` (`src/physics/particles/`): flux、生成量、衝突量、統計量。
- `drift_simulation_output` (`src/io/diagnostics/`): human-readable text diagnostics。

Python 側では `FieldSnapshot`, `ChargingLUT`, `ReleaseKernels`,
`BeachChargeHistory`、canonical HDF5 product の検証と
解析 accessor を実装しています。BEACH の z-sweep と Monte Carlo release kernel
生成も Python 後処理として実装済みです。時間発展、帯電更新、追加力、衝突判定は
Fortran runner 側に一本化しています。
