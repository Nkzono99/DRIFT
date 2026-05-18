# アーキテクチャ

DRIFT は `vdist-solver-fortran` と同様に、数値計算の主処理を Fortran に置きます。
ただし本線では、`drift.toml` の読み込みから粒子発生、時間発展、raw 出力までを
Fortran が担当し、Python は prepare、外部シミュレーター出力の整形、HDF5 変換、
可視化、実行管理、解析補助の層にします。Python の trajectory MVP は検証・軽量
ワークフロー用に残しますが、本番のシミュレーション本体は Fortran runner 側へ
寄せます。

## レイアウト

- `src/core/`: 粒子、場、積分器、シミュレータ状態など、外部形式に依存しない
  Fortran コア。
- `src/io/`: `drift.toml`、場データ、軌道出力の読み書き。まずは設定読み込みの
  サブセットから実装し、HDF5 入出力をここへ寄せます。
- `src/api/`: Python や他言語から呼ぶ `bind(c)` API。
- `drift/`: Python パッケージ。`ctypes` ラッパ、Python 側データモデル、
  MPIEMSES3D import、可視化・解析・実行管理、暫定 MVP 用 CLI の実装層。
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
Fortran 側に寄せます。`src/io/` が `drift.toml` と将来の HDF5 入出力を扱い、
`src/core/` が粒子発生、場補間、帯電、衝突判定、時間発展を担当する方針です。
Python 側の `drift/io/` は MPIEMSES3D など外部データを DRIFT 形式へ整形する
準備層として扱います。

## 現在の最小 API

最初の骨格では `drift_advance_uniform` だけを C ABI として公開します。これは
一様電磁場中で 1 粒子を 1 step 前進させる検証用 API です。仕様確定後は、
この関数を直接拡張するより、状態を持つ simulator API を追加して Python から
複数粒子を束で実行する設計に移行します。

Fortran 側では `drift_run` が `drift.toml` のサブセットを読み、一様場中で
ダストを連続注入し、粒子並列の時間発展を行い、CSV 診断を書けます。これは
MPI + OpenMP 版へ拡張するための最小ランナーです。OpenMP 粒子ループと、
MPI launcher の rank/world 環境変数を使ったrank別粒子分割・rank別CSV出力に
対応しています。rank別CSVは `drift convert-fortran-output` でHDF5へ集約できます。
現時点では格子場 HDF5 の Fortran 直接読み込みとHDF5出力は未実装です。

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

Python 側では MVP として `FieldSnapshot`, `ChargingLUT`, `ReleaseKernel`,
`EquilibriumChargingModel`, `run_batch`, `write_dust_output` を実装しています。
`BeachChargeHistory` の読み込みと target 総電荷計算、格子 flux の簡易蓄積、
`tau_Q` を使う charge relaxation も入っています。BEACH の z-sweep と
Monte Carlo release kernel 生成も Python 後処理として実装済みです。
追加力は Python 側で polarization force、局所平面近似の image force、
一様背景イオン流による暫定 ion drag、surface charge density を局所平面とみなす
near-surface correction を初期実装済みです。Fortran runner も polarization、
image force、一様 ion drag、near-surface correction まで対応しています。
