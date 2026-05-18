# アーキテクチャ

DRIFT は `vdist-solver-fortran` と同様に、数値計算の主処理を Fortran に置き、
Python は入出力、ワークフロー、可視化、外部データ接続の薄い層にします。

## レイアウト

- `src/core/`: 粒子、場、積分器、シミュレータ状態など、外部形式に依存しない
  Fortran コア。
- `src/io/`: 将来の設定ファイル、場データ、軌道出力の読み書き。
- `src/api/`: Python や他言語から呼ぶ `bind(c)` API。
- `drift/`: Python パッケージ。`ctypes` ラッパ、Python 側データモデル、
  `io/charging/launch/trajectory/surface/accumulation/analysis/cli` の実装層。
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

[SPEC.md](../SPEC.md) の「主要モジュール構成」をそのまま Python package の
実装単位として作成しています。Fortran 側は、重い粒子前進・場補間・衝突
判定を `src/core/` に寄せ、HDF5 や TOML などの具体的なファイル形式は Python
側の `drift/io/` から段階的に接続する方針です。

## 現在の最小 API

最初の骨格では `drift_advance_uniform` だけを C ABI として公開します。これは
一様電磁場中で 1 粒子を 1 step 前進させる検証用 API です。仕様確定後は、
この関数を直接拡張するより、状態を持つ simulator API を追加して Python から
複数粒子を束で実行する設計に移行します。

Python 側では MVP として `FieldSnapshot`, `ChargingLUT`, `ReleaseKernel`,
`EquilibriumChargingModel`, `run_batch`, `write_dust_output` を実装しています。
`BeachChargeHistory` の読み込みと target 総電荷計算、格子 flux の簡易蓄積、
`tau_Q` を使う charge relaxation も入っています。BEACH の z-sweep、
Monte Carlo release kernel 生成、追加力は未実装です。
