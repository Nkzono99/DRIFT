# DRIFT

> Dust Release, Impact, and Flight Tracker
>
> Lang: **日本語** | [English](README.en.md)

DRIFT は、帯電ダスト粒子の放出、飛翔、衝突を forward に追跡するための
テスト粒子シミュレーターです。現在の仕様ドラフトは [SPEC.md](SPEC.md) に
置き、シミュレーター本体は Fortran、外部データ準備・可視化・管理は Python
に寄せる構成の初期骨格を置いています。

## 現在の範囲

- Fortran core: 一様電磁場中の荷電粒子を 1 step 前進させる最小 API
- Fortran runner: `drift.toml` のサブセットを読み、ダストを連続注入して
  粒子並列ループで時間発展し、CSV 診断を出力する `drift_run`。
  Python が準備した field/launch table CSV から格子電場と release 条件も読める
- Python wrapper: `ctypes` で `libdrift.*` をロードする入口
- fpm / Makefile / setuptools: Fortran テスト、共有ライブラリ、sdist の骨格
- Python MVP:
  - `field_snapshot.h5`, `charging_lut.h5`, `release_kernel.h5` の読み書き
  - release kernel sampling
  - 定常帯電 `Q_eq(x)`、`tau_Q` relaxation、`Q E + m g` による trajectory integration
  - triangle surface collision と stick model
  - `dust_output.h5` または SPEC 名の分割 HDF5 への trajectory / flux /
    accumulation / diagnostics 出力
  - `beach_charge_history.h5` の読み込みと target 総電荷計算
  - MPIEMSES3D の `ex/ey/ez/phisp/rho/rhobkac*` と `plasma.toml` の
    finbound 互換境界から、EMSES grid 座標の `field_snapshot.h5` を作る
    `drift import-mpiemses`
  - prepare phase で MPIEMSES3D grid 用と BEACH surface 用の vdist current-phi
    LUT を分けて生成し、BEACH release kernel の charge gate へ接続
  - raycast 光電子設定による地形遮蔽・入射角つきの明示的電荷更新
  - Python trajectory での polarization / image force / ion drag / near-surface correction オプション
    と Fortran runner での polarization / image force / ion drag / near-surface correction
  - `drift build-release-kernel`, `drift build-field-table`,
    `drift build-surface-table`, `drift build-charging-table`,
    `drift build-launch-table`, `drift build-vdist-jobs`,
    `drift build-vdist-runlist`, `drift collect-vdist-currents`,
    `drift run-vdist-runlist`, `drift run`, `drift run-fortran`,
    `drift run-fortran-pipeline`, `drift convert-fortran-output`,
    `drift import-mpiemses`, `drift inspect-field`, `drift import-vdist-currents`,
    `drift inspect-charging-lut`, `drift inspect-release-kernel`, `drift inspect-beach`,
    `drift prepare`, `drift inspect-prepare`, `drift inspect-output`, `drift plot-surface`,
    `drift validate`
  - `Drift(path)` による combined/split HDF5 output と source scaling の Python 解析 accessor
  - `drift analyze --source-scale` による source strength 線形スケーリング CSV
- docs / schemas / configs / AGENTS.md / `.agents/skills`: 仕様追加時の開発ガイド

## 必要環境

- `gfortran`
- `make`
- `fpm`
- Python 3.11 以上

## クイックスタート

```bash
fpm test
fpm run drift_run -- configs/example_drift.toml
make
python -c "from drift import Particle, advance_uniform; print('ok')"
python -m drift.cli validate --case all
```

```python
from drift import Particle, advance_uniform

particle = Particle(position=[0.0, 0.0, 0.0], velocity=[0.0, 0.0, 0.0])
particle = advance_uniform(
    particle,
    charge=-1.0,
    mass=2.0,
    electric_field=[1.0, 0.0, 0.0],
    magnetic_field=[0.0, 0.0, 0.0],
    dt=0.1,
)
```

## ドキュメント

| ドキュメント | 概要 |
|---|---|
| [使用方法](docs/usage.md) | 現在の最小 API と将来の実行フロー |
| [実装状況](docs/implementation_status.md) | 実装済み、未実装、検証済みコマンドの一覧 |
| [仕様ドラフト](SPEC.md) | DRIFT の目的、入出力、物理モデル、CLI、検証項目 |
| [入力仕様](docs/inputs.md) | 後で固める設定ファイルとデータ入力の置き場 |
| [パラメータファイル仕様](docs/Parameters.md) | `drift.toml`、prepare、BEACH release kernel、bridge table のキー仕様 |
| [物理モデル](docs/physics.md) | テスト粒子法、帯電、境界、衝突モデルの設計メモ |
| [BEACH 付着モデル](docs/adhesion.md) | `_handoff/adh.md` に基づく付着力・付着仕事モデル |
| [アーキテクチャ](docs/architecture.md) | Fortran / Python レイアウトと拡張ポイント |
| [開発ガイド](docs/development.md) | ビルド、テスト、貢献手順 |

## ライセンス

未定です。公開・配布前に `LICENSE` と `pyproject.toml` のライセンス表記を
確定してください。
