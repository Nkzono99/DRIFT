# DRIFT

> Dust Release, Impact, and Flight Tracker
>
> Lang: **日本語** | [English](README.en.md)

DRIFT は、帯電ダスト粒子の放出、飛翔、衝突を forward に追跡するための
テスト粒子シミュレーターです。現在の仕様ドラフトは [SPEC.md](SPEC.md) に
置き、`vdist-solver-fortran` と同じく Fortran コアを Python から呼び出す
構成の初期骨格を置いています。

## 現在の範囲

- Fortran core: 一様電磁場中の荷電粒子を 1 step 前進させる最小 API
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
  - `drift build-release-kernel`, `drift run`, `drift validate`
- docs / schemas / configs / AGENTS.md / `.agents/skills`: 仕様追加時の開発ガイド

## 必要環境

- `gfortran`
- `make`
- `fpm`
- Python 3.9 以上

## クイックスタート

```bash
fpm test
make
python -c "from drift import Particle, advance_uniform; print('ok')"
python -m drift.cli validate --case uniform_field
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
| [仕様ドラフト](SPEC.md) | DRIFT の目的、入出力、物理モデル、CLI、検証項目 |
| [入力仕様](docs/inputs.md) | 後で固める設定ファイルとデータ入力の置き場 |
| [物理モデル](docs/physics.md) | テスト粒子法、帯電、境界、衝突モデルの設計メモ |
| [アーキテクチャ](docs/architecture.md) | Fortran / Python レイアウトと拡張ポイント |
| [開発ガイド](docs/development.md) | ビルド、テスト、貢献手順 |

## ライセンス

未定です。公開・配布前に `LICENSE` と `pyproject.toml` のライセンス表記を
確定してください。
