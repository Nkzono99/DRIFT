# DRIFT

> Dust Release, Impact, and Flight Tracker
>
> Lang: **日本語** | [English](README.en.md)

DRIFT は、帯電ダスト粒子の放出、飛翔、衝突を forward に追跡するための
テスト粒子シミュレーターです。仕様ドラフトは [SPEC.md](SPEC.md) にあります。
シミュレーター本体 `drift-sim` は Fortran、外部データの準備・実行管理・解析・
可視化は Python CLI `drift` が担当します。

## 現在の範囲

- **Fortran runner `drift-sim`**: `drift.toml` を読み、ダストを連続注入して時間発展し、
  combined `dust_output.h5` と text diagnostics を出力します。MPI/OhHelp 空間分割で動き、
  `field_snapshot.h5`, `charging_lut.h5`, `release_kernels.h5` を直接読みます。
- **帯電**: LUT の平衡電位を使う `equilibrium` に加え、LUT の電流を陰解法で積分する
  過渡モデル `current_balance` と、離散的な `stochastic` 帯電に対応します。
  粒径区間内で半径をサンプリングする場合も、各粒子の電荷を出力格子に集計します。
  `[charging]` の `mode = "relaxation"` では、`relaxation_time_s`（秒）を指定して飛行中の帯電の遅れを調べられます。
- **力・衝突**: Lorentz 力、重力、polarization、image force、ion drag、near-surface 補正、
  finbound による境界衝突。周期境界を越えた後の軌道も衝突判定します。
- **Python workflow `drift`**: 場・帯電・放出の作り方を `[pipeline]` で宣言し、
  `drift prepare` が必要な処理と外部ジョブを自動で組み立てます。
  - 場: 一様場、または MPIEMSES3D 出力からの `field_snapshot.h5` 取り込み
  - 帯電 LUT: 固定電荷、解析的な Maxwell OML (`oml_maxwell`)、
    vdist-solver-fortran による局所速度分布からの OML 電流 (`vdist`)
  - 放出カーネル: Maxwell / lognormal などの数値モデル (`model`)、または BEACH 由来 (`beach`)
    surface charging LUT を使う放出判定では、LUT の行を surface face ID で参照します。
  - 放出モデルのパラメータスイープ (`drift sweep`)、解析・可視化 (`drift analyze`, `Drift(path)`)

## 必要環境

- `gfortran`
- `make`
- `fpm`
- Python 3.11 以上
- 帯電に vdist を使う場合: `pip install -e ".[vdist]"`
  (vdist-solver-fortran 1.8 以上) と、計算ノード用の `vdsolverf-batch`

camphor/gardenia では `make build` / `make test` が `hdf5/1.12.2_intel-2023.2-impi`
を読み、Fortran HDF5 I/O を自動有効化します。

衝突判定には finbound v0.7.1 を使い、`fpm.toml` でコミットを固定しています。
有限円柱・双曲面・短い線分と球の交差判定、および境界の優先順位の修正を含みます。

## クイックスタート

```bash
python -m pip install -e .
drift init case --level 1 --emses-dir /path/to/emses
cd case
drift prepare
drift run            # [jobs.sim] の設定で drift-sim を投入。直接なら drift-sim drift.toml
drift analyze --input output/dust_output.h5 --output analysis/
```

`--emses-dir` には runops の run ディレクトリも指定できます。DRIFT は
`input/plasma.toml` と `work/latest/` の保存場を見つけます。
`drift init --level` で計算の段階を選びます。各 level の `drift.toml` の違いは
`[pipeline]` の数行だけです。

| level | 場 | 帯電 | 放出 | 外部計算 |
|---|---|---|---|---|
| 0 | 一様場 | 固定 | 数値モデル | なし |
| 1 | MPIEMSES3D | 解析 OML | 数値モデル | EMSES のみ |
| 2 | MPIEMSES3D | vdist | 数値モデル | EMSES + vdist |
| 3 | MPIEMSES3D | vdist | BEACH | EMSES + vdist + BEACH |

局所的な放出域からダストがどこへ戻るかを調べるには、level 0–2 の
`release_kernel.toml` で `rate_model = "gaussian_xy"` を選び、中心と幅を m で与えます。
月重力下の平面で放出分布と再着地分布を比較する例を[使用方法](docs/usage.md#局所放出から再着地分布を求める)に示します。

外部計算が必要な level 2 と 3 では、`drift prepare` のあとに `drift submit` で
ジョブを投入し、完了後に `drift build`（または再度 `drift prepare`）で product を作ります。
状態と次に打つコマンドは `drift status` で確認できます。個別の低レベル処理は
`drift tool <name>` にまとめています。

開発者向けの確認は次のとおりです。

```bash
fpm test
python -m unittest discover -s tests
python -m drift.cli validate --case all
```

## runops で実行する

[runops](https://github.com/Nkzono99/runops) 2.13 以上の project では、`runops.adapters`
entry point から DRIFT の adapter（`drift/runops_adapter.py`）が見つかります。1 run は
`drift-sim input/drift.toml` の 1 回の実行です。product は DRIFT の workspace で
`drift prepare` して作り、case の `drift.toml` から絶対 path で参照します。
`pip install` は drift-sim を build しないので、build した binary を指定します。

```toml
# runops.toml
[simulators.drift]
adapter = "drift"
package = "drift-simulator @ git+https://github.com/Nkzono99/DRIFT@v0.2.0"
resolver_mode = "local_executable"
executable = "/path/to/drift-sim"
```

runops 2.14 以上の `runo init drift` は、simulator の索引
（[runops-index](https://github.com/Nkzono99/runops-index)）からこの package と
`resolver_mode = "local_executable"`、`executable = "drift-sim"` を書きます。executable を build
した drift-sim の path に直します（drift-sim が `PATH` にあればそのままで動きます）。
`runo submit` は、executable が Python CLI の `drift` のとき（runops 2.13 の `runo init drift` が
書く値）と、`[parallel] nodes` の積が job の MPI rank 数と違うときに投入を拒否します。drift-sim は再開
できないため `runo new --continue` は使えません。手順と adapter の動作は
[docs/usage.md](docs/usage.md#runops-で実行する) にあります。

## ドキュメント

| ドキュメント | 概要 |
|---|---|
| [使用方法](docs/usage.md) | level 別の最短手順、submit / build、スイープ、解析 |
| [入力・パラメータ仕様](docs/inputs.md) | `drift.toml`、`release_kernel.toml`、canonical HDF5 入力のキー仕様 |
| [Pipeline 設計](docs/pipeline.md) | `[pipeline]` から導く処理の DAG、`state.json` と鮮度判定、ジョブ配置 |
| [帯電モデル](docs/charging_models.md) | 解析 OML、vdist 電流、過渡・確率的帯電 |
| [物理モデル](docs/physics.md) | テスト粒子法、境界、衝突、力、BEACH 付着モデル |
| [実装状況](docs/implementation_status.md) | 実装済み、未実装、検証済みコマンドの一覧 |
| [vdist 連携と prepare 整理の設計計画](docs/vdist_integration_plan.md) | 設計判断、フェーズ、未決事項 |
| [仕様ドラフト](SPEC.md) | DRIFT の目的、入出力、物理モデル、CLI、検証項目 |
| [アーキテクチャ](docs/architecture.md) | Fortran / Python レイアウトと拡張ポイント |
| [開発ガイド](docs/development.md) | ビルド、テスト、貢献手順 |

## ライセンス

DRIFT は [Apache License 2.0](LICENSE) で配布します。

必須の Fortran 依存 [ohhelp2](https://github.com/Nkzono99/ohhelp2)（`fpm` が取得）は
元の OhHelp に由来するコードを含み、その部分には非営利利用に限る OhHelp の条件が適用されます。
`drift-sim` のビルドや配布では、この条件も確認してください（ohhelp2 の `NOTICE.md`）。
