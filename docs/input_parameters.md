# 入力パラメータファイル

この文書は、DRIFT simulation root で管理する入力 TOML の使い分けを説明します。
キーごとの詳細な型・既定値は [Parameters.md](Parameters.md) を参照してください。

## ファイルの役割

| ファイル | 主な読み手 | 役割 |
|---|---|---|
| `drift.toml` | `drift scaffold`, `drift-sim` | ケース全体の標準設定。prepare 用設定と dust simulation 用設定を同じ root で管理する。 |
| `release_kernel.toml` | `drift build-release-kernels`, `drift build-kernels` | BEACH charge history などから `release_kernels.h5` を作る後処理設定。 |
| `inputs/plasma.toml` | import / scaffold | MPIEMSES3D の geometry、周期境界、finbound、surface 情報の入力。DRIFT 側で直接編集する対象ではない。 |

`drift-sim drift.toml` は Fortran runner を直接起動する入口です。Python CLI の
`drift` と名前が衝突するため、シミュレーション実行ファイル名は `drift-sim` です。

## `drift.toml` の層

`drift.toml` には、prepare phase と dust simulation phase の両方の設定を書けます。
`drift-sim` が読むのは dust simulation に必要な section だけです。

| 層 | section | 説明 |
|---|---|---|
| 実行制御 | `[run]`, `[time]`, `[parallel]` | 粒子数 fallback、乱数 seed、時間刻み、出力間隔、OpenMP/MPI 分割。 |
| 場・形状 | `[fields]`, `[mpiemses]`, `[domain]`, `[collision]` | field snapshot、plasma.toml、周期軸、finbound、surface mesh、escape domain。 |
| ダスト物性 | `[dust]` | 半径 bin、半径 sampling、密度、質量、初期電荷。 |
| 帯電・力 | `[charging]`, `[photoemission]`, `[forces]`, `[ion_drag]`, `[near_surface]` | LUT 帯電、raycast photoemission、重力、電磁力、polarization、image force、ion drag。 |
| source | `[source]`, `[release]` | 連続注入、release kernel、launch table。 |
| prepare | `[vdist]`, `[vdist_velocity_range]`, `[beach_cases]` | vdist grid/surface job、速度範囲 hint、BEACH representative case。 |
| 出力 | `[output]` | HDF5 出力先、split/combined layout、debug CSV、粒子軌道 record 数。 |

## `drift-sim` が直接読む主なキー

最小の直接実行例:

```toml
[time]
dt = 1.0e-4
max_steps = 1000
output_interval = 100

[fields]
field_snapshot = "inputs/field_snapshot.h5"

[dust]
density = 3000.0
size_bins = [1.0e-6, 3.0e-6, 10.0e-6]

[source]
release_kernels = "inputs/release_kernels.h5"
flux = 1.0
macro_particles_per_step = 10

[charging]
mode = "equilibrium"
charging_lut = "inputs/charging_lut.h5"

[output]
directory = "run/raw"
particle_records = 0
```

HDF5 有効ビルドでは、`field_snapshot.h5`, `charging_lut.h5`,
`release_kernels.h5` を Fortran 側で直接読みます。CSV bridge を明示した場合は
`field_table`, `charging_table`, `launch_table`, `surface_table`,
`finbound_table` が優先されます。

## Prepare 用の `drift.toml`

`drift scaffold` は DRIFT root の標準配置と `drift.toml` を使って、次を生成します。

| section | 生成物 | 説明 |
|---|---|---|
| `[fields]`, `[mpiemses]` | `inputs/field_snapshot.h5`, `prepare/bridge/field_table.csv`, `finbound_table.csv`, `surface_table.csv` | MPIEMSES3D output と `plasma.toml` から場・衝突・surface 情報を準備する。 |
| `[vdist]` | `prepare/vdist/grid/work/job_*/input.json`, `job.sh` | dust simulation が読む grid charging LUT 用の vdist job。 |
| `[vdist]` | `prepare/vdist/surface/work/job_*/input.json`, `job.sh` | BEACH release gate 用の surface charging LUT 用 job。 |
| `[beach_cases]` | `prepare/release_kernels/beach_case_plan.csv`, `release_kernel_assignment.csv`, `work/case_*/input.json` | BEACH を実行する代表 face と、非代表 face への割当。 |

`prepare/vdist/grid/charging_lut.h5` は dust simulation の `[charging] charging_lut`
として使います。`prepare/vdist/surface/surface_charging_lut.h5` は
BEACH 由来の `release_kernels.h5` を作る時の release gate 用です。

## 単位系

DRIFT の canonical product と `drift-sim` 入力は SI 単位です。MPIEMSES3D の HDF5
出力は EMSES 正規化単位なので、`drift import-mpiemses` と `drift prepare` は
`inputs/plasma.toml` の `[meta.unit_conversion] dx/to_c` から変換係数を作り、
`field_snapshot.h5`、surface/finbound geometry、charge density を SI へ変換します。

vdist 連携では、EMSES simulation directory を vdist に直接渡すのではなく、
canonical SI の `field_snapshot.h5` から `prepare/vdist/*/jobs.csv` と
`work/job_*/input.json` を生成します。vdist-solver-fortran を EMSES 単位で動かす場合は
`[vdist] input_unit_system = "emses"` を指定します。標準 workflow は `plasma.toml` が
ある場合、vdist 入力を EMSES 単位に変換します。`psi_grid` は `drift.toml` では SI
電位で書き、job JSON へ出す時に EMSES 電位へ変換されます。

vdist 出力を EMSES 単位で実行した場合は、`[vdist] output_unit_system = "emses"` または
CLI の `--vdist-output-units emses` を使い、`charging_lut.h5` 取り込み時に `psi`,
`j_e`, `j_i`, `tau_Q`, `psi_eq` を SI へ戻します。標準 workflow は `plasma.toml` がある場合、
vdist 出力を EMSES 単位として扱います。

## `release_kernel.toml`

`release_kernel.toml` は `release_kernels.h5` を作るための設定です。
`drift-sim` はこの TOML を直接読みません。`drift-sim` が読むのは生成後の
`release_kernels.h5` です。

| section | 説明 |
|---|---|
| `[beach_postprocess]` | BEACH target object、charge history snapshot の選び方、静電仕事 z-sweep の設定。 |
| `[dust]` | release kernel に持たせる dust size bin と半径 sampling。 |
| `[source]` | `J_emit` の基準値と charging LUT gate。 |
| `[launch]` | launch speed、charge、direction distribution。 |
| `[adhesion]` | van der Waals 付着仕事と pull-off force のモデル parameter。 |
| `[peeling]`, `[energy_partition]`, `[overcharge]` | Monte Carlo 用の release uncertainty parameter。 |
| `[monte_carlo]` | sample 数と seed。 |

`release_kernels.h5` は `/release` に face/size ごとの source rate、
`/representatives` に代表 BEACH case の launch speed/charge kernel、
`/assignment` に各 face から代表 case への `rank`, `weight`, `distance` を持ちます。
Fortran runner は injection ごとに face/size を rate で選び、assignment weight に
従って代表 kernel を選ぶ mixture sampling を行います。

標準例は [configs/example_release_kernel.toml](../configs/example_release_kernel.toml) です。

## 出力に関係する入力

| key | 推奨値 | 意味 |
|---|---:|---|
| `[time] output_interval` | case 依存 | dust grid と surface mesh の時系列 record 間隔。 |
| `[output] particle_records` | `0` | 粒子軌道 record の最大数。通常は重いので無効。必要な解析時だけ正の値にする。 |
| `[output] raw_csv` | `false` | HDF5 を主出力にする。CSV は debug / HDF5 無効 build の fallback。 |
| `[output] hdf5` | 省略可 | 省略時は `[output] directory/dust_output.h5`。 |

`particle_records = N` は全 step を保存する指定ではなく、`max_steps` の範囲から最大
`N` 個の record へ間引きます。grid/surface の record は粒子軌道とは独立して
`output_interval` ごとに出ます。
