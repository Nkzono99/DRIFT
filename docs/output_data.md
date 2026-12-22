# 出力データ

この文書は `drift-sim` が生成する dust simulation output の内容を
説明します。schema の機械可読メモは [SCHEMA.md](SCHEMA.md) と
[schemas/dust_output.schema.yaml](../schemas/dust_output.schema.yaml) を参照してください。

## 出力ファイル

標準は combined HDF5 です。

```text
run/raw/dust_output.h5
```

`drift-sim` は `[output] hdf5` を省略した場合、
`[output] directory/dust_output.h5` を直接書きます。

## 座標・shape の約束

`equilibrium` 帯電で粒径を `uniform` または `log_uniform` からサンプリングする場合、
電荷密度と電荷フラックスには各粒子の電荷を加算します。

grid dataset は Fortran 内部では `(size_bin, z, y, x)` の順に書き込みますが、
`h5py` などから読む時は `(x, y, z, size_bin)` として見えます。時系列 record は
`/records/record_######/` 配下に同じ shape で逐次保存されます。
combined `dust_output.h5` では `/grid/x`, `/grid/y`, `/grid/z` に dust output grid の
cell center 座標を保存します。`[output] grid_shape` で field grid より粗くした場合、
可視化はこの dust output grid 座標を使います。

## `/particles`

`/particles` は runner が最後に保持している active 粒子 metadata です。
impact / escape / sticking した粒子は grid accumulator と diagnostics に集計し、
個別履歴としては保存しません。

| dataset | shape | 単位 | 内容 |
|---|---:|---|---|
| `particle_id` | `(particle)` | 1 | rank 内で一意化された粒子 id。 |
| `weight` | `(particle)` | 1/s | superparticle source weight。 |
| `size` | `(particle)` | m | dust radius。 |
| `mass` | `(particle)` | kg | dust mass。 |
| `source_face` | `(particle)` | 1 | release source id。 |
| `source_area` | `(particle)` | m^2 | release source が代表する面積。 |
| `source_time` | `(particle)` | s | 注入時刻。 |
| `status` | `(particle)` | 1 | 通常は `active`。 |

## `/dust_density`

3D grid 上の累積密度場です。`fields.field_snapshot` がある場合は MPIEMSES grid に
合わせます。`[output] grid_shape` を指定すると field domain 上でより粗い dust output grid
を使えます。field snapshot が無い場合も `[output] grid_shape` が蓄積 grid になります。

| dataset | shape | 単位 | 内容 |
|---|---:|---|---|
| `n_d` | `(x, y, z, size_bin)` | 1/m3 | dust number density 相当の累積量。 |
| `rho_q` | `(x, y, z, size_bin)` | C/m3 | dust charge density。 |
| `solid_volume_fraction` | `(x, y, z, size_bin)` | 1 | dust solid volume fraction。 |

## `/dust_flux`, `/dust_charge_flux`, `/dust_volume_flux`

3D grid 上の flux 場です。各 step 線分を grid spacing に応じて分割し、各 subsegment の
midpoint から 1 次 CIC で周辺 cell へ配分します。各寄与は subsegment 変位を cell volume
で割った累積量です。

| group/dataset | shape | 単位 | 内容 |
|---|---:|---|---|
| `/dust_flux/Gamma_x`, `Gamma_y`, `Gamma_z` | `(x, y, z, size_bin)` | 1/(m2 s) | dust number flux。 |
| `/dust_charge_flux/Jx`, `Jy`, `Jz` | `(x, y, z, size_bin)` | C/(m2 s) | dust charge current / charge flux。 |
| `/dust_volume_flux/Vx`, `Vy`, `Vz` | `(x, y, z, size_bin)` | m/s | dust solid volume flux。 |

## `/grid_accumulation`

grid 上の release と impact/sticking の累積量です。`fields.field_snapshot`
に finbound primitives がある場合、衝突判定は finbound primitive を使い、
蓄積は粒子位置から dust output grid へ 1 次 CIC で入れます。

| dataset | shape | 単位 | 内容 |
|---|---:|---|---|
| `generated_count` | `(x, y, z, size_bin)` | 1/s | release count rate。 |
| `generated_charge` | `(x, y, z, size_bin)` | C/s | release dust charge rate。 |
| `generated_volume` | `(x, y, z, size_bin)` | m3/s | release solid volume rate。 |
| `impact_count` | `(x, y, z, size_bin)` | 1/s | impact/sticking count rate。 |
| `impact_charge` | `(x, y, z, size_bin)` | C/s | impact/sticking dust charge rate。 |
| `impact_volume` | `(x, y, z, size_bin)` | m3/s | impact/sticking solid volume rate。 |
| `impact_speed_moment` | `(x, y, z, size_bin)` | m/s2 | `sum(weight * speed)` の impact speed moment。平均 speed はこの値を `impact_count` で割って評価します。 |

## `/records`

`[time] output_interval` ごとの時系列 record です。各 record は書いた直後に HDF5 flush
されるため、途中終了しても flush 済み record は読めます。

| path | shape | 内容 |
|---|---:|---|
| `/records/record_######/step` | `(1)` | record の simulation step。 |
| `/records/record_######/dust_density/n_d` など | `(x, y, z, size_bin)` | grid density の累積時系列。 |
| `/records/record_######/dust_flux/Gamma_x` など | `(x, y, z, size_bin)` | grid flux の累積時系列。 |
| `/records/record_######/dust_charge_flux/Jx` など | `(x, y, z, size_bin)` | charge flux の累積時系列。 |
| `/records/record_######/dust_volume_flux/Vx` など | `(x, y, z, size_bin)` | volume flux の累積時系列。 |
| `/records/record_######/grid_accumulation/impact_count` など | `(x, y, z, size_bin)` | grid release/impact 蓄積の累積時系列。 |

MPI-HDF5 実行では spatial rank-local slab を shared `dust_output.h5` の
global grid hyperslab へ flush します。

## `/diagnostics`

run 全体の summary です。

| dataset | 単位 | 内容 |
|---|---|---|
| `total_emission_rate` | 1/s | 生成された dust weight の合計 rate。 |
| `total_impact_rate` | 1/s | 表面または固着境界に衝突した全粒子の重み。集計格子の外の衝突も含む。`grid_accumulation/impact_count` は格子内の分を数え、境界上の衝突は端のセルに配分する。 |
| `total_escape_rate` | 1/s | 非周期境界から escape した dust weight rate。 |
| `active_rate` | 1/s | 最終 step で active な dust weight rate。 |
| `particle_conservation_error` | 1/s | emission - impact - escape - active。 |
| `mean_flight_time` | s | weight 平均 flight time。 |
| `mean_flight_distance` | m | weight 平均 flight distance。 |
| `mean_charge` | C | weight 平均 charge。 |
| `mean_velocity` | m/s | weight 平均 speed。 |
| `escape_boundary_name` | 1 | `x_min`, `x_max`, `y_min`, `y_max`, `z_min`, `z_max`, `unknown`。 |
| `escape_boundary_count` | 1/s | escape boundary ごとの count rate。 |
| `escape_boundary_charge` | C/s | escape boundary ごとの charge rate。 |

## Text Diagnostics

Fortran runner は combined HDF5 に加えて `drift_diagnostics.txt` を出します。
粒子軌道、grid flux、生成量は canonical HDF5 product から読みます。

MPI/OhHelp 実行では rank-local diagnostics に OhHelp capacity、final `pbase/sdid`、
peak particle count、refresh count に加えて、region weight、region 別 advance 秒数/粒子数、
runner phase 別 runtime seconds を出します。advance 計測は MPI runtime 中は `MPI_Wtime`、
それ以外は `system_clock` を使います。

解析・可視化では HDF5 product を優先してください。
