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
`[output] raw_csv = true` の debug 実行では CSV/text も追加で出ます。

## 座標・shape の約束

grid dataset は Fortran 内部では `(size_bin, z, y, x)` の順に書き込みますが、
`h5py` などから読む時は `(x, y, z, size_bin)` として見えます。時系列 record は
`/records/record_######/` 配下に同じ shape で逐次保存されます。
combined `dust_output.h5` では `/grid/x`, `/grid/y`, `/grid/z` に dust output grid の
cell center 座標を保存します。`[output] grid_shape` で field grid より粗くした場合、
可視化はこの dust output grid 座標を使います。

## `/particles`

`/particles` は粒子ごとの metadata です。粒子軌道は重いため、既定では空です。
`[output] particle_records = N` を指定した場合だけ、出力対象粒子が入ります。

| dataset | shape | 単位 | 内容 |
|---|---:|---|---|
| `particle_id` | `(particle)` | 1 | rank 内で一意化された粒子 id。 |
| `weight` | `(particle)` | 1/s | superparticle source weight。 |
| `size` | `(particle)` | m | dust radius。 |
| `mass` | `(particle)` | kg | dust mass。 |
| `source_face` | `(particle)` | 1 | release source id。 |
| `source_area` | `(particle)` | m^2 | release source が代表する面積。 |
| `source_time` | `(particle)` | s | 注入時刻。 |
| `status` | `(particle)` | 1 | `active`, `escaped`, `stuck`, `failed` など。 |

## `/trajectory`

`/trajectory` は optional な粒子軌道 record です。通常の解析では grid output を
使い、粒子軌道は詳細確認時だけ有効化します。

| dataset | shape | 単位 | 内容 |
|---|---:|---|---|
| `record_count` | `(particle)` | 1 | 各粒子の有効 record 数。 |
| `t` | `(particle, record)` | s | record 時刻。 |
| `x`, `y`, `z` | `(particle, record)` | m | 粒子位置。 |
| `vx`, `vy`, `vz` | `(particle, record)` | m/s | 記録位置 `x_n` から次 step へ進む `v_{n+1/2}`。 |
| `Q` | `(particle, record)` | C | 粒子電荷。 |
| `psi` | `(particle, record)` | V | 球近似の粒子表面電位。 |
| `cell_id` | `(particle, record)` | 1 | dust grid cell id。domain 外または grid 無効時は `-1`。 |

`particle_records = N` は最大 record 数です。全 step 保存ではなく、`0`, `max_steps`,
および等間隔 step から最大 `N` record に間引きます。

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
| `total_impact_rate` | 1/s | surface/domain へ impact した dust weight rate。 |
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

## Debug CSV/text

`[output] raw_csv = true` では、Fortran runner が次の補助出力も作ります。

| file | 内容 |
|---|---|
| `dust_trajectories.csv` | particle snapshot。debug 用。 |
| `dust_flux.csv` | final grid density/flux。 |
| `generated_dust.csv` | source face/size bin ごとの生成量。`source_area` を denominator とする flux も含む。 |
| `accumulation_map.csv` | surface または domain boundary ごとの蓄積量。 |
| `drift_diagnostics.txt` | human-readable diagnostics。 |

解析・可視化では HDF5 product を優先してください。
