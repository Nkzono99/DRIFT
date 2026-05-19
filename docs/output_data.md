# 出力データ

この文書は `drift-sim` と Python pipeline が生成する dust simulation output の内容を
説明します。schema の機械可読メモは [SCHEMA.md](SCHEMA.md) と
[schemas/dust_output.schema.yaml](../schemas/dust_output.schema.yaml) を参照してください。

## 出力 layout

標準は combined HDF5 です。

```text
run/raw/dust_output.h5
```

Python 側の `drift run` や `drift convert-fortran-output --layout split` では、同じ内容を
SPEC 名の split product に分けられます。

| split product | combined group | 内容 |
|---|---|---|
| `dust_trajectories.h5` | `/particles`, `/trajectory` | 粒子 metadata と optional trajectory。 |
| `dust_flux.h5` | `/dust_density`, `/dust_flux`, `/dust_charge_flux`, `/dust_volume_flux`, `/records` | 3D grid 上の密度・flux・時系列 record。 |
| `accumulation_map.h5` | `/surface_accumulation`, `/records/surface_accumulation` | surface mesh 上の release/impact/sticking 蓄積。 |
| `drift_diagnostics.h5` | `/diagnostics` | conservation、escape、平均値などの scalar/vector diagnostics。 |

HDF5 有効ビルドの `drift-sim` は `[output] hdf5` を省略した場合、
`[output] directory/dust_output.h5` を直接書きます。HDF5 無効ビルド、または
`[output] raw_csv = true` の debug 実行では CSV/text も出ます。

## 座標・shape の約束

grid dataset は Fortran 内部では `(size_bin, z, y, x)` の順に書き込みますが、
`h5py` などから読む時は `(x, y, z, size_bin)` として見えます。時系列 record は
最後に record 軸を追加し、`(x, y, z, size_bin, record)` になります。

surface dataset は `(face, size_bin)`、surface record は
`(face, size_bin, record)` です。face index は `surface_table.csv` または
`field_snapshot.h5` の surface face id と対応します。

## `/particles`

`/particles` は粒子ごとの metadata です。粒子軌道は重いため、既定では空です。
`[output] particle_records = N` を指定した場合だけ、出力対象粒子が入ります。

| dataset | shape | 単位 | 内容 |
|---|---:|---|---|
| `particle_id` | `(particle)` | 1 | rank 内で一意化された粒子 id。 |
| `weight` | `(particle)` | 1/s | superparticle source weight。 |
| `size` | `(particle)` | m | dust radius。 |
| `mass` | `(particle)` | kg | dust mass。 |
| `source_face` | `(particle)` | 1 | release source face。無い場合は fallback face。 |
| `source_time` | `(particle)` | s | 注入時刻。 |
| `status` | `(particle)` | 1 | `active`, `escaped`, `stuck`, `failed` など。 |

## `/trajectory`

`/trajectory` は optional な粒子軌道 record です。通常の解析では grid/surface output を
使い、粒子軌道は詳細確認時だけ有効化します。

| dataset | shape | 単位 | 内容 |
|---|---:|---|---|
| `record_count` | `(particle)` | 1 | 各粒子の有効 record 数。 |
| `t` | `(particle, record)` | s | record 時刻。 |
| `x`, `y`, `z` | `(particle, record)` | m | 粒子位置。 |
| `vx`, `vy`, `vz` | `(particle, record)` | m/s | 粒子速度。 |
| `Q` | `(particle, record)` | C | 粒子電荷。 |
| `psi` | `(particle, record)` | V | 球近似の粒子表面電位。 |
| `cell_id` | `(particle, record)` | 1 | dust grid cell id。domain 外または grid 無効時は `-1`。 |

`particle_records = N` は最大 record 数です。全 step 保存ではなく、`0`, `max_steps`,
および等間隔 step から最大 `N` record に間引きます。

## `/dust_density`

3D grid 上の累積密度場です。`fields.field_snapshot` がある場合は MPIEMSES grid に
合わせます。無い場合は `[domain] grid_shape` を使います。

| dataset | shape | 単位 | 内容 |
|---|---:|---|---|
| `n_d` | `(x, y, z, size_bin)` | 1/m3 | dust number density 相当の累積量。 |
| `rho_q` | `(x, y, z, size_bin)` | C/m3 | dust charge density。 |
| `solid_volume_fraction` | `(x, y, z, size_bin)` | 1 | dust solid volume fraction。 |

## `/dust_flux`, `/dust_charge_flux`, `/dust_volume_flux`

3D grid 上の flux 場です。各 step 線分の midpoint が入る cell に、変位を cell volume で
割った累積量を入れます。

| group/dataset | shape | 単位 | 内容 |
|---|---:|---|---|
| `/dust_flux/Gamma_x`, `Gamma_y`, `Gamma_z` | `(x, y, z, size_bin)` | 1/(m2 s) | dust number flux。 |
| `/dust_charge_flux/Jx`, `Jy`, `Jz` | `(x, y, z, size_bin)` | C/(m2 s) | dust charge current / charge flux。 |
| `/dust_volume_flux/Vx`, `Vy`, `Vz` | `(x, y, z, size_bin)` | m/s | dust solid volume flux。 |

## `/surface_accumulation`

surface mesh face 上の release と impact/sticking の累積量です。`collision.finbound_table`
と `collision.surface_table` を併用する場合、衝突判定は finbound primitive を優先し、
蓄積先と surface physics は mesh face を使います。

| dataset | shape | 単位 | 内容 |
|---|---:|---|---|
| `generated_count` | `(face, size_bin)` | 1/s | source face ごとの release count rate。 |
| `generated_flux` | `(face, size_bin)` | 1/(m2 s) | release count flux。 |
| `generated_charge` | `(face, size_bin)` | C/s | release dust charge rate。 |
| `generated_charge_flux` | `(face, size_bin)` | C/(m2 s) | release charge flux。 |
| `generated_volume` | `(face, size_bin)` | m3/s | release solid volume rate。 |
| `generated_volume_flux` | `(face, size_bin)` | m/s | release solid volume flux。 |
| `impact_count` | `(face, size_bin)` | 1/s | impact count rate。 |
| `impact_flux` | `(face, size_bin)` | 1/(m2 s) | impact count flux。 |
| `impact_charge` | `(face, size_bin)` | C/s | impact dust charge rate。 |
| `impact_charge_flux` | `(face, size_bin)` | C/(m2 s) | impact charge flux。 |
| `impact_volume` | `(face, size_bin)` | m3/s | impact solid volume rate。 |
| `impact_volume_flux` | `(face, size_bin)` | m/s | impact solid volume flux。 |
| `sticking_*` | `(face, size_bin)` | 各 impact と同じ | 現状の stick model では impact と同じ値。 |
| `mean_impact_velocity` | `(face, size_bin)` | m/s | weight 平均 impact speed。 |
| `mean_impact_charge` | `(face, size_bin)` | C | weight 平均 impact charge。 |
| `source_to_sink_matrix` | `(source_face, sink_face)` | 1/s | source face から sink face への sticking count rate。 |

## `/records`

`[time] output_interval` ごとの時系列 record です。final aggregate と同じ dataset 名を
使い、最後に record 軸を足します。

| path | shape | 内容 |
|---|---:|---|
| `/records/step` | `(record)` | record の simulation step。 |
| `/records/dust_density/n_d` など | `(x, y, z, size_bin, record)` | grid density の累積時系列。 |
| `/records/dust_flux/Gamma_x` など | `(x, y, z, size_bin, record)` | grid flux の累積時系列。 |
| `/records/dust_charge_flux/Jx` など | `(x, y, z, size_bin, record)` | charge flux の累積時系列。 |
| `/records/dust_volume_flux/Vx` など | `(x, y, z, size_bin, record)` | volume flux の累積時系列。 |
| `/records/surface_accumulation/generated_count` | `(face, size_bin, record)` | surface release count の累積時系列。 |
| `/records/surface_accumulation/generated_charge` | `(face, size_bin, record)` | surface release charge の累積時系列。 |
| `/records/surface_accumulation/impact_count` | `(face, size_bin, record)` | surface impact count の累積時系列。 |
| `/records/surface_accumulation/impact_charge` | `(face, size_bin, record)` | surface impact charge の累積時系列。 |

現時点で shared MPI-HDF5 出力は、粒子 hyperslab、final grid aggregate、diagnostics を
shared `dust_output.h5` に書きます。`/records` の rank 集約は未実装です。MPI 実行で
record 時系列が必要な場合は、rank-local fallback 出力または serial 実行で確認してください。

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

`[output] raw_csv = true` または HDF5 無効 build では、Fortran runner が次の fallback
出力も作ります。

| file | 内容 |
|---|---|
| `dust_trajectories.csv` | particle snapshot。debug 用。 |
| `dust_flux.csv` | final grid density/flux。 |
| `generated_dust.csv` | source face/size bin ごとの生成量。 |
| `accumulation_map.csv` | surface または domain boundary ごとの蓄積量。 |
| `source_to_sink_matrix.csv` | source-to-sink count。surface table がある場合。 |
| `drift_diagnostics.txt` | human-readable diagnostics。 |

解析・可視化では HDF5 product を優先してください。
