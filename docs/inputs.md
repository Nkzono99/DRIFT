# 入力・パラメータ仕様

この文書は DRIFT simulation root で管理する入力ファイル、`drift.toml`、
`release_kernel.toml`、prepare phase、Fortran runner、canonical HDF5 入力のキー仕様をまとめた
唯一の入力リファレンスです。`SPEC.md` は要求仕様の一次ドラフト、この文書は現時点の
実装に合わせて保守する運用リファレンスです。新しい公開キーを追加した場合は、実装と
同じ変更でこの文書も更新します。

## ファイルの役割

| ファイル | 主な読み手 | 役割 |
|---|---|---|
| `drift.toml` | `drift scaffold`, `drift pre-sim`, `drift-sim` | ケース全体の標準設定。prepare 用設定と dust simulation 用設定を同じ root で管理する。 |
| `release_kernel.toml` | `drift build-release-kernels`, `drift build-kernels` | BEACH charge history などから `release_kernels.h5` を作る後処理設定。 |
| `inputs/plasma.toml` | import / scaffold | MPIEMSES3D の geometry、周期境界、finbound、surface 情報の入力。DRIFT 側で直接編集する対象ではない。 |
| `configs/example_drift.toml` | 利用者 / テスト | 本線の飛翔シミュレーション、prepare phase、Fortran runner の設定例。 |
| `configs/example_release_kernel.toml` | 利用者 / テスト | BEACH charge history から `release_kernels.h5` を作る設定例。 |
| `schemas/drift_config.schema.json` | editor / 利用者 | `drift.toml` 用 JSON Schema。`drift init` が生成する `drift.toml` は GitHub raw の `#:schema` コメントでこれを参照する。 |
| `schemas/*.schema.yaml` | validation / 開発者 | canonical HDF5 product の draft schema。 |

`drift-sim drift.toml` は Fortran runner を直接起動する入口です。Python CLI の
`drift` と名前が衝突するため、シミュレーション実行ファイル名は `drift-sim` です。

## 読み手と優先順位

| 読み手 | 主な入力 | 備考 |
|---|---|---|
| Workspace setup | `drift init <drift-root>` | 標準 directory と `drift.toml`, `release_kernel.toml` を配置する。 |
| Scaffold | `drift scaffold` | CLI 引数が TOML より優先。標準では grid/surface の vdist job、BEACH 代表 case など DRIFT 内部生成物を作る。 |
| Build kernels | `drift build-kernels` | scaffold 済み job の出力を集約し、charging LUT と BEACH release kernel を標準 product 配置へ置く。 |
| Pre-simulation | `drift pre-sim` | ローカルで実行できる vdist `job.sh` を scaffold から実行まで続けて行う補助コマンド。 |
| Low-level prepare | `drift prepare --config drift.toml` | `scaffold` / `pre-sim` の内部実行経路。手動で `--execute` / `--run-vdist` を制御したい場合に使う。 |
| Fortran runner | `fpm run drift-sim -- drift.toml` または install 済みの `drift-sim drift.toml` | HDF5 有効ビルドでは input/output HDF5 を直接扱うシミュレーション本体。Python CLI の `drift` と衝突しないよう executable 名は `drift-sim`。 |
| Release kernel builder | `drift build-release-kernels --config ...` | BEACH history または簡易設定から `release_kernels.h5` を作る。 |

時間発展、力、衝突、蓄積のシミュレーション本体は Fortran runner が担当します。

## セクション早見表

| セクション | 読み手 | 役割 |
|---|---|---|
| `[run]` | pipeline / Fortran | 粒子数、乱数 seed、実行 mode。 |
| `[time]` | pipeline / Fortran | 時間刻み、最大 step、出力間隔、衝突 substep。 |
| `[fields]`, `[mpiemses]` | prepare/pipeline / Fortran | 一様場、field snapshot、MPIEMSES3D 出力、plasma.toml。 |
| `[dust]` | pipeline / Fortran | 半径 bin、密度、質量、初期電荷、半径 sampling。 |
| `[charging]`, `[photoemission]` | prepare/pipeline / Fortran | LUT 帯電、relaxation、raycast photoemission。 |
| `[forces]`, `[ion_drag]`, `[near_surface]` | pipeline / Fortran | 基本力、polarization、image、ion drag、near-surface 補正。 |
| `[collision]`, `[domain]` | prepare/pipeline / Fortran | 衝突モデル、finbound、surface mesh、領域境界、周期軸。 |
| `[source]`, `[release]` | prepare/pipeline / Fortran | 連続注入、release kernel。 |
| `[vdist]`, `[vdist_velocity_range]` | prepare | vdist job/runlist、current-phi LUT、速度範囲 hint。 |
| `[beach_cases]` | prepare | BEACH 代表 surface case と全 face への割当。 |
| `[output]`, `[parallel]` | pipeline / Fortran | 出力 layout、出力先、OpenMP/MPI rank 分割。 |
| `[beach_postprocess]`, `[launch]`, `[adhesion]`, `[peeling]`, `[energy_partition]`, `[overcharge]`, `[monte_carlo]` | release kernel builder | BEACH 由来 release kernel の後処理モデル。 |

## `drift.toml` 基本設定

| Key | 型 | 既定値 | 読み手 | 単位 | 説明 |
|---|---|---:|---|---|---|
| `[run] n_particles` | integer | `0` | pipeline / Fortran | count | 初期または検証用粒子数。Fortran 連続 source では `macro_particles_per_step` が主。 |
| `[run] random_seed` | integer | `0` | pipeline / Fortran | - | 乱数 seed。`0` は実装依存の既定。 |
| `[run] mode` | string | - | pipeline | - | `"steady_source"` などの運用メモ。Fortran parser は現状無視する。 |
| `[time] dt` | real | 必須 | pipeline / Fortran | s | 積分 step 幅。 |
| `[time] max_time` | real | `-1` | pipeline / Fortran | s | `max_steps <= 0` の場合に `ceil(max_time/dt)` へ補完。 |
| `[time] max_steps` | integer | `0` | pipeline / Fortran | step | 最大 step 数。 |
| `[time] output_interval` | integer | `1` | Fortran | step | dust grid / surface mesh の HDF5 `/records` 出力間隔。粒子軌道は `[output] particle_records` 指定時だけ間引いて出す。 |
| `[time] surface_detection_substep` | real | `0` | pipeline / Fortran | s | step 内衝突検出の最大分割幅。`[collision]` にも同名で指定可。 |

## 場・MPIEMSES3D 連携

| Key | 型 | 既定値 | 読み手 | 単位 | 説明 |
|---|---|---:|---|---|---|
| `[fields] mode` | string | `"uniform"` | pipeline / Fortran | - | `"uniform"` または外部 field product 由来の運用 mode。 |
| `[fields] electric` | real[3] | `[0,0,0]` | pipeline / Fortran | V/m | 一様電場。field snapshot がある場合も加算できる。 |
| `[fields] magnetic` | real[3] | `[0,0,0]` | pipeline / Fortran | T | 一様磁場。 |
| `[fields] field_snapshot` | path | `"inputs/field_snapshot.h5"` | Python prepare/pipeline / HDF5 有効 Fortran | - | canonical `field_snapshot.h5`。未指定時は DRIFT root の `inputs/` と `prepare/` を探す。Fortran は `/grid/x,y,z,Ex,Ey,Ez` と surface mesh を読む。 |
| `[fields] plasma_toml` | path | `"inputs/plasma.toml"` | prepare/pipeline | - | MPIEMSES3D `plasma.toml`。finbound と周期境界を読む。 |
| `[fields] emses_output_directory` | path | `""` | prepare | - | MPIEMSES3D 出力 directory。`[mpiemses] output_directory` でも指定可。 |
| `[mpiemses] output_directory` | path | `""` | prepare | - | `field_snapshot.h5` import 元。 |
| `[mpiemses] plasma_toml` | path | `""` | prepare | - | `[fields] plasma_toml` と同じ用途。CLI が最優先。 |

MPIEMSES3D import では MPIEMSES grid の対応関係を保持しつつ、座標と物理量は SI へ変換します。既定では最後の HDF5 timestep (`--timestep -1`) を読みます。mesh 近似ではない finbound collision primitives も `field_snapshot.h5` の `/geometry/finbound` に入り、Fortran runner が `finbound%check_collision` 用に直接読みます。surface mesh、表面電位、表面電荷密度も同じ product に入ります。surface mesh の分割密度は `drift import-mpiemses --surface-mesh-target-length <grid-length>` で調整でき、既定は `1.0` grid unit、`0` 以下で旧来の coarse mesh になります。カレントに `drift.toml` がある場合、`[fields]` だけでなく MPIEMSES grid 由来の `[domain] lower/upper/periodic_axes` と、`[emissn] pe_ray_cast` + `nflag_emit = 2` から推定した `[photoemission]` も更新します。

## ダスト・source・domain

| Key | 型 | 既定値 | 読み手 | 単位 | 説明 |
|---|---|---:|---|---|---|
| `[dust] radius` | real | `1.0e-6` | pipeline / Fortran | m | 単一代表半径。 |
| `[dust] size_bins` | real[] | - | pipeline / Fortran | m | size bin 代表半径。Fortran では先頭が `radius` の fallback。 |
| `[dust] radius_edges` | real[] | - | pipeline / Fortran | m | `uniform` / `log_uniform` sampling の bin edge。 |
| `[dust] size_weights` | real[] | - | pipeline / Fortran | - | size bin sampling weight。 |
| `[dust] radius_sampling` | string | `"bin_center"` | pipeline / Fortran | - | `"bin_center"`, `"uniform"`, `"log_uniform"`。 |
| `[dust] density` | real | `0` | pipeline / Fortran | kg/m3 | `mass` 未指定時に球体質量を計算。 |
| `[dust] mass` | real | `1` | pipeline / Fortran | kg | 粒子質量。明示時は density からの補完より優先。 |
| `[dust] charge` | real | `0` | pipeline / Fortran | C | 初期電荷。 |
| `[source] flux` | real | `0` | pipeline / Fortran | 1/s または相対値 | 連続 source 強度。 |
| `[source] macro_particles_per_step` | integer | `0` | Fortran | count/step | step ごとに生成する macro particle 数。 |
| `[source] max_active_particles` | integer | `0` | Fortran | count | 正なら active 粒子 buffer 上限。inactive compact 後に空きがない場合、その step の新規注入を抑制する。 |
| `[source] start_step`, `end_step` | integer | `0`, `-1` | Fortran | step | source 有効 step 範囲。`end_step < 0` は最後まで。 |
| `[source] position` | real[3] | `[0,0,0]` | Fortran | m | fallback source 位置。 |
| `[source] velocity` | real[3] | `[0,0,0]` | Fortran | m/s | fallback source の初期半ステップ速度。 |
| `[source] release_kernels` / `[release] kernels` | path | - | prepare/pipeline / HDF5 有効 Fortran | - | `release_kernels.h5`。未指定時は `inputs/release_kernels.h5` と `prepare/release_kernels/release_kernels.h5` を探す。Fortran runner が直接 sample する。 |
| `[domain] lower`, `upper` | real[3] | 未設定 | pipeline / Fortran | m | domain bounds。非周期軸から出ると escape。 |
| `[domain] periodic_axes` | logical[3] | `[false,false,false]` | prepare/pipeline / Fortran | - | true 軸は wrap。MPIEMSES3D import でも補完。 |
| `[domain] grid_shape` | integer[3] | `[1,1,1]` | Fortran | cell | field snapshot が無い場合の dust grid 蓄積格子。field snapshot がある場合はその grid を使う。 |

## 帯電・光電子・力

| Key | 型 | 既定値 | 読み手 | 単位 | 説明 |
|---|---|---:|---|---|---|
| `[charging] mode` | string | `"fixed"` Fortran | pipeline / Fortran | - | `"fixed"`, `"equilibrium"`, `"relaxation"`, `"explicit"`。 |
| `[charging] charging_lut` / `lut` | path | - | pipeline / HDF5 有効 Fortran | - | canonical `charging_lut.h5`。未指定時は `inputs/charging_lut.h5` と `prepare/vdist/grid/charging_lut.h5` を探す。Fortran runner は `psi_eq` と実粒子半径から `Q_eq` を計算する。 |
| `[charging] surface_charging_lut` | path | - | prepare/release | - | BEACH surface release gate 用 LUT。未指定時は `inputs/surface_charging_lut.h5` と `prepare/vdist/surface/surface_charging_lut.h5` を探す。 |
| `[photoemission] Jph0` / `current_density` | real | `0` | prepare/pipeline / Fortran | A/m2 | raycast explicit charging の電流密度。 |
| `[photoemission] Eph` | real | `2.0` | prepare/pipeline | V または eV 相当 | positive potential escape scale。 |
| `[photoemission] explicit_charging` | logical | `false` | prepare/pipeline / Fortran | - | 太陽照射・遮蔽を使う明示的 `dQ`。 |
| `[photoemission] plasma_toml` | path | - | prepare/pipeline | - | raycast 用の MPIEMSES3D geometry。 |
| `[photoemission] species_index` | integer | - | prepare | - | MPIEMSES3D の `nflag_emit = 2` species index。`import-mpiemses` が記録する。 |
| `[photoemission] ray_zenith_angle_deg`, `ray_azimuth_angle_deg` | real | MPIEMSES `[emissn] ray_*`、未設定なら `vdthz(1)` / `vdthxy(1)-180` | prepare | deg | MPIEMSES3D raycast 条件。 |
| `[photoemission] decrease_current_according_to_incident_angle` | logical | `true` | prepare | - | 入射角で projected area を減らすか。 |
| `[photoemission] periodic_raycast`, `max_periodic_shift` | logical / real | `false` / `0` | prepare | grid | MPIEMSES3D raycast の周期複製条件。 |
| `[forces] gravity` | logical または real[3] | `[0,0,-1.62]` | pipeline / Fortran | m/s2 | `false` は無重力、配列なら加速度。 |
| `[forces] electrostatic` | logical | `true` | pipeline / Fortran | - | `Q E` を有効化。`Q v x B` は別扱いで残る。 |
| `[forces] polarization` | logical | `false` | pipeline / Fortran | - | 導体球 polarization force。 |
| `[forces] polarization_factor` | real | `1` | pipeline / Fortran | - | `F_pol` の倍率。 |
| `[forces] polarization_step` | real | `0` | pipeline / Fortran | m | `grad(|E|^2)` の中心差分幅。 |
| `[forces] image_force` | logical | `false` | Fortran | - | 最近傍 surface を grounded plane とみなす image force。 |
| `[forces] image_force_factor` | real | `1` | Fortran | - | image force の倍率。 |
| `[forces] image_force_min_distance` | real | `0` | Fortran | m | `1/d^2` 発散を抑える下限距離。 |
| `[forces] ion_drag` | logical | `false` | pipeline / Fortran | - | 一様 ion drag。 |
| `[ion_drag] ion_density` | real | `0` | pipeline / Fortran | 1/m3 | `n_i`。有効時は正値必須。 |
| `[ion_drag] ion_velocity` | real[3] | `[0,0,0]` | pipeline / Fortran | m/s | `u_i`。 |
| `[ion_drag] ion_mass` / `ion_mass_amu` | real | proton mass | pipeline / Fortran | kg / amu | ion mass。 |
| `[ion_drag] coefficient` | real | `1` | pipeline / Fortran | - | `C_i`。 |
| `[ion_drag] thermal_speed` | real | `0` | pipeline / Fortran | m/s | `v_th`。 |
| `[forces] near_surface` | logical | `false` | pipeline / Fortran | - | surface charge density correction。 |
| `[near_surface] factor` | real | `1` | pipeline / Fortran | - | 補正倍率。 |
| `[near_surface] debye_length` | real | `0` | pipeline / Fortran | m | Debye screening 長。 |
| `[near_surface] cutoff_distance` | real | `0` | pipeline / Fortran | m | hard cutoff。 |

主な式は以下です。

```text
a = g + (Q/m) E + (Q/m) v x B + a_extra
Q_relax(t+dt) = Q_eq + (Q(t) - Q_eq) exp(-dt/tau_Q)
F_pol = 2 pi eps0 a_dust^3 f_pol grad(|E|^2)
|F_image| = f_img Q^2 / (16 pi eps0 d^2)
F_ion = C_i pi a_dust^2 n_i m_i sqrt(|u_i-v|^2 + v_th^2) (u_i - v)
E_near = f_ns sigma_s exp(-d/lambda_D) n_side / (2 eps0)
```

`image_force` と `near_surface` は surface mesh 付きの `fields.field_snapshot` が必須です。必要な mesh や length scale が不足する場合、Fortran runner は設定読込時に error stop します。

## 衝突・出力・並列

| Key | 型 | 既定値 | 読み手 | 説明 |
|---|---|---:|---|---|
| `[collision] mode` | string | `"stick"` | pipeline / Fortran | 現状実装済みは stick。 |
| `[collision] record_impact_velocity` | logical | `true` | pipeline | impact velocity を出力へ保存。 |
| `[output] layout` | string | `"combined"` | Python pipeline | `"combined"` または `"split"`。 |
| `[output] directory` | path | `"drift_output"` | pipeline / Fortran | HDF5/text 出力先。MPI-HDF5 有効時は shared `dust_output.h5`、無効時の rank split では `rank_000000` 形式を作る。 |
| `[output] hdf5` | path | `""` | pipeline / HDF5 有効 Fortran | combined `dust_output.h5` の直接出力先。省略時は `[output] directory/dust_output.h5`。 |
| `[output] raw_csv` | logical | `false` | Fortran | デバッグ用 raw CSV も追加で出す。 |
| `[output] particle_records` | integer | `0` | Fortran | 粒子軌道 record の最大数。`0` は粒子軌道を出さない。grid/surface record は `[time] output_interval` で出る。 |
| `[parallel] particle_parallel` | logical | `true` | Fortran | OpenMP particle loop。 |
| `[parallel] mpi_particle_split` | logical | `true` | Fortran | MPI launcher 環境変数から rank/world を推定し source 粒子を分担。 |
| `[parallel] rank`, `world_size` | integer | `-1` | Fortran | launcher 環境変数が無い場合の明示 rank/world。 |

## Prepare phase・vdist・BEACH 代表 case

| Key | 型 | 既定値 | 説明 |
|---|---|---:|---|
| `[vdist] psi_grid` | real[] | - | potential sweep grid。 |
| `[vdist] command_template` | string | - | 外部 vdist/current wrapper 実行コマンド。 |
| `[vdist] workdir` | path | `prepare/vdist/<target>/work` | job ごとの `input.json` / `output.csv` 作業 directory。通常は未指定でよい。 |
| `[vdist] input_unit_system` | string | `emses` if `plasma.toml` exists, else `si` | `jobs.csv` と `input.json` を vdist に渡す単位系。`drift.toml` の `psi_grid` と `field_snapshot.h5` は SI のまま、生成時に EMSES 単位へ変換する。 |
| `[vdist] output_unit_system` | string | `emses` if `plasma.toml` exists, else `si` | vdist が書く current table の単位系。`build-kernels` / `import-vdist-currents` で SI の `charging_lut.h5` に戻す。 |
| `[vdist] max_grid_targets` | integer | - | grid vdist の代表点上限。設定時は feature-stratified 代表点だけを vdist で解き、dense grid LUT は特徴量空間 kNN で補間する。 |
| `[vdist] grid_selection` | string | `"feature_stratified"` | grid 代表点選択。`"all"` で全 grid 点。 |
| `[vdist] interpolation_neighbors` | integer | `4` | dense grid LUT へ補間するときに使う代表点数。 |
| `[vdist_velocity_range] enabled` | logical | `false` | target JSON に speed range hint を追加。 |
| `[vdist_velocity_range] reference` | string | `"z_upper"` | 既知速度分布の境界。`z_upper`, `z_lower`, `domain`。 |
| `[vdist_velocity_range] reference_phi_mode` | string | `"accelerating_extreme"` | 種ごとの加速側 phi extreme。`mean`, `min`, `max` も可。 |
| `[vdist_velocity_range] margin_fraction` | real | `0` | speed bound の相対 margin。 |
| `[vdist_velocity_range] margin_speed` | real | `0` | speed bound の絶対 margin。 |
| `[[vdist_velocity_range.species]] name` | string | 必須 | 種名。 |
| `[[vdist_velocity_range.species]] charge` | real | 必須 | C。 |
| `[[vdist_velocity_range.species]] mass` | real | 必須 | kg。 |
| `[[vdist_velocity_range.species]] speed_quantile` | real | 必須 | 既知境界速度分布の quantile speed。 |
| `[beach_cases] representative_count` | integer | - | BEACH を実行する代表 surface face 数。 |
| `[beach_cases] assignment_neighbors` | integer | `3` | 非代表 face に割り当てる代表 case 数。 |
| `[beach_cases] assignment_sigma` | real | 自動 | 距離重み `exp(-(d/sigma)^2)` の scale。 |
| `[beach_cases] velocity_distribution` | path | - | full velocity distribution 距離に使う HDF5。 |
| `[beach_cases] velocity_distance_metric` | string | `"hellinger"` | `"hellinger"`, `"jensen_shannon"`, `"l2"`。 |
| `[beach_cases] velocity_weight` | real | `1` | 速度分布距離の重み。 |
| `[beach_cases] feature_weight` | real | `0.25` if velocity exists | 場・幾何 feature 距離の重み。 |
| `[beach_cases] velocity_radial_bins` | integer | 自動 | Cartesian tangent velocity を軸対称化する radial bin 数。 |
| `[beach_cases] command_template` | string | - | `prepare/release_kernels/work/case_*` に作る BEACH job script。`{input_json_q}`, `{output_h5_q}`, `{case_id}`, `{representative_face}` などを展開できる。 |
| `[beach_cases] workdir` | path | `prepare/release_kernels/work` | BEACH representative case の `input.json` / `beach_charge_history.h5` 作業 directory。通常は未指定でよい。 |

`drift scaffold` は vdist target ごとの `runlist.csv` に加えて
`prepare/vdist/job.sh` と `prepare/vdist/run_vdist.sh` を生成します。HPC では通常この
top-level `job.sh` を投入し、個別制御が必要な場合だけ
`prepare/vdist/{grid,surface}/work/job_*/job.sh` を直接使います。

vdist speed range hint は、リウビルの定理に基づく energy bound を初期版として使います。

```text
0.5 m v^2 + q phi = const
v_max = sqrt(max(0, v_q^2 + 2 q (phi_ref - phi_target) / m))
speed_max = v_max * (1 + margin_fraction) + margin_speed
```

BEACH 代表 case は、まず surface feature と任意の速度分布 feature を標準化し、priority が最大の face から greedy farthest-point sampling で代表を選びます。各候補の score は、既存代表への最小距離に priority を掛けたものです。

```text
d = sqrt((w_feature d_feature)^2 + (w_velocity d_velocity)^2)
score(face) = min_distance(face) * (0.25 + 0.75 priority_norm(face))
```

速度分布 product が `(face, v_n, v_t, phi)` のような極座標なら方位角を和で潰し、`(face, v_n, v_t1, v_t2)` の Cartesian tangent grid なら `sqrt(v_t1^2+v_t2^2)` の radial bin へ集約します。これにより、平らな周期粒子層で法線まわりの回転が物理的に等価な場合に、回転方向差を距離から外せます。

## Release kernel 設定

| Key | 型 | 既定値 | 単位 | 説明 |
|---|---|---:|---|---|
| `[beach_postprocess] target_object_id` | integer | - | - | BEACH target object id。 |
| `[beach_postprocess] target_object_name` | string | - | - | BEACH target object name。 |
| `[beach_postprocess] launch_height_factor` | real | `10` | radius 倍 | 静電仕事 z-sweep の高さ。 |
| `[beach_postprocess] z_sweep_points` | integer | `32` | count | z-sweep 分割数。 |
| `[beach_postprocess] snapshot_selection` | string | `"all"` | - | charge history snapshot の間引き。 |
| `[source_geometry] method` | string | `"area_stratified"` | - | release source geometry の選択。`"area_stratified"` は面積重みの代表点に粗視化し、`"all"` は全 surface face を使う。 |
| `[source_geometry] max_sources` | integer | `8192` | count | `"area_stratified"` 時の release source 上限。`0` 以下で cap なし。 |
| `[launch] speed` | real | `0` | m/s | 簡易 release speed。 |
| `[launch] charge` | real | `0` | C | 簡易 launch charge。 |
| `[launch] use_beach_q_crit_charge` | logical | `true` | - | BEACH history がある場合、`Q_crit_mean` を release 初期電荷として使う。無効時または `Q_crit_mean` が無い場合は `charge` / `charge_distribution` を使う。 |
| `[launch] speed_distribution` | string | - | - | `"lognormal"` 等の速度分布。 |
| `[launch] speed_mean`, `speed_sigma_ln` | real | - | m/s, - | lognormal speed parameter。 |
| `[launch] charge_distribution` | string | - | - | `"normal"` 等の charge 分布。 |
| `[launch] charge_mean`, `charge_std` | real | - | C | charge distribution parameter。 |
| `[launch] direction` | string | `"normal"` | - | launch direction model。 |
| `[launch] direction_theta_rms_deg` | real | `0` | degree | cone direction の角度幅。 |
| `[adhesion] model` | string | `"vdw_work"` | - | BEACH postprocess 用付着モデル。 |
| `[adhesion] hamaker_constant` | real | 必須 | J | `A_H`。 |
| `[adhesion] contact_distance` | real | 必須 | m | `z0`。 |
| `[adhesion] cutoff_distance` | real | 必須 | m | `s_c`。 |
| `[adhesion] roughness_factor` | real | `1` | - | `eta`。 |
| `[adhesion] contact_geometry` | string | `"sphere_sphere"` | - | `"sphere_sphere"` または `"sphere_plane"`。 |
| `[adhesion] contact_count` | real | `1` | - | `N_contact`。 |
| `[adhesion] peel_factor` | real | `1` | - | `chi_peel`。 |
| `[peeling]`, `[energy_partition]`, `[overcharge] model/mode` | string | `"constant"` | - | Monte Carlo factor model。 |
| `[peeling] alpha/beta/min/max` | real | - | - | beta 分布 parameter。 |
| `[energy_partition] alpha/beta/mean` | real | - | - | release kinetic energy への分配率。 |
| `[overcharge] f_over` | real | `0` | - | release crossing 後の overcharge fraction。 |
| `[monte_carlo] n_samples` | integer | `0` | count | 不確かさ sampling 数。 |
| `[monte_carlo] seed` | integer | - | - | Monte Carlo seed。 |

付着・release 判定は次のモデルです。

```text
R* = a/2              (sphere_sphere)
R* = a                (sphere_plane)
F_adh = N_contact eta A_H R* / (6 z0^2)
W_adh = chi_peel N_contact eta A_H R* / 6 * (1/z0 - 1/s_c)
W_barrier = W_adh + m g h_launch
release when W_elec(t, a) >= W_barrier(a)
```

最初に barrier を越えた時刻を線形補間し、`Q_crit_mean`, `t_charge_mean`, `launch_probability`, `J_emit_charging_weight` を `release_kernels.h5` の diagnostics に保存します。

## 生成物

| Product | 生成 CLI | 消費側 | 内容 |
|---|---|---|---|
| `inputs/field_snapshot.h5` | `drift import-mpiemses <emses-root>` | Python / prepare / Fortran | SI 単位へ変換済みの場、surface、finbound primitives、metadata。 |
| `prepare/vdist/grid/charging_lut.h5` | `drift build-charging-kernels`, `drift build-kernels` | Python / prepare | grid node ごとの `j_e`, `j_i`, optional `j_photo`, `j_total`, `psi_eq`, `tau_Q`, `equilibrium_status`。 |
| `prepare/vdist/surface/surface_charging_lut.h5` | `drift build-charging-kernels`, `drift build-kernels` | release kernel builder | surface face ごとの release gate 用 current LUT。 |
| `prepare/release_kernels/release_kernels.h5` | `drift build-release-kernels`, `drift build-kernels` | Python / pipeline / Fortran | release source の位置・法線・代表面積、size bin ごとの release rate と launch distribution。 |
| `prepare/release_kernels/work/case_*/beach_charge_history.h5` | 外部 BEACH job | `drift build-release-kernels --beach ...` | representative BEACH case の charge history。 |
| `dust_output.h5` | `drift-sim` | analysis / plot | trajectory, flux, accumulation, diagnostics。 |

Fortran core は HDF5 有効ビルドで `field_snapshot.h5` の格子電場、surface mesh、
finbound primitives、`release_kernels.h5`、`charging_lut.h5`、combined `dust_output.h5` を直接扱えます。
release sampling は `release_kernels.h5` 内の source geometry を使うため、dense surface mesh には依存しません。
Python は import、scaffold、pre-simulation、解析、可視化を担当します。
