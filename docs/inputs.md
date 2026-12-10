# 入力・パラメータ仕様

この文書は DRIFT simulation root で管理する入力ファイル、`drift.toml`、
`release_kernel.toml`、prepare phase、Fortran runner、canonical HDF5 入力のキー仕様をまとめた
唯一の入力リファレンスです。`SPEC.md` は要求仕様の一次ドラフト、この文書は現時点の
実装に合わせて保守する運用リファレンスです。新しい公開キーを追加した場合は、実装と
同じ変更でこの文書も更新します。

## ファイルの役割

| ファイル | 主な読み手 | 役割 |
|---|---|---|
| `drift.toml` | `drift prepare/status/submit/build`, `drift-sim` | ケース全体の標準設定。prepare 用 vdist/BEACH case plan 設定と dust simulation 用設定を同じ root で管理する。 |
| `release_kernel.toml` | `drift tool build-release-kernels`, `drift tool build-kernels`, `drift prepare` | BEACH charge history からの後処理、または BEACH なしの analytic / histogram launch model から `release_kernels.h5` を作る設定。`drift.toml` には混ぜず、`[pipeline] release_config`（既定 `release_kernel.toml`）で指定する。 |
| `inputs/plasma.toml` | import / scaffold | MPIEMSES3D の geometry、周期境界、finbound、surface 情報の入力。DRIFT 側で直接編集する対象ではない。 |
| `configs/example_drift.toml` | 利用者 / テスト | 本線の飛翔シミュレーション、prepare phase、Fortran runner の設定例。 |
| `configs/example_release_kernel.toml` | 利用者 / テスト | BEACH charge history または設定モデルから `release_kernels.h5` を作る設定例。 |
| `schemas/drift_config.schema.json` | editor / 利用者 | `drift.toml` 用 JSON Schema。`drift init` が生成する `drift.toml` は GitHub raw の `#:schema` コメントでこれを参照する。 |
| `schemas/*.schema.yaml` | validation / 開発者 | canonical HDF5 product の draft schema。 |

`drift-sim drift.toml` は Fortran runner を直接起動する入口です。Python CLI の
`drift` と名前が衝突するため、シミュレーション実行ファイル名は `drift-sim` です。
configured runner は MPI/OhHelp-only で、`fields.field_snapshot` と
`parallel.nodes` product = MPI world size が必須です。

## 読み手と優先順位

| 読み手 | 主な入力 | 備考 |
|---|---|---|
| Workspace setup | `drift init <drift-root>` | 標準 directory と `drift.toml`, `release_kernel.toml` を配置する。 |
| Prepare | `drift prepare [--config drift.toml]` | source 宣言から可能な内部処理・job 生成・収集を進める。値ごとの override は受け付けない。 |
| Status | `drift status [--json]` | product の存在・鮮度、外部 job 状態、次コマンドを表示する。 |
| Submit | `drift submit [--only vdist\|beach]` | jobs.* の launcher を使って投入。local/dry-run に対応。 |
| Build | `drift build [--only charging\|release]` | collection/product 構築だけを行い、欠損一覧を報告する。 |
| Legacy tools | `drift tool prepare/scaffold/pre-sim` | 従来のフラグ・manifest と個別 override を必要とする上級利用向け。 |
| Fortran runner | MPI runtime 有効 build の `drift-sim drift.toml` | input/output HDF5 を直接扱うシミュレーション本体。Python CLI の `drift` と衝突しないよう executable 名は `drift-sim`。 |
| Release kernel builder | `drift tool build-release-kernels --release-config ...` | BEACH history または analytic / histogram launch model から `release_kernels.h5` を作る。`--beach` を省略すると model-only 経路になる。 |

時間発展、力、衝突、蓄積のシミュレーション本体は Fortran runner が担当します。

## セクション早見表

| セクション | 読み手 | 役割 |
|---|---|---|
| `[run]` | pipeline / Fortran | 粒子数、乱数 seed、実行 mode。 |
| `[time]` | pipeline / Fortran | 時間刻み、最大 step、出力間隔。 |
| `[fields]` | prepare/pipeline / Fortran | 一様場、field snapshot、MPIEMSES3D 出力、plasma.toml。 |
| `[dust]` | pipeline / Fortran | dust 材料密度。半径 bin と初期電荷は release kernel に保存する。 |
| `[charging]`, `[photoemission]` | prepare/pipeline / Fortran | LUT 帯電、relaxation、raycast photoemission。 |
| `[forces]`, `[gravity]`, `[polarization]`, `[image_force]`, `[ion_drag]`, `[near_surface]` | pipeline / Fortran | 基本力、polarization、image、ion drag、near-surface 補正。 |
| `[collision]`, `[domain]` | prepare/pipeline / Fortran | 衝突モデル、finbound、surface mesh、領域境界、周期軸。 |
| `[source]` | prepare/pipeline / Fortran | 連続注入、release kernel。 |
| `[pipeline]`, `[jobs.*]` | prepare | source 宣言、release_config、外部 job launcher。 |
| `[vdist]`, `[vdist_velocity_range]` | prepare | vdist job/runlist、current-phi LUT、速度範囲 hint。 |
| `[beach_cases]` | prepare | BEACH 代表 surface case と全 face への割当。 |
| `[output]`, `[parallel]` | pipeline / Fortran | 出力先、HDF5/診断出力、OpenMP/MPI 空間分割。 |

## `drift.toml` 基本設定

| Key | 型 | 既定値 | 読み手 | 単位 | 説明 |
|---|---|---:|---|---|---|
| `[run] random_seed` | integer | `0` | pipeline / Fortran | - | PCG64 乱数 seed。同じ seed/rank/thread は再現し、MPI rank と OpenMP thread ごとに別 stream を使う。 |
| `[time] dt` | real | 必須 | pipeline / Fortran | s | 積分 step 幅。 |
| `[time] max_time` | real | `-1` | pipeline / Fortran | s | `max_steps <= 0` の場合に `ceil(max_time/dt)` へ補完。 |
| `[time] max_steps` | integer | `0` | pipeline / Fortran | step | 最大 step 数。 |
| `[time] output_interval` | integer | `1` | Fortran | step | dust grid density / flux / accumulation の HDF5 `/records` 出力間隔。 |

## 場・MPIEMSES3D 連携

| Key | 型 | 既定値 | 読み手 | 単位 | 説明 |
|---|---|---:|---|---|---|
| `[fields] electric` | real[3] | `[0,0,0]` | pipeline / Fortran | V/m | 一様電場。field snapshot がある場合も加算できる。 |
| `[pipeline] uniform_grid_shape` | integer[3] | 未指定 | prepare | cells | 一様場での各軸のセル数（各 2 以上）。domain を等分し、下端平面の各水平セルを 2 三角形に分割。未指定なら従来の平面 2 面。 |
| `[fields] magnetic` | real[3] | `[0,0,0]` | pipeline / Fortran | T | 一様磁場。 |
| `[fields] field_snapshot` | path | `"inputs/field_snapshot.h5"` | Python prepare/pipeline / Fortran | - | canonical `field_snapshot.h5`。Fortran はこの明示パスが存在する場合に `/grid/x,y,z,Ex,Ey,Ez`、surface mesh、finbound primitives を読む。 |
| `[fields] plasma_toml` | path | `"inputs/plasma.toml"` | prepare/pipeline | - | MPIEMSES3D `plasma.toml`。finbound と周期境界を読む。 |
| `[fields] emses_output_directory` | path | `""` | prepare | - | 計算済み MPIEMSES3D root/output directory。新 prepare ではこの設定だけを参照。 |

MPIEMSES3D import では MPIEMSES grid の対応関係を保持しつつ、座標と物理量は SI へ変換します。既定では最後の HDF5 timestep (`--timestep -1`) を読みます。mesh 近似ではない finbound collision primitives も `field_snapshot.h5` の `/geometry/finbound` に入り、Fortran runner が `finbound%check_collision` 用に直接読みます。surface mesh、表面電位、表面電荷密度も同じ product に入ります。surface mesh の分割密度は `drift tool import-mpiemses --surface-mesh-target-length <grid-length>` で調整でき、既定は `1.0` grid unit、`0` 以下で coarse face-level mesh になります。カレントに `drift.toml` がある場合、`[fields]` だけでなく MPIEMSES grid 由来の `[domain] lower/upper/periodic_axes`、`[emissn] pe_ray_cast` + `nflag_emit = 2` から推定した `[photoemission]`、EMSES 側の物理メタデータから取れる `[gravity]` / `[ion_drag]` の初期値も更新します。

## ダスト・source・domain

| Key | 型 | 既定値 | 読み手 | 単位 | 説明 |
|---|---|---:|---|---|---|
| `[dust] density` | real | `0` | pipeline / Fortran | kg/m3 | release kernel の実半径から粒子質量を計算する材料密度。 |
| `[source] scale` | real | `1` | Fortran | - | `release_kernels.h5` に保存された release rate への実行時倍率。 |
| `[source] macro_particles_per_step` | integer | `0` | Fortran | count/step | step ごとに生成する macro particle 数。 |
| `[source] start_step`, `end_step` | integer | `0`, `-1` | Fortran | step | source 有効 step 範囲。`end_step < 0` は最後まで。 |
| `[source] release_kernels` | path | - | prepare/pipeline / Fortran | - | `release_kernels.h5`。`macro_particles_per_step > 0` の dust release では必須。 |
| `[domain] lower`, `upper` | real[3] | 未設定 | pipeline / Fortran | m | domain bounds。非周期軸から出ると escape。 |
| `[domain] periodic_axes` | logical[3] | `[false,false,false]` | prepare/pipeline / Fortran | - | true 軸は wrap。MPIEMSES3D import でも補完。 |

## 帯電・光電子・力

| Key | 型 | 既定値 | 読み手 | 単位 | 説明 |
|---|---|---:|---|---|---|
| `[charging] mode` | string | `"fixed"` Fortran | pipeline / Fortran | - | `"fixed"`, `"equilibrium"`, `"relaxation"`, `"explicit"`, `"current_balance"`, `"stochastic"`。後者 2 つと equilibrium/relaxation は loadable な `charging_lut`, `release_kernels`, `field_snapshot` が必須。 |
| `[charging] stochastic_max_mean_per_substep` | real | `0.25` | pipeline / Fortran | 1 | stochastic の substep あたり合計期待到着数。有限かつ正。runtime 上限 1。 |
| `[charging] relaxation_time_s` | float | LUT の `tau_Q` | prepare / Fortran | s | `mode="relaxation"` 専用。有限の正値を指定すると、全位置・全粒径でこの時定数を使う。 |
| `[charging] charging_lut` | path | - | pipeline / Fortran | - | canonical `charging_lut.h5`。Fortran は psi_eq/tau_Q、新モードでは選択した電流配列も local row-block で読む。 |
| `[charging] surface_charging_lut` | path | - | prepare/release | - | BEACH surface release gate 用 LUT。prepare/release builder で明示指定する。 |
| `[photoemission] current_density` | real | `0` | prepare/pipeline | A/m2 | current-balance LUT に入れる dust-origin 光電子電流密度。EMSES boundary photoelectron species は vdist wrapper が別 species として解き、`j_e` に合算する。 |
| `[photoemission] plasma_toml` | path | - | prepare/pipeline | - | raycast 用の MPIEMSES3D geometry。 |
| `[photoemission] species_index` | integer | - | prepare | - | MPIEMSES3D の `nflag_emit = 2` species index。`import-mpiemses` が記録する。 |
| `[photoemission] ray_zenith_angle_deg`, `ray_azimuth_angle_deg` | real | MPIEMSES `[emissn] ray_*`、未設定なら `vdthz(1)` / `vdthxy(1)-180` | prepare | deg | MPIEMSES3D raycast 条件。 |
| `[photoemission] decrease_current_according_to_incident_angle` | logical | `true` | prepare | - | 入射角で projected area を減らすか。 |
| `[photoemission] periodic_raycast`, `max_periodic_shift` | logical / real | `false` / `0` | prepare | grid | MPIEMSES3D raycast の周期複製条件。 |
| `[forces] gravity` | logical | `true` | pipeline / Fortran | - | gravity を有効化。 |
| `[gravity] acceleration` | real[3] | `[0,0,-1.62]` | pipeline / Fortran | m/s2 | gravity acceleration。 |
| `[forces] electrostatic` | logical | `true` | pipeline / Fortran | - | `Q E` を有効化。`Q v x B` は別扱いで残る。 |
| `[forces] polarization` | logical | `false` | pipeline / Fortran | - | 導体球 polarization force。 |
| `[polarization] factor` | real | `1` | pipeline / Fortran | - | `F_pol` の倍率。 |
| `[polarization] step` | real | `0` | pipeline / Fortran | m | `grad(|E|^2)` の中心差分幅。 |
| `[forces] image_force` | logical | `false` | Fortran | - | 最近傍 surface を grounded plane とみなす image force。 |
| `[image_force] factor` | real | `1` | Fortran | - | image force の倍率。 |
| `[image_force] min_distance` | real | `0` | Fortran | m | `1/d^2` 発散を抑える下限距離。 |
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

current_balance は LUT 電流を陰的に積分し、stochastic は species ごとの離散到着を使う。
どちらも drift 後の位置で評価する。psi_grid 外は端 segment の線形外挿であり、
`drift_diagnostics.txt` の `charging_extrapolation_warning` と `charging_extrapolations` を確認する。
非単調/根なしの fallback、強剛性の定常極限、確率モデルの有効範囲とメモリ量は
[charging_models.md](charging_models.md#飛翔中の過渡帯電phase-6) を参照。

## 衝突・出力・並列

| Key | 型 | 既定値 | 読み手 | 説明 |
|---|---|---:|---|---|
| `[collision] mode` | string | `"stick"` | pipeline / Fortran | 現状実装済みは stick。 |
| `[output] directory` | path | `"drift_output"` | pipeline / Fortran | HDF5/text 出力先。spatial MPI の `/records` と final output は shared `dust_output.h5` へ書くため MPI-HDF5 が必須。text diagnostics は rank-local directory にも出る。 |
| `[output] hdf5` | path | `""` | pipeline / Fortran | combined `dust_output.h5` の直接出力先。省略時は `[output] directory/dust_output.h5`。 |
| `[output] grid_shape` | integer[3] | `[1,1,1]` | Fortran | dust grid 蓄積格子。field snapshot がある場合は field domain 上の粗視化 grid、未指定時は field grid をそのまま使う。 |
| `[parallel] particle_parallel` | logical | `true` | Fortran | OpenMP particle loop。 |
| `[parallel] nodes` | integer[3] | `[1,1,1]` | Fortran | spatial OhHelp の Cartesian MPI process grid。MPI world size と一致させる。 |
| `[parallel] ohhelp_maxfrac` | integer | `10` | Fortran | OhHelp の load-balance threshold percent。1-100。 |
| `[parallel] ohhelp_capacity_percent` | integer | `10` | Fortran | OhHelp `pbuf` の rank-local 自動容量 headroom percent。`ohhelp_maxfrac` とは独立。0 以上。 |
| `[parallel] ohhelp_min_local_particles` | integer | `0` | Fortran | OhHelp `pbuf` の rank-local 最小容量。0 なら自動推定。bursty source injection の一時偏りを許すベンチでは明示的に増やす。 |

## vdist batch backend（level 2/3 の既定）

| キー | 既定 | 内容 |
|---|---|---|
| `[fields] emses_timestep` | `-1` | import-mpiemses が記録する output timestep **index**。bundle と同じ index を使う。 |
| `[vdist] backend` | `"batch"` | `batch` / `command`。下の runlist/CSV 設定は command 用。 |
| `[vdist] species` | `"auto"` | plasma.toml の全 species を自動解決。TOML の制約により `[[vdist.species]]` と scalar `species` は併記できない。tables のみでも auto。 |
| `[[vdist.species]]` | なし | name または species_index で選択。SI の charge, mass, density, temperature_ev または thermal_speed, drift_speed, reference, enabled。reference は z_upper/z_lower/domain/surface_mean または V。 |
| `[vdist] reference` | `"z_upper"` | thermal bound の参照電位。放出種の既定は surface_mean。 |
| `[vdist] batch_size` | `4096` | (kind, species) ごとの 1 job あたり target 上限。 |
| `[vdist] psi_grid` | species の最大温度の ±12 倍、257 点 | 厳密増加の SI 電位差 V。batch 入力のみ EMSES 単位へ変換。 |
| `[vdist_velocity_range] mode` | `"thermal"` | `thermal`（tier 1）/ `manual`（tier 0、既存 speed_quantile tables）/ `autorange`（tier 2、batch backend のみ）。 |
| `[vdist_velocity_range] coverage_sigma` | `5` | sigma=sqrt(kT/m)。異方 source は最大 principal sigma を保守的に使う。 |
| `[vdist_velocity_range] margin_fraction`, `margin_speed` | `0.2`, `0` | 相対 margin と SI speed margin m/s。thermal では共通値、manual では種ごとの既存値も利用。 |
| `[jobs.vdist] run_prefix` | `""` | 確保した資源内で executable の直前に挿入する shell command。 |
| `[jobs.vdist] launcher_template` | なし | job.sh の投入 command。`submit --local` は launcher を省略し run_prefix を使って実行。 |

`[[vdist.species]] density` は **返された F に掛ける SI 密度係数**の override。
通常の放出 patch では F に密度が既に含まれるため、物理密度そのものを再度指定しないこと。
境界・raycast・patch の正規化は [charging_models.md](charging_models.md) の vdist 節を参照。
charge/mass/temperature/drift の override は DRIFT の係数と速度 box を変え、vdist 内の EMSES
source 分布や qm は書き換えない。元 namelist と物理的に整合する値を指定する。
無効化は `enabled = false`。各 enabled species は有効な 0 始まり species_index を必要とする。

`[vdist.solver]` は prepare 専用:

| キー | 既定 |
|---|---|
| executable / method | `vdsolverf-batch` / `octree`（現在これのみ） |
| dt / max_step / use_adaptive_dt | EMSES namelist の tmgrid.dt / `30000` / `false` |
| scout_bins / max_depth | `[9,9,9]` / `6` |
| max_samples_per_cell / max_leaves_per_cell | `50000` / `4096` |
| refine_threshold_rel / edge_threshold_rel | `1e-4` / `1e-4` |
| expand_factor / max_expansions | `1.5` / `3` |
| chunk_size / surface_offset | `16` / `0.5` grid units |
| use_electric_field / use_magnetic_field | `true` / `true`（bundle と batch で一致） |

surface の offset 位置を input.json に SI で記録する。法線方向は mesh の outward normal。
全 field bundle 配列は little-endian float64 の EMSES 単位。batch の input_unit_system /
output_unit_system は固定 EMSES で、LUT は固定 SI。これら 2 キーは command backend のみで使用する。
bundle は入力 HDF5、plasma.toml、timestep、enabled species、field flags を fingerprint し、
速度 box、batch_size、target 選択、run_prefix の変更だけでは書き直さない。

### Tier 2: `[vdist_velocity_range.autorange]`

vdist-solver-fortran 1.8 以上（range batch と放出 patch 正規化修正を含む）が必要。
開発版では upstream `16d341b` 以降を使用する。各 enabled species に
`prepare/jobs/vdist_range_{species_index}/` を作り、共通 bundle から
`write_range_batch` の `mode="velocity_range"` を実行する。range job は Python 不要。
全 range 配列と summary が揃うまで、その species の電流 batch は生成しない。

| キー | 既定 | 内容 |
|---|---|---|
| `dt` | `0.25` | EMSES 時間単位。adaptive 時は 1 step の格子移動量の目安。電流 solver の dt とは独立。 |
| `max_step` | `30000` | source からの forward trace 最大 step。 |
| `use_adaptive_dt` | `true` | セル飛びを抑える可変刻み。 |
| `coverage_sigma` | `5` | source Gaussian の support 半径（標準偏差単位）。 |
| `coverage_mode`, `eps_rel` | `"sigma"`, relative_density 時 `1e-6` | `coverage_mode="relative_density"` と `eps_rel` は `coverage_sigma` の代わりに指定。`sqrt(-2 log eps_rel)` に変換。`0 < eps_rel < 1`。 |
| `safety_factor` | `1.25` | range 推定内の min/max 拡張。1 以上。 |
| `source_samples_per_cell` | `1` | source 面の接線方向サンプル数。 |
| `minimum_count` | `4` | status OK に必要な hit 数。 |
| `accumulator_cache_size` | `20000` | OpenMP thread ごとの hit-cell cache 上限。 |
| `fallback_radius` | `2` | 無効 surface セルの周囲を探す Chebyshev 距離（非負のセル数）。 |
| `validate` | `false` | `true` は明示エラー。`validate_and_expand_velocity_range_map` は Python+vdist を要する別の計算ノード stage が必要なため今回は実装しない。 |

range は EMSES cell 配列 `[z,y,x]`、field/LUT は node。grid target は各軸の
`[edge_i, edge_(i+1))` の包含セルを使う。内部 node は正方向側、最上端 node は最終セル。
領域外 grid target は fallback。surface は outward offset 後の最近傍 cell centre を使い、
等距離なら正方向側、領域外なら端セルを使う。status 0 かつ有限・正幅の box のみ有効。
surface セルが無効なら半径内の有効 box を成分ごとに union し、周期 wrap はしない。
なお無効、または raycast 光電子・その他の非対応 source なら tier 1 を使い、
`range_source="autorange_fallback"` を記録する（有効なら `"autorange"`）。
SI へ変換後、各 box の半幅を `half_width*(1+margin_fraction)+margin_speed` とする。
thermal fallback にも同じ margin を一度適用する。

range job は bundle 入力と autorange 設定、電流 batch は range 結果を fingerprint する。
`fallback_radius` や margin だけの変更では range を再計算せず電流 batch を更新する。
`status` は species 別 range 状態・summary の status 分布・target の autorange/fallback 率を表示。
`build` 後は species/target kind 別の octree status 3 率も表示し、LUT root attribute
`vdist_root_expansion`（JSON、件数と割合）へ保存する。これは代表 target の割合で、
補間後の dense node 数を分母にしない。容量制限 status 2/4 は status 3 より優先するため、
拡張を伴う全 target の割合ではない。

## Prepare phase・vdist・BEACH 代表 case

| Key | 型 | 既定値 | 説明 |
|---|---|---:|---|
| `[vdist] psi_grid` | real[] | batch backend は自動（species 最大温度の ±12 倍、257 点） | potential sweep grid [V]。`j_total=0` の根がこの範囲に入る必要がある。command backend は指定値をそのまま wrapper に渡す。 |
| `[vdist] command_template` | string | - | 外部 vdist/current wrapper 実行コマンド。 |
| `[vdist] workdir` | path | `prepare/vdist/<target>/work` | legacy tool 用の workdir。新 workflow は prepare/vdist/<target>/work に統一する。 |
| `[vdist] input_unit_system` | string | `emses` if `plasma.toml` exists, else `si` | `jobs.csv` と `input.json` を vdist に渡す単位系。`drift.toml` の `psi_grid` と `field_snapshot.h5` は SI のまま、生成時に EMSES 単位へ変換する。 |
| `[vdist] output_unit_system` | string | `emses` if `plasma.toml` exists, else `si` | vdist が書く current table の単位系。`build-kernels` / `import-vdist-currents` で SI の `charging_lut.h5` に戻す。 |
| `[vdist] species_mode` | string | `"auto"` | command backend 専用。 `auto`, `per_species`, `combined`。`auto` / `per_species` では `[[vdist_velocity_range.species]]` ごとに runlist job を作り、`collect-vdist-currents` が `psi,j` を電荷符号別に `j_e/j_i` へ合算する。 |
| `[vdist] max_grid_targets` | integer | `8192` | grid vdist の代表点上限。`grid_selection = "feature_stratified"` では代表点だけを vdist で解き、dense grid LUT は特徴量空間 kNN で補間する。`<=0` または `grid_selection = "all"` で全 grid 点。 |
| `[vdist] max_surface_targets` | integer | `8192` | surface vdist の代表面上限。`surface_selection = "feature_stratified"` では代表 surface face だけを vdist で解き、dense surface LUT は surface feature 空間 kNN で補間する。`<=0` または `surface_selection = "all"` で全 surface face。 |
| `[vdist] grid_selection` | string | `"feature_stratified"` | grid 代表点選択。`"all"` で全 grid 点。 |
| `[vdist] surface_selection` | string | `"feature_stratified"` | surface 代表面選択。`"all"` で全 surface face。 |
| `[vdist] interpolation_neighbors` | integer | `4` | dense grid/surface LUT へ補間するときに使う代表点数。 |
| `[vdist_velocity_range] enabled` | logical | `false` | target JSON に speed range hint を追加。 |
| `[vdist_velocity_range] reference` | string | `"z_upper"` | 既知速度分布の境界。`z_upper`, `z_lower`, `domain`。 |
| `[vdist_velocity_range] reference_phi_mode` | string | `"accelerating_extreme"` | 種ごとの加速側 phi extreme。`mean`, `min`, `max` も可。 |
| `[vdist_velocity_range] margin_fraction` | real | `0.2` | speed bound の相対 margin。 |
| `[vdist_velocity_range] margin_speed` | real | `0` | speed bound の絶対 margin。 |
| `[[vdist_velocity_range.species]] name` | string | 必須 | 種名。 |
| `[[vdist_velocity_range.species]] species_index` | integer | - | EMSES species index。per-species runlist payload と `{species_index}` placeholder に渡す。 |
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
| `[beach_cases] workdir` | path | `prepare/release_kernels/work` | legacy tool 用の workdir。新 workflow は prepare/release_kernels/work と prepare/jobs/beach_NNNN へのリンクを使う。 |

`drift tool scaffold` は vdist target ごとの `runlist.csv` に加えて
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

## `release_kernel.toml` 設定

以下は `release_kernel.toml` 用です。`drift.toml` には入れません。
`drift tool build-release-kernels --beach ...` では BEACH charge history と組み合わせて
付着・離脱 diagnostics を作ります。`--beach` を省略した場合は、`[source]`,
`[source_geometry]`, `[dust]`, `[launch.<model>.speed]`,
`[launch.<model>.angle]` だけから analytic / histogram model の
`release_kernels.h5` を作ります。

| Key | 型 | 既定値 | 単位 | 説明 |
|---|---|---:|---|---|
| `[beach_postprocess] target_object_id` | integer | - | - | BEACH target object id。 |
| `[beach_postprocess] target_object_name` | string | - | - | BEACH target object name。 |
| `[beach_postprocess] launch_height_factor` | real | `10` | radius 倍 | 静電仕事 z-sweep の高さ。 |
| `[beach_postprocess] z_sweep_points` | integer | `32` | count | z-sweep 分割数。 |
| `[dust] size_bins` | real[] | `[1.0e-6]` | m | release kernel の size bin 代表半径。 |
| `[dust] density` | real | `3000` | kg/m3 | release kernel launch particle mass の密度。 |
| `[dust] radius_sampling`, `radius_edges` | string / real[] | `"bin_center"` / - | -, m | release kernel の半径 sampling。 |
| `[source] flux` | real | `1` | m⁻² s⁻¹ または相対値 | 各粒径ビンの基準放出フラックス。gaussian_xy ではピーク値。 |
| `[source] use_beach_charging_time` | logical | `true` | - | BEACH history から charging time / release probability を使う。 |
| `[source] use_charging_lut_release_gate` | logical | `false` | - | surface charging LUT を tool の `--charging-lut` または `[charging] surface_charging_lut` で明示したときに、surface face ID で `Q_eq_release` を引き、`Q_eq_release > Q_crit_mean` の bin だけを許可する。LUT には全 surface face の行が必要。 |
| `[source_geometry] method` | string | `"area_stratified"` | - | release source geometry の選択。面積重みの代表点に粗視化する。 |
| `[source_geometry] max_sources` | integer | `8192` | count | release source 上限。正の整数が必要。surface face 数がこの値以下なら全 face をそのまま使う。 |
| `[launch] speed` | real | `0` | m/s | 簡易 release speed。 |
| `[launch] charge` | real | `0` | C | 簡易 launch charge。 |
| `[launch] use_beach_q_crit_charge` | logical | `true` | - | BEACH history がある場合、`Q_crit_mean` を release 初期電荷として使う。無効時または `Q_crit_mean` が無い場合は `charge` / `charge_distribution` を使う。 |
| `[launch] speed_distribution` | string | - | - | `"lognormal"` 等の速度分布。 |
| `[launch] speed_mean`, `speed_sigma_ln` | real | - | m/s, - | lognormal speed parameter。 |
| `[launch] charge_distribution` | string | - | - | `"normal"` 等の charge 分布。 |
| `[launch] charge_mean`, `charge_std` | real | - | C | charge distribution parameter。 |
| `[launch] direction` | string | `"surface_normal"` | - | launch direction model。 |
| `[launch] direction_theta_rms_deg` | real | `0` | degree | cone direction の角度幅。 |
| `[launch] direction_theta_bin_edges`, `direction_phi_bin_edges`, `direction_pdf` | arrays | - | rad, rad, - | histogram direction model の bin edges と PDF。 |
| `[launch.<model>.speed] distribution` | string | - | - | 実行時 sampling 用 speed model。`"constant"`, `"lognormal"`, `"energy_exponential"`, `"maxwell_speed"`, `"maxwell_flux"`, `"histogram"`。 |
| `[launch.<model>.speed] value` | real | - | m/s | `constant` speed。 |
| `[launch.<model>.speed] mean`, `sigma_ln` | real | - | m/s, - | `lognormal` speed。`mean` は算術平均。 |
| `[launch.<model>.speed] mean_speed`, `v_th` | real | - | m/s | `energy_exponential`, `maxwell_speed`, `maxwell_flux` の代表速度。`v_th` 指定時は thermal speed を優先。 |
| `[launch.<model>.speed] bin_edges`, `pdf` | arrays | - | m/s, - | `histogram` speed。 |
| `[launch.<model>.angle] distribution` | string | - | - | 実行時 sampling 用 angle model。`"surface_normal"`, `"cone"`, `"cosine_power"`, `"histogram"`。 |
| `[launch.<model>.angle] power` | real | `1` | - | `cosine_power` の指数。`power = 1` は Lambertian に相当する。 |
| `[launch.<model>.angle] theta_rms_deg` / `direction_theta_rms_deg` | real | `0` | degree | `cone` angle の RMS 幅。 |
| `[launch.<model>.angle] theta_bin_edges`, `phi_bin_edges`, `pdf` | arrays | - | rad, rad, - | `histogram` angle。 |
| `[launch.local_selector] kind` | string | `"none"` | - | `"none"`, `"illumination_flag"`, `"solar_incidence_angle"`。surface の局所日照条件で model を切り替える。 |
| `[launch.local_selector] illuminated_values`, `shadow_values` | integer[] | `[1]`, `[0]` | - | `illumination_flag` 用。`illuminated` / `shadow` model が定義されていれば各 face に割り当てる。 |
| `[[launch.local_selector.angle_bins]] max_angle_deg`, `model` | real / string | - | degree / - | `solar_incidence_angle` 用。小さい `max_angle_deg` から順に最初に一致した model を使う。 |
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
| `inputs/field_snapshot.h5` | `drift tool import-mpiemses <emses-root>` | Python / prepare / Fortran | SI 単位へ変換済みの場、surface、finbound primitives、metadata。 |
| `products/charging_lut.h5` | `drift prepare`, `drift build` | Python / prepare | grid node ごとの `j_e`, `j_i`, optional `j_photo`, `j_total`, `psi_eq`, `tau_Q`, `equilibrium_status`, `solver_status`。 |
| `products/surface_charging_lut.h5` | `drift prepare`, `drift build` | release kernel builder | surface face ごとの release gate 用 current LUT。 |
| `products/release_kernels.h5` | `drift prepare`, `drift build` | Python / pipeline / Fortran | release source の位置・法線・代表面積、size bin ごとの release rate と launch distribution。BEACH 由来でも設定モデル由来でも同じ canonical product になる。 |
| `prepare/release_kernels/work/case_*/beach_charge_history.h5` | 外部 BEACH job | `drift tool build-release-kernels --beach ...` | representative BEACH case の charge history。 |
| `dust_output.h5` | `drift-sim` | analysis / plot | final active particles, flux, accumulation, diagnostics。 |

Fortran core は `field_snapshot.h5` の格子電場、surface mesh、finbound primitives、
`release_kernels.h5`、`charging_lut.h5`、combined `dust_output.h5` を直接扱えます。
release sampling は `release_kernels.h5` 内の source geometry を使うため、dense surface mesh には依存しません。
Python は import、scaffold、pre-simulation、解析、可視化を担当します。

## pipeline と解析 OML の prepare 設定

`[pipeline]` は prepare 専用宣言で、Fortran runtime の設定を置き換えない。
prepare/status/submit/build は宣言から DAG を導き、prepare/state.json に鮮度を記録する。
`pipeline`, `oml`, `vdist`, `vdist_velocity_range`, `beach_cases`, `jobs`, `sweep` は dotted sub-table と
array of tables を含めて Fortran が読み飛ばす。runtime section の未知キーは従来どおりエラー。

| 設定 | 型・既定 | 意味 |
|---|---|---|
| `[pipeline] level` | optional integer 0–3 | 情報用 preset ID。3 つの source 宣言を上書きしない。 |
| `[pipeline] fields` | `uniform` / `mpiemses` / `file` | 場の取得元。 |
| `[pipeline] charging` | `fixed` / `oml_maxwell` / `vdist` / `file` | 帯電 product の取得元。 |
| `[pipeline] release` | `model` / `beach` / `file` | 放出 product の取得元。 |
| `[pipeline] release_config` | string、既定 `"release_kernel.toml"` | config-relative な release builder 設定 path。 |
| `[jobs.vdist] launcher_template` | string、既定なし | vdist batch または command aggregate job の投入 command。submit --local 以外では必須。 |
| `[jobs.beach] launcher_template` | string、既定なし | BEACH case job の投入 command。submit --local 以外では必須。 |
| `[jobs.sim] launcher_template` | string、既定なし | base/case の drift-sim job の投入 command。run / sweep submit の --local 以外では必須。 |
| `[jobs.sim] run_prefix` | string、既定 `""` | job.sh 内で実行する MPI launcher。例: `srun --mpi=pmi2`。 |
| `[jobs.sim] executable` | string、既定 `"drift-sim"` | PATH 上の名前、絶対 path、または base drift.toml からの相対 path。 |
| `[oml] species` | `"auto"`（既定）/ `"manual"` または species table 配列 | auto は plasma.toml から全 species を導出。 |
| `[oml] species_mode` | `"auto"` / `"manual"` | `[[oml.species]]` と mode を併記するための別名。manual は指定テーブルだけを使う。 |
| `[oml] reference` | `"z_upper"`（既定）/ `"z_lower"` / `"domain"` | ambient species の phi_ref を求める面・領域の算術平均。 |
| `[oml] psi_grid` | optional real[] [V] | 有限かつ厳密昇順、2 点以上。既定は最大温度 [eV] の ±12 倍、257 点。 |
| `[oml] dust_photoemission` | `none` / `uniform` / `raycast` | 正の光電子電流密度・mesh・sun direction が揃う場合のみ既定 raycast、それ以外 none。 |
| `[[oml.species]] name`, `species_index` | 必須 string / optional 0-based integer | 名前または index で auto species を照合。 |
| `[[oml.species]] charge`, `mass`, `density` | real [C], [kg], [m^-3] | 新規/manual species は必須。q != 0、m > 0、n >= 0。 |
| `[[oml.species]] temperature_ev` または `thermal_speed` | real [eV] または [m/s] | 正の温度または v_t=sqrt(2kT/m)。両者の同時指定は不可。 |
| `[[oml.species]] drift_speed` | real、既定 0 [m/s] | 非負の速度の大きさ。 |
| `[[oml.species]] reference` | string または real [V] | 上記 3 種、`surface_mean`、または明示的な基準電位。放出 species の既定は surface_mean。 |
| `[[oml.species]] enabled` | boolean、既定 true | false なら電流和・psi_grid 範囲から除外。 |

宣言がない場合（部分宣言の未指定キーも同様）の後方互換推定は次の優先順。

- fields: `fields.emses_output_directory` が非空なら mpiemses、次に非空 field_snapshot があれば file、それ以外 uniform。
- charging: mode が未指定、fixed、explicit なら fixed。次に非空 charging_lut があれば file、それ以外 vdist。
- release: `source.release_kernels` が既存ファイルを指せば file、それ以外 model。

`PipelineDeclaration.from_config(dict, base_dir=...)` は release file の後方互換推定にも
指定基準を使う。省略時は current directory。prepare は drift.toml の directory を使う。
明示した `pipeline.charging="fixed"` と mode=equilibrium/relaxation/current_balance/stochastic の組合せはエラー。
非 fixed 宣言と mode=fixed は product の先行生成用として警告なく許容する。

TOML の同一キー制約により、次のように mode と override を書く。

```toml
[oml]
species_mode = "auto"
reference = "z_upper"

[[oml.species]]
name = "photoelectron"
species_index = 2
reference = "surface_mean"
enabled = true
```

数式・SI 導出・適用範囲は [charging_models.md](charging_models.md) を参照。

## release_kernel.toml の level 1 拡張

| 設定 | 値・既定 | 意味 |
|---|---|---|
| `[launch] charge_model` | `fixed` / `distribution` / `beach_q_crit` / `surface_equilibrium` | 明示値が旧キーより優先。fixed は charge、distribution は既存 charge_distribution の代表値、beach_q_crit は既存 BEACH Q_crit。 |
| `[launch] charge_model="surface_equilibrium"` | `charging.surface_charging_lut` 必須（tool は `--charging-lut`） | surface face 順 LUT から psi_eq(face) を読み、Q0=4 pi epsilon_0 a psi_eq。source face ごとに代表を作る。 |
| `[source] rate_model` | `uniform`（既定）/ `cos_incidence` / `illuminated` / `gaussian_xy` | model-only の放出率。順に一様、入射角の余弦の正部分、照射面のみ、水平面内のガウス分布。 |
| `[source] center_xy`, `sigma_xy` | 実数 2 要素ずつ [m] | `gaussian_xy` の中心座標と x, y 方向の標準偏差（正）。代表面中心の大域 SI 座標で評価する。同じ x, y の面には高さ・法線によらず同じ係数が掛かる。 |

charge_model 未指定時は既存の use_beach_q_crit_charge（既定 true）、次に明示的な
charge_distribution 等、最後に charge の順で推定する。BEACH 結果がなければ従来の
charge/charge_distribution の代表値へ fallback する。

surface_equilibrium は source face ごとに直接 LUT を参照し、BEACH assignment は使わない。
`/representatives/charge/value` は代表半径での電荷 [C]、追加の optional
`/representatives/charge/surface_potential` [nrep,nsize] は psi [V]。
この dataset があれば Python/Fortran sampler は抽出半径から電荷を再計算する。
存在しなければ従来の value を使う。radius_sampling=uniform/log_uniform は正の昇順
radius_edges を必要とする。

flux は **各 size bin の単位面積・単位時間当たり**の放出率であり、総個数への再正規化はしない。
`J_emit=flux*rate_factor`、`source_weight=1`、総 rate は
`sum_face,size(J_emit*source_weight*source_area)`。source_area は粗視化した代表面積を含む。
cos_incidence の角度は radians。illuminated は flag が厳密に 1 の面だけを使う。
gaussian_xy の係数は `exp(-0.5 * (((x-cx)/sx)^2 + ((y-cy)/sy)^2))`。
狭い放出域を扱うときは面中心の間隔が幅を解像するよう mesh と `max_sources` を選ぶ。
BEACH history と非 uniform rate_model の併用はこのフェーズではエラーとする。


## 外部 job launcher と生成 product の整合

```toml
[pipeline]
level = 2
fields = "mpiemses"
charging = "vdist"
release = "model"
release_config = "release_kernel.toml"

[jobs.vdist]
launcher_template = "tssrun -p <partition> -t 1:00:00 --rsc p=1:t=8:c=8 bash {job_sh_q}"

[jobs.beach]
launcher_template = "sbatch {job_sh_q}"
```

`<partition>` は実際の partition に置換する。launcher placeholders は `{job_sh}`（script の絶対 path）、
`{job_sh_q}`（shell quote 済み）、`{job_dir}`, `{job_dir_q}`, `{name}`。
command_template は job 内の solver command、launcher_template はその job の投入 command。
空 launcher は未設定扱いで、submit --local を除いて設定例付きのエラーになる。

新 workflow で non-file charging/release を宣言するときは runtime path も
`charging_lut = "products/charging_lut.h5"`、必要なら
`surface_charging_lut = "products/surface_charging_lut.h5"`、
`release_kernels = "products/release_kernels.h5"` に揃える。init が設定する。
異なる場合は prepare が修正行を表示し、自動書換えはしない。
持込 file source は任意 path の HDF5 schema を検証する。

level 0 の uniform/model は builder の surface 入力として小さな平面 snapshot を生成する。
宣言、鮮度、job directory の詳細は [pipeline.md](pipeline.md)、通常手順は [usage.md](usage.md)。

## sweep と jobs.sim

`[sweep]` は prepare 専用です。`pipeline.release="model"` の base workspace を先に
prepare/build し、field と charging product を fresh にしてから使います。

| 設定 | 型・既定 | 意味 |
|---|---|---|
| `[sweep] name` | 必須 string | `sweeps/<name>` の名前。英数字で始まり、英数字・`_`・`-` のみ。 |
| `[sweep] mode` | `"grid"`（既定）/ `"zip"` | 直積、または等長リストの位置ごとの組み合わせ。 |
| `[sweep.parameters] "release.<path>"` | 非空の値リスト | release_kernel.toml の既存キーまたは builder が認識するキー。 |
| `[sweep.parameters] "drift.<path>"` | 非空の値リスト | drift.toml の既存キーまたは runtime schema の既知キー。 |

parameter 名は dotted key 全体を引用します。値の代わりに table を置くことはできません。
未知キー、型・schema 範囲の誤り、zip の長さ不一致はキー名とともに拒否します。
同一の組み合わせは 1 case にまとめます。リストの追加・並べ替えでは既存 case の番号と
生成物を再利用し、削除した組み合わせは保存したまま現在の一覧から外します。

共有 product と workflow を保つため、`drift.fields`, `drift.charging`, `drift.pipeline`,
`drift.oml`, `drift.vdist*`, `drift.jobs*`, `drift.sweep`, `drift.domain`,
`drift.photoemission`, `drift.beach_cases` 以下は指定できません。
`drift.source.release_kernels`, `drift.output.directory`, `drift.output.hdf5` も case ごとに
管理するため指定できません。release 設定が追加の surface LUT を必要とする場合は、
base の release 設定でその LUT を有効にして prepare/build を完了してください。

case の field/charging/plasma path は共有 product の絶対 path、release kernel と output は
case 固有です。`jobs.sim` の launcher は `{job_sh}`, `{job_sh_q}`, `{job_dir}`,
`{job_dir_q}`, `{name}` を展開できます。空白を含む path には `_q` 付き placeholder を使います。
`run_prefix` は確保済み資源内の実行、`launcher_template` はその job の投入に使います。
`--local` は launcher_template を省略して job.sh を直接実行するため、MPI/OhHelp build は
計算ノードの allocation 内で使ってください。`parallel.nodes` の積を MPI rank 数に合わせます。
tssrun/srun が起動した controller 内に srun を重ねると step の資源待ちになる場合があります。
外側で PMI2 環境を用意し run_prefix を空にする 1-rank 検証例は usage.md を参照してください。
job launcher は外側から受け取った有効な `PMI_FD` を子プロセスへ引き継ぎます。

base は `drift run`、case は `drift sweep submit` で投入します。`--dry-run` は投入せず
command を表示します。解析項目と生成物は [usage.md](usage.md#パラメータスイープ) を参照。
