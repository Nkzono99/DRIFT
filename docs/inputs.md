# 入力仕様

詳細仕様は [../SPEC.md](../SPEC.md) を一次ドラフトとします。本線の実行設定は
`drift.toml` とし、Fortran runner が時間刻み、場、ダスト生成、出力設定を読みます。
Python 層は SPEC の `field_snapshot.h5`, `charging_lut.h5`, `release_kernels.h5` を読み、
Fortran runner 用の CSV bridge、外部データ準備、HDF5 変換、解析に使います。
HDF5 有効ビルドの Fortran runner は `field_snapshot.h5` の格子電場を直接読むこともできます。
実装済みモデル別のパラメータ一覧は [implemented_models.md](implemented_models.md)
を参照してください。
キーごとの型、既定値、読み手、単位は [Parameters.md](Parameters.md) にまとめます。
`beach_charge_history.h5` または BEACH の Fortran output directory は、
target 総電荷、frozen mesh charge による簡易 z-sweep 静電仕事、
`Q_crit_mean` / `t_charge_mean` / `launch_probability` の初期診断に使います。
`[monte_carlo] n_samples > 0` の release kernel 生成では、付着・剥離・
energy partition・overcharge の不確かさをサンプルし、速度分布と
charging-time weighted `J_emit` も作ります。

MPIEMSES3D 連携として、DRIFT simulation root で
`drift import-mpiemses <emses-root>` を実行すると、`ex/ey/ez/phisp/rho` と
`rhobkac*` 系 HDF5 を自動探索し、`inputs/field_snapshot.h5` を作ります。力計算には
`ex/ey/ez` の総電場を使い、Yee 格子の成分配置として `Ex/Ey/Ez` に
各軸方向 `+0.5 dx` の補間オフセットを保存します。`rho` と
`rhobkac*` が両方ある場合、`space_charge_density = rho - sum(rhobkac*)`、
`accumulated_charge_density = sum(rhobkac*)` として蓄積電荷と空間電荷を分けます。
`plasma.toml` の `[system] field_boundary_mode` / `nfbnd`、
`particle_boundary_mode` / `npbnd`、`potential_boundary_mode` / `mtd_vbnd` も読み、
周期軸は `field_snapshot.h5` の grid attributes に `periodic_axes` として保存します。
Fortran runner では `drift.toml` の `[domain] periodic_axes` を使い、周期軸方向の
domain exit は wrap、非周期軸方向の domain exit は escape として扱います。
`field_snapshot.h5` に任意の `Bx/By/Bz` がある場合でも、現状の Fortran runner は
`Ex/Ey/Ez` と `[fields] magnetic` の一様磁場を使います。
`plasma.toml` の `[ptcond] boundary_type`、`boundary_types`、
`[[ptcond.boundaries]]` からは MPIEMSES3D の finbound boundary registry に
合わせて 2 種類の product を作ります。一次 product は
`finbound_table.csv` で、EMSES の grid coordinate のまま finbound primitive を
保持し、Fortran runner が `finbound%check_collision` で直接使います。
派生 product は `field_snapshot.h5` 内の surface mesh と `surface_table.csv` で、
蓄積 map、source-to-sink、image/near-surface、photoemission、可視化に使います。
`nx/ny/nz` は `0..nx`, `0..ny`, `0..nz` の domain、`zssurf` や hole/object の
座標も同じ grid index として扱います。対応済みの surface/object は
`flat-surface`, `rectangle-hole`, `dent-rectangle-hole`, `cylinder-hole`,
`hyperboloid-hole`, `ellipsoid-hole`, `plane-with-circle-hole`, `rectangle`,
`rectangle-corners`, `cuboid`, `sphere`, `circle*`, `cylinder*`,
`open-cylinder*`, `disk*`, `plane-with-circle*` です。DRIFT は
MPIEMSES3D と同じ形状パラメータを読みます。curved surface や
`plane-with-circle*` は可視化・蓄積用 mesh では分解近似になりますが、
Fortran runner の衝突判定は `finbound_table.csv` が指定されていれば
mesh 近似ではなく finbound primitive を使います。
finbound boundary が無い場合は Format v2 の
`[[ptcond.objects]]` を fallback として読み、`geotype = 0/1` の直方体、
`2` の円柱、`3` の球を surface mesh に変換します。

- simulation: 時間刻み、最大 step、出力間隔、再スタート設定。
- dust: 半径、密度、質量、電荷、サイズ分布、放出分布。
- fields: 一様場、格子場、外部シミュレーション出力の参照。`plasma_toml` と
  `emses_output_directory` を `drift.toml` から参照できるようにする。
- charging: 一定電荷、電流バランス、二次電子放出などの帯電モデル。
- boundaries: 計算領域、物体形状、衝突時の扱い。
- output: 軌道、衝突イベント、統計量、スナップショット。

DRIFT 出力では体積格子に個数 flux と電荷 flux を分けて保存し、表面格子には
生成 dust 分布、再衝突・付着した dust の個数、蓄積電荷量、source-to-sink 行列を
保存します。消失境界へ出た粒子は境界面ごとの count と charge として
diagnostics に記録します。

光電子 raycast は `[photoemission] plasma_toml = "plasma.toml"` または
`current_density`, `ray_zenith_angle_deg`, `ray_azimuth_angle_deg` の直接指定で
有効化できます。`explicit_charging = true` の場合、地形遮蔽と入射角を使い
`dQ = dt * current_density * A` を軌道計算中に加えます。

BEACH 連携の `[adhesion] model = "vdw_work"` は `_handoff/adh.md` に基づく
van der Waals 付着モデルです。`hamaker_constant`, `contact_distance`,
`cutoff_distance`, `roughness_factor`, `contact_geometry`, `contact_count`,
`peel_factor` から pull-off force と付着仕事を計算し、release kernel diagnostics
に保存します。
`drift build-release-kernels --beach` は、パスがディレクトリなら BEACH の
Python API `load_fortran_result` を優先し、API が無い環境では `summary.txt`,
`charges.csv`, `mesh_triangles.csv`, `charge_history.csv`, `mesh_potential.csv` を直接読みます。
パスが HDF5 ファイルなら DRIFT canonical `beach_charge_history.h5` として
読みます。target は `target_object_id` または `target_object_name` で指定できます。
BEACH output directory 由来の object name は、現状
`source_kind:template_kind:mesh_id` の生成名として扱います。

Fortran runner の現在のサブセットでは、`[time] dt/max_steps/output_interval/surface_detection_substep`、
`[fields] mode/electric/magnetic/plasma_toml/emses_output_directory`、
`[dust] radius/size_bins/radius_edges/size_weights/radius_sampling/density/mass/charge`、
`[forces] gravity/electrostatic/polarization/image_force/ion_drag/near_surface`、
`[source] flux/macro_particles_per_step`
と発生位置・速度、`[domain] lower/upper/periodic_axes`、`[output] directory/hdf5/raw_csv/particle_records`、
`[parallel] particle_parallel/mpi_particle_split` を扱います。`[domain]` を指定した場合、Fortran
runner は周期軸を wrap し、非周期軸から出た粒子を escaped として境界面ごとに
count と charge を診断に出します。dust grid 蓄積は `field_snapshot.h5` がある場合は
その grid に合わせ、無い場合は `[domain] grid_shape` を使います。HDF5 では
`/dust_density`, `/dust_flux`, `/dust_charge_flux`, `/dust_volume_flux` と
`/records/...` に個数密度、電荷密度、solid volume fraction、個数/電荷/体積 flux を
`x,y,z,size_bin` ごとに出します。debug CSV では `dust_flux.csv` に出します。生成量は
`generated_dust.csv` に `source_face` / `size_bin` ごとの count と面積あたり
flux として、stick 蓄積は surface table がある場合は
地形 face ごと、無い場合は domain 境界面ごとに `accumulation_map.csv` へ出します。
`surface_detection_substep` は `[time]` または `[collision]` に指定できます。
Fortran runner では step 線分を小区間化して最初の交差を採用します。
surface table がある場合の蓄積 CSV は `face_id` / `size_bin` ごとの行を持ち、
`mean_impact_velocity`、`mean_impact_charge`、別ファイル
`source_to_sink_matrix.csv` も出します。`drift convert-fortran-output` はこれらを
`/surface_accumulation` の `[face, size_bin]` 配列と source-to-sink 行列へ変換します。
`radius_sampling` が `uniform` または `log_uniform` の場合は
`radius_edges` の bin 内で半径をサンプリングし、`density` が正なら各粒子の
質量もその半径から再計算します。
Fortran runner の力は `Q E + Q v x B + m g`、polarization、image force、
一様 ion drag、near-surface correction で、
`gravity = false` は重力なし、`electrostatic = false` は `Q E` なしとして扱います。
`polarization = true` の場合は格子電場または一様電場から `grad(|E|^2)` を
有限差分評価します。
`image_force = true` の場合は `collision.surface_table` の最近傍 triangle を
局所 grounded plane とみなして surface 方向の image force を加えます。
Fortran runner では `collision.surface_table` が必須です。
`ion_drag = true` の場合は `[ion_drag]` の一様イオン流パラメータを使います。
`near_surface = true` の場合は surface charge density を局所平面電荷として扱います。
Fortran runner では `collision.surface_table` と `[near_surface] debye_length` または
`cutoff_distance` が必須です。
必須の table や length scale が不足する force option は、サイレントに無視せず
設定読込時にエラーにします。
また `source.launch_table` に CSV を指定すると、Python の
`drift build-launch-table` で `release_kernels.h5` からサンプルした surface-face
由来の launch 条件を Fortran runner に渡せます。CSV の `weight_rate` は
1 秒あたりのマクロ粒子 weight として扱い、Fortran 側で `dt` を掛けます。
`[parallel] mpi_particle_split = true` では、MPI runtime が有効な build なら
MPI communicator を初期化し、shared HDF5 の粒子 hyperslab 書き込みを使います。
MPI-HDF5 が無い場合や明示 rank/world 実行では、`output.directory/rank_000000`
形式の rank 別ディレクトリへ fallback します。各rankは `macro_particles_per_step` を
分担しますが、superparticle weight はglobalな `macro_particles_per_step` で割るため、
全rank合計で元の source flux になります。`drift convert-fortran-output` は
direct `dust_output.h5` があればそれを copy/split し、CSV rank 別出力では合算して
HDF5 product へ変換します。
HDF5 有効ビルドで `fields.field_snapshot` を指定し、`fields.field_table` を空にすると、
Fortran runner は `/grid/x,y,z,Ex,Ey,Ez` を直接読みます。HDF5 が無効な build では
この直接読み込みは無視され、一様場または CSV bridge を使います。
`fields.field_table` に CSV を指定すると、Python の `drift build-field-table` で
`field_snapshot.h5` からサンプルした格子電場を Fortran runner が三線形補間して
使います。両方ある場合は `field_table` が優先です。
`collision.finbound_table` に CSV を指定すると、Python の `drift build-finbound-table`
で `plasma.toml` から書き出した EMSES grid 座標の finbound primitive を
Fortran runner が読み、`finbound%check_collision` を一次衝突判定に使います。
`collision.surface_table` に CSV を指定すると、Python の `drift build-surface-table`
で `field_snapshot.h5` から書き出した surface triangles を Fortran runner が読みます。
`finbound_table` がある場合は impact face への写像と surface physics 用、
無い場合は従来互換の mesh 衝突判定用です。
`field_snapshot.h5` が `drift import-mpiemses` または `prepare --execute` で
作られている場合、この table の座標は MPIEMSES3D と同じ grid coordinate です。
surface table に保存された `illumination_flag` と `solar_incidence_angle` は
Fortran runner の `[photoemission] explicit_charging = true` でも使い、
照射されている source face では `dQ = dt * current_density * pi*a^2*cos(theta)` を
加えます。
`charging.charging_table` に CSV を指定すると、Python の
`drift build-charging-table` で `charging_lut.h5` からサンプルした
`Q_eq`, `psi_eq`, `tau_Q` を Fortran runner が使い、`equilibrium` または
`relaxation` 帯電を行います。
HDF5 有効ビルドの `drift-sim` は、`[fields] field_snapshot`,
`[source] release_kernels`, `[charging] charging_lut` から canonical product を
直接読みます。CSV bridge table は debug/fallback または個別検証用です。
`[vdist] psi_grid`, `command_template`, `workdir` は prepare phase の
`prepare/vdist/<target>/runlist.csv` 生成に使います。`command_template` では `{input_json}`,
`{output_csv}`, `{workdir}`, `{target_id}`, `{target_kind}` と、shell quote 済みの
`{input_json_q}`, `{output_csv_q}`, `{workdir_q}` を展開できます。
`build-vdist-runlist` は command template から job ごとの `job.sh` を生成します。
`drift run-vdist-runlist` はこの script を job ごとの `workdir` で実行し、
return code log を残します。
各 job の `output_csv` は `drift collect-vdist-currents` で `node = job_id` の
dense な current table に集約し、`drift import-vdist-currents` へ渡せます。
`field_snapshot.h5` は SI 単位ですが、`[vdist] input_unit_system = "emses"` の場合は
`jobs.csv` と `input.json` を生成する段階で座標、電位、電場、電荷密度、`psi_grid` を
EMSES 正規化単位に変換します。`plasma.toml` がある標準 workflow ではこの設定が既定です。
標準 workflow では `drift scaffold` で job ディレクトリを作り、外部 scheduler で
`job.sh` を実行したあと `drift build-kernels` で
`prepare/vdist/grid/charging_lut.h5` と
`prepare/vdist/surface/surface_charging_lut.h5` を生成します。
`drift pre-sim` は同じ処理を pre-simulation phase 内で続けて実行する補助コマンドです。
`[vdist_velocity_range]` を使うと、`prepare/vdist/<target>/work/job_*/input.json` の
`target.velocity_range` に次を入れます。

```text
v_max = sqrt(max(0, v_q^2 + 2*q*(phi_ref - phi_target)/m))
speed_max = v_max * (1 + margin_fraction) + margin_speed
```

`v_q` は既知境界速度分布の quantile speed です。`reference = "z_upper"` の場合、
`reference_phi_mode = "accelerating_extreme"` は正電荷では上端面の最大 `phi`、負電荷では
最小 `phi` を使い、速度範囲を保守的に広げます。
`--vdist-targets both` では MPIEMSES3D grid ごとの current-phi LUT を
`prepare/vdist/grid/charging_lut.h5` に、BEACH surface face ごとの release 判定用 LUT を
`prepare/vdist/surface/surface_charging_lut.h5` に分けて生成します。field/current/release kernel は
SI 単位の canonical product として扱い、MPIEMSES grid の node/face 対応だけを保ちます。
Fortran runner へ
渡すときだけ `field_table.csv`, `charging_table.csv`, `launch_table.csv`,
`finbound_table.csv` へ bridge します。`[charging] surface_charging_lut`
または `--surface-charging-lut` で既存の surface LUT を渡すと、
`drift build-release-kernels --beach` の `Q_eq_release` と
`release_allowed_by_charging_lut` は surface face index を使って評価されます。
`drift convert-fortran-output` は direct `dust_output.h5` をそのまま combined/split
product として扱えます。HDF5 無効 build や debug CSV 実行では Fortran CSV/text 出力を
SPEC 名の HDF5 product へ変換し、解析・可視化側が canonical layout を読めるようにします。
Fortran CSV に `source_time` と `size_bin` がある場合は、それぞれ
`/particles/source_time` と flux product の `[i,j,k,size_bin]` 次元として保持します。
surface table が無い場合の Fortran 蓄積出力は、6 境界面ベースの暫定形式です。
変換時は canonical diagnostics に合わせ、escape boundary の 7 番目 `unknown` を
ゼロ padding します。
格子場 HDF5 の Fortran 直接読み込みと combined `dust_output.h5` の直接書き込みは
`src/io/hdf5/drift_hdf5_io.F90` にあります。Python 変換は split product 化と CSV fallback 用です。

`[beach_cases] representative_count` を指定すると、prepare は
`prepare/release_kernels/beach_case_plan.csv` と
`prepare/release_kernels/release_kernel_assignment.csv` を出し、
`prepare/release_kernels/work/case_*/input.json` を作ります。
`[beach_cases] command_template` があれば `case_*/job.sh` も作ります。
`beach_case_plan.csv` は BEACH を実行すべき代表 face、`release_kernel_assignment.csv`
は全 face から代表 case への距離重みです。現段階では canonical HDF5 product ではなく
staging CSV です。`[beach_cases] velocity_distribution` に
`surface_velocity_distribution.h5` を渡すと、prepare は full velocity distribution を
法線まわり回転不変な axisymmetric distribution に落として距離を計算します。
受け付ける最小 HDF5 layout は `/surface_velocity_distribution/face_id` と
`/surface_velocity_distribution/pdf` です。`pdf` は `(face, v_n, v_t, phi)` か
`(face, v_n, v_t1, v_t2)`、または既に axisymmetric な `(face, v_n, v_t)` を想定します。
将来は `release_kernel_assignment.h5` に拡張します。

`configs/example_drift.toml` と `configs/example_release_kernel.toml` は
SPEC.md の設定例を元にした初期設定です。仕様が固まったら、この文書にキーごとの
単位、既定値、schema version を記録します。
