# 使用方法

現時点の API は、実装・ビルド経路を確認するための最小例です。

```bash
fpm test
make
```

```python
from drift import Particle, advance_uniform

p = Particle(position=[0.0, 0.0, 0.0], velocity=[0.0, 1.0, 0.0])
p = advance_uniform(
    p,
    charge=1.0,
    mass=1.0,
    electric_field=[0.0, 0.0, 0.0],
    magnetic_field=[0.0, 0.0, 1.0],
    dt=1e-3,
)
```

SPEC.md の CLI 案に合わせ、仕様確定後は単一 step API ではなく次のような高水準
API と CLI を追加する予定です。

```python
from drift import Simulation

sim = Simulation.from_file("drift.toml")
sim.run()
sim.write("output/")
```

```bash
drift build-release-kernel \
  --field field_snapshot.h5 \
  --beach beach_charge_history.h5 \
  --charging-lut charging_lut.h5 \
  --config configs/example_release_kernel.toml \
  --output release_kernel.h5
drift inspect-release-kernel \
  --input release_kernel.h5 \
  --output release_kernel_summary.json
drift inspect-beach \
  --input beach_charge_history.h5 \
  --target-object-id 20 \
  --output beach_summary.json
drift build-field-table \
  --field field_snapshot.h5 \
  --output field_table.csv
drift inspect-field \
  --input field_snapshot.h5 \
  --output field_summary.json
drift build-surface-table \
  --field field_snapshot.h5 \
  --output surface_table.csv
drift build-vdist-jobs \
  --field field_snapshot.h5 \
  --targets surface \
  --output vdist_jobs.csv
drift build-vdist-runlist \
  --jobs vdist_jobs.csv \
  --output vdist_runlist.csv \
  --psi -5.0 --psi 0.0 --psi 5.0
drift run-vdist-runlist \
  --runlist vdist_runlist.csv \
  --log vdist_execution.csv
drift collect-vdist-currents \
  --runlist vdist_runlist.csv \
  --output vdist_currents.csv
drift inspect-charging-lut \
  --input charging_lut.h5 \
  --output charging_lut_summary.json
drift build-charging-table \
  --field field_snapshot.h5 \
  --charging-lut charging_lut.h5 \
  --release-kernel release_kernel.h5 \
  --output charging_table.csv
drift build-launch-table \
  --field field_snapshot.h5 \
  --release-kernel release_kernel.h5 \
  --config configs/example_drift.toml \
  --output launch_table.csv
drift run \
  --field field_snapshot.h5 \
  --charging-lut charging_lut.h5 \
  --release-kernel release_kernel.h5 \
  --config configs/example_drift.toml \
  --output dust_output.h5
drift run-fortran-pipeline \
  --config configs/example_drift.toml \
  --field field_snapshot.h5 \
  --charging-lut charging_lut.h5 \
  --release-kernel release_kernel.h5 \
  --output drift_output_h5 \
  --layout split
drift convert-fortran-output \
  --input-directory drift_output \
  --output drift_output_h5 \
  --layout split
drift analyze --input dust_output.h5 --output analysis/ --source-scale 0.5 --source-scale 2.0
drift inspect-output \
  --input dust_output.h5 \
  --output analysis/dust_summary.json \
  --source-scale 2.0
drift plot-surface \
  --input dust_output.h5 \
  --field field_snapshot.h5 \
  --quantity generated_count \
  --output analysis/generated_count.png
```

今後の本線は、Pythonがimport・管理を行い、シミュレーター本体はFortranで動かす構成です。
現時点のFortran runnerは `drift.toml` のサブセットを読み、一様場中で粒子を
連続注入し、粒子並列ループで時間発展してCSV診断を書きます。`[domain]` を
指定すると、周期軸は wrap、非周期軸から出た粒子は escaped として
`drift_diagnostics.txt` に境界別 count / charge を記録します。さらに
`[domain] grid_shape` に基づく暫定 `dust_flux.csv` に、個数密度、電荷密度、
solid volume fraction、個数/電荷/体積 flux を `cell,size_bin` ごとに書きます。
生成量は `generated_dust.csv` に `source_face` / `size_bin` ごとの
count / charge / volume と面積あたり flux として、domain 境界面で stick した dust の
count / charge / volume は `accumulation_map.csv` に保存します。
`collision.finbound_table` がある場合は、EMSES grid 座標の finbound primitive を
Fortran runner が `finbound%check_collision` で直接判定します。`collision.surface_table`
もある場合は、impact 位置を最近傍 surface face に写像し、地形 surface face ごとの
stick 蓄積を `accumulation_map.csv` に `face_id` / `size_bin` ごとに保存します。
`surface_table` 未指定時も finbound 衝突は `total_impact_rate` に入りますが、
face 別蓄積と source-to-sink は出ません。どちらも未指定時は 6 つの domain 境界面を
face とする暫定出力です。
`[dust] size_bins` / `radius_edges` / `size_weights` と
`radius_sampling = "bin_center" | "uniform" | "log_uniform"` を指定すると、
連続生成される各マクロ粒子の半径をサンプリングし、密度から質量を再計算して
体積 flux と蓄積体積に反映します。
Fortran runner の力モデルは現時点で `Q E + Q v x B + m g`、polarization、
image force、一様 ion drag、near-surface correction です。
`[forces] gravity = false` で重力を 0 にでき、3 成分ベクトルならその加速度を
使います。`electrostatic = false` で `Q E` だけを切れます。
`polarization = true` では `[forces] polarization_factor` と
`polarization_step` を使い、格子電場から `grad(|E|^2)` を有限差分評価します。
`image_force = true` では `collision.surface_table` の最近傍 triangle を
局所 grounded plane とみなし、surface 方向へ image force を加えます。
Fortran runner では `collision.surface_table` が必須です。
`ion_drag = true` では `[ion_drag]` の `ion_density`, `ion_velocity`,
`ion_mass` または `ion_mass_amu`, `coefficient`, `thermal_speed` を使います。
`near_surface = true` では `collision.surface_table` の `surface_charge_density` と
`[near_surface] debye_length` または `cutoff_distance` を使います。
`source.launch_table = "launch_table.csv"` を指定すると、
`drift build-launch-table` が canonical `field_snapshot.h5` と
`release_kernel.h5` からサンプルした発射位置・速度・半径・電荷・weight_rate を
Fortran runner が順に注入します。`weight_rate` は Fortran 側で `dt` を掛けて
各マクロ粒子の重みに変換します。
`fields.field_table = "field_table.csv"` を指定すると、
`drift build-field-table` が `field_snapshot.h5` の補間器でサンプルした
`Ex/Ey/Ez` を Fortran runner が三線形補間して使います。これは HDF5 直読みを
入れるまでの橋渡しで、Yee 格子の成分 offset は Python 側の table 生成時に
反映されます。
`collision.finbound_table = "finbound_table.csv"` を指定すると、
`drift build-finbound-table` が `plasma.toml` から正規化した EMSES grid 座標の
finbound primitive を Fortran runner に渡し、`finbound%check_collision` を
一次衝突判定に使います。
`collision.surface_table = "surface_table.csv"` を指定すると、
`drift build-surface-table` が `field_snapshot.h5` の surface triangles を
Fortran runner に渡します。`finbound_table` がある場合は蓄積・image/near-surface・
photoemission・可視化用の派生 mesh として使い、無い場合は従来通り
segment-triangle 交差を `stick` 衝突として扱います。
同じ surface table の `illumination_flag` と `solar_incidence_angle` は、
Fortran runner の `[photoemission] explicit_charging = true` でも使い、
`dQ = dt * current_density * pi*a^2*cos(theta)` を加えます。
`charging.charging_table = "charging_table.csv"` を指定すると、
`drift build-charging-table` が `charging_lut.h5` から生成した
`Q_eq`, `psi_eq`, `tau_Q` を Fortran runner が読み、
`[charging] mode = "equilibrium"` または `"relaxation"` で粒子電荷を更新します。
`drift run-fortran-pipeline` は、`field_snapshot.h5`, `release_kernel.h5`,
`charging_lut.h5` からこれらの CSV bridge table を staging directory に生成し、
生成済み `drift.toml` で Fortran runner を実行したあと、CSV/text 出力を HDF5 に
変換します。`drift.toml` 側では `[fields] field_snapshot`,
`[source] release_kernel`, `[charging] charging_lut` からも入力パスを拾えます。
`[fields] plasma_toml` または `[mpiemses] plasma_toml` がある場合は
`finbound_table.csv` も staging し、`collision.finbound_table` を上書きします。
`drift prepare --config drift.toml --output prepare/` は prepare phase の
`prepare_manifest.json` を作ります。`--execute` を付け、`--field`,
`--charging-lut`, `--release-kernel` が揃っていれば Fortran runner 用の
`field_table.csv`, `finbound_table.csv`, `surface_table.csv`, `launch_table.csv`, `charging_table.csv`
まで生成します。`charging_lut.h5` がまだ無い場合は、`--vdist-targets`
(`grid`, `surface`, `both`) に従って `vdist_jobs.csv` を作り、外部
vdist-solver-fortran で current-phi/charging LUT を作る候補点を記録します。
同時に `vdist_runlist.csv` と target ごとの `vdist_work/job_*/input.json` も作り、
`[vdist] command_template` または `--vdist-command-template` があれば `{input_json}`,
`{output_csv}`, `{target_id}` などを展開した実行コマンドを各行へ保存します。
`--vdist-targets both` では飛翔中の粒子帯電に使う grid LUT と、BEACH 由来の
surface release gate に使う surface LUT を分け、`vdist_grid_jobs.csv`,
`vdist_grid_runlist.csv`, `vdist_grid_currents.csv`, `charging_lut.h5` と
`vdist_surface_jobs.csv`, `vdist_surface_runlist.csv`, `vdist_surface_currents.csv`,
`surface_charging_lut.h5` を生成します。`[charging] surface_charging_lut` または
`--surface-charging-lut` で既存の surface LUT を渡すこともできます。
vdist-solver-fortran 本体は確率密度 solver の API を返すため、電位掃引と
電流積分を行う外部ラッパー側で `output_csv` に current table を書く想定です。
`drift prepare --execute --run-vdist` は、その command template から
`run-vdist-runlist`, `collect-vdist-currents`, `import-vdist-currents` を続けて実行し、
`vdist_execution.csv`, `vdist_currents.csv`, `charging_lut.h5` を prepare directory に
生成します。`both` の場合は grid/surface それぞれの runlist/current/LUT に分かれます。
`--run-vdist` には `[vdist] command_template` または `--vdist-command-template` が必要です。
`[vdist_velocity_range]` を指定すると、prepare は `vdist_jobs.csv` の各 target に
energy bound + quantile margin で推定した `velocity_range_json` を入れます。
`build-vdist-runlist` はこれを target JSON の `velocity_range` として展開するため、
外部 vdist wrapper は species ごとの `speed_min`, `speed_max` を読めます。
`drift run-vdist-runlist` は runlist の `command` 列を job の `workdir` で実行し、
`vdist_execution.csv` に return code を記録します。command が空の行は skip 扱いです。
各 job の `output_csv` が揃ったら
`drift collect-vdist-currents --runlist vdist_runlist.csv --output vdist_currents.csv`
で `node = job_id` の dense な current table に集約できます。
外部 vdist 結果が `node` または `target_id`, `psi`, `j_e`, `j_i` の CSV として
揃ったら、`drift import-vdist-currents --input vdist_currents.csv --output charging_lut.h5`
で canonical `charging_lut.h5` に変換できます。
`drift inspect-charging-lut` は `charging_lut.h5` の node 数、psi grid 範囲、
電子/イオン/正味電流密度の範囲、`tau_Q` / `psi_eq` / 統計誤差の有無を
JSON と stdout に出します。
`--mpiemses-output` と `--plasma-toml` を渡すと DRIFT 側で
可能な MPIEMSES3D output import を manifest に含めます。`--beach` と
`--release-config` を渡すと、BEACH charge history から `release_kernel.h5`
を生成し、そのまま launch table へつなげます。surface LUT がある場合は
release kernel の charging gate に surface LUT を優先して使い、無い場合だけ
通常の `charging_lut.h5` を使います。vdist-solver や BEACH 本体の
実行は、DRIFT 側の command template で実行できる部分を除き、外部 pending step
として記録し、生成済み product を渡して次段へ進める設計です。
`drift.toml` に `[beach_cases] representative_count = N` を入れると、
prepare は `beach_case_plan.csv` と `release_kernel_assignment.csv` を生成します。
現実装は surface face の局所場、法線、面積、照射条件、surface vdist current summary
から代表 face を deterministic farthest-point で選び、非代表 face は距離重みで
代表 case に割り当てます。`--beach-representative-count` は TOML の値を一時的に
上書きします。
`[beach_cases] velocity_distribution = "surface_velocity_distribution.h5"` がある場合は、
`pdf(face, v_n, v_t, phi)` または `pdf(face, v_n, v_t1, v_t2)` を法線まわり回転不変な
axisymmetric distribution に変換し、Hellinger/Jensen-Shannon/L2 距離で代表点を
選びます。平らな周期粒子層 model では、この axisymmetric 距離を既定として使います。
`drift inspect-prepare --input prepare/prepare_manifest.json` は manifest の
step 数、status 別の件数、pending/missing step、主要出力ファイルの存在確認を
JSON と stdout に出します。
`drift convert-fortran-output` は Fortran runner の CSV/text 出力を
`dust_trajectories.h5`, `dust_flux.h5`, `accumulation_map.h5`,
`drift_diagnostics.h5` または combined `dust_output.h5` に変換します。
Fortran raw 出力の `accumulation_map.csv` に `size_bin` がある場合は、
`surface_accumulation/*` を SPEC と同じ `[face, size_bin]` 配列として保存し、
`source_to_sink_matrix.csv` があれば `/surface_accumulation/source_to_sink_matrix`
へ渡します。

```bash
fpm run drift_run -- configs/example_drift.toml
python -m drift.cli run-fortran --config configs/example_drift.toml
```

MPIEMSES3D 出力は `drift import-mpiemses` で DRIFT の canonical
`field_snapshot.h5` に変換できます。ダスト粒子に作用する電場は
MPIEMSES3D の総電場 `ex00_*.h5`, `ey00_*.h5`, `ez00_*.h5` をそのまま使います。
ただし Yee 格子上の定義位置として、import時に `Ex` は x 方向、`Ey` は y 方向、
`Ez` は z 方向へそれぞれ `+0.5 dx` の補間オフセットを付けます。
`plasma.toml` を渡すと `[ptcond] boundary_type` / `boundary_types` /
`[[ptcond.boundaries]]` から地形メッシュを作り、raycast 光電子設定があれば
照射フラグと入射角も面に付与します。
座標は MPIEMSES3D の grid coordinate のまま扱うため、`zssurf = 200` は
DRIFT の dust-sim でも `z = 200` の衝突面になります。
MPIEMSES3D の finbound boundary registry に合わせて `flat-surface`,
legacy `*-hole`, `plane-with-circle-hole`, `rectangle(-corners)`, `cuboid`,
`sphere`, `circle*`, `cylinder*`, `open-cylinder*`, `disk*`,
`plane-with-circle*` を読みます。`plane-with-circle*` は計算 domain に切った
穴あき平面として近似し、`open-cylinder*` は上下 cap なしの側面 mesh として読みます。
これらの finbound boundary が無い場合は、Format v2 の `[[ptcond.objects]]` から
`geotype = 0/1` の直方体、`2` の円柱、`3` の球を暫定 surface mesh として
import します。
`[system] field_boundary_mode` / `nfbnd` 由来の周期軸は `periodic_axes` として
保存され、Python MVP の trajectory integrator では周期軸だけ外へ出た粒子を
反対側へ wrap し、非周期軸へ出た粒子だけを escaped として記録します。

```bash
drift import-mpiemses \
  --output-directory MPIEMSES3D_OUTPUT \
  --plasma-toml plasma.toml \
  --output field_snapshot.h5
```

`rho` / `rhobkac*` の電荷密度成分は診断用に読める場合だけ保存します。不要な場合は
`--skip-charge-components` を付けると、`ex/ey/ez/phisp` と地形だけをimportします。
`drift inspect-field` は `field_snapshot.h5` の grid shape、Yee offset、
周期軸、boundary mode、surface 要素数、charge component の有無と合計を
JSON と stdout に出します。

現在の `drift run` は SPEC v0.1 MVP の最小経路として、次の入力を要求します。

```bash
python -m drift.cli run \
  --field field_snapshot.h5 \
  --charging-lut charging_lut.h5 \
  --release-kernel release_kernel.h5 \
  --config configs/example_drift.toml \
  --output dust_output.h5
```

実装済み検証ケースはまとめて実行できます。

```bash
python -m drift.cli validate --case all
```

実装済みの範囲は、定常帯電 `Q_eq(x)`、`Q E + m g` の trajectory integration、
triangle surface collision、stick model、trajectory / accumulation /
diagnostics の HDF5 出力です。`drift analyze` は combined `dust_output.h5` と
split output directory のどちらも読み、`summary.txt` に加えて
`escape_boundaries.csv`, `flux_totals.csv`, `generated_surface.csv`,
`impact_surface.csv`, `source_to_sink.csv` を書きます。
Python からは `from drift import Drift` で同じ combined/split output を開けます。
`Drift(path).diagnostics()`, `particles()`, `trajectory(particle_index=...)`,
`flux_totals()`, `surface_accumulation()`, `source_to_sink(nonzero=True)`,
`generated_surface(nonzero=True)`, `impact_surface(nonzero=True)`,
`surface_totals()`, `source_scaling([0.5, 2.0])`, `escape_boundaries()` で
主要な HDF5 product と線形 source scaling に直接アクセスできます。
`drift analyze --field field_snapshot.h5` を渡すと、surface CSV に face center、
area、normal も付与します。
`drift inspect-output` は同じ accessor で diagnostics、particle 数、flux totals、
surface totals、escape boundary、source scaling を JSON と stdout に出します。
`drift analyze --source-scale S` を指定すると、test particle 線形性を使って
diagnostics、flux 合計、surface accumulation 合計を再計算なしに倍率 `S` へ
換算した `source_scaling.csv` も出力します。平均飛翔時間や平均速度などの
平均量は invariant として保持し、emission / impact / escape / flux /
accumulation の総量は linear としてスケールします。
`drift plot-surface` は `field_snapshot.h5` の surface face center 上へ
`generated_count`, `impact_flux`, `sticking_charge` などの surface accumulation
量を描き、PNG に保存します。`--size-bin` を省略すると size bin 方向に合算します。

出力では、`dust_flux` の `Gamma_x/Gamma_y/Gamma_z` を個数フラックスとして保存し、
電荷を掛けたフラックスは `dust_charge_flux/Jx/Jy/Jz` に分けて保存します。
粒子固体体積 `4*pi*a^3/3` で重み付けしたフラックスは
`dust_volume_flux/Vx/Vy/Vz` に保存します。`dust_density/n_d` は滞在個数密度、
`dust_density/rho_q` は対応する電荷密度、`dust_density/solid_volume_fraction`
は dust の固体体積占有率です。Fortran raw 出力から変換した flux product は
`[i,j,k,size_bin]` 形状で、連続注入粒子の `/particles/source_time` も保持します。
表面側は `surface_accumulation` に、生成分布 `generated_*`、衝突・付着した
dust の個数 `impact_count` / `sticking_count`、蓄積電荷量 `impact_charge` /
`sticking_charge`、体積量 `impact_volume` / `sticking_volume`、面積で割った
各種 flux を保存します。消失境界に出た粒子は
`diagnostics/escape_boundary_count` と `escape_boundary_charge` に
`x_min, x_max, y_min, y_max, z_min, z_max, unknown` の順で記録します。

飛翔中帯電は `[charging] mode = "equilibrium"` と
`[charging] mode = "relaxation"`、`[charging] mode = "explicit"` に対応しています。
`relaxation` は `charging_lut.h5` の `tau_Q` を使い、
`dQ/dt=(Q_eq-Q)/tau_Q` で更新します。`explicit` は現在の電荷を保ち、
`[photoemission] explicit_charging = true` のとき、MPIEMSES3D の
`ray_zenith_angle_deg` / `ray_azimuth_angle_deg` または `vdthz` / `vdthxy`
由来の太陽方向で地形遮蔽を判定し、照射時だけ
`dQ = dt * current_density * A` を加えます。`A` はダスト半径の投影面積で、
source face が分かる場合は入射角の `cos` で補正します。
`[forces] electrostatic = false` で `Q E` を切れます。
`[forces] polarization = true` では導体球近似の
`2*pi*eps0*a^3*polarization_factor*grad(|E|^2)` を Python trajectory に加えます。
`[forces] image_force = true` では最近傍 surface triangle を局所 conducting plane とみなす
`q^2/(16*pi*eps0*d^2)` の image force を surface 方向へ加えます。
`[forces] ion_drag = true` では `[ion_drag] ion_density`,
`ion_velocity`, `ion_mass` または `ion_mass_amu` を使い、一様背景イオン流の
暫定 momentum-flux drag を Python trajectory に加えます。
`[forces] near_surface = true` では `[near_surface] debye_length` または
`cutoff_distance` を使い、最近傍 surface triangle の `surface_charge_density` を
局所平面電荷として扱う近接補正を Python trajectory に加えます。
Fortran runner は現時点で `Q E + Q v x B + m g`、polarization、image force、
一様 ion drag、near-surface correction を実装しています。

`release_kernel.h5` の分布表現は、速度・電荷の `constant` / `histogram`、
速度の `lognormal`、電荷の `normal`、方向の `surface_normal` / `cone` /
`histogram` に対応しています。
`drift build-release-kernel` では `[launch] speed_bin_edges/speed_pdf`、
`charge_distribution = "normal"`、`direction = "cone"` と
`direction_theta_rms_deg` などを指定して、これらの分布を直接生成できます。
粒径はまず `J_emit[face, size_bin] * A_face` で size bin を選びます。
既定では bin 代表半径 `radius[size_bin]` を使いますが、`radius_edges` と
`radius_sampling = "uniform"` または `"log_uniform"` を release kernel に入れると、
選ばれた bin 内で半径をサンプリングします。

`drift validate --case all` は、重力のみの ballistic trajectory、一様電場/磁場の
解析解 trajectory、OML 風 lookup table の charging equilibrium、release
sampling、surface collision、charge relaxation、polarization / image / ion drag /
near-surface correction、source scaling、flux conservation、accumulation map、
prepare pipeline、canonical HDF5 schema smoke validation を
確認します。

`[collision] mode` は MVP では `stick` のみ実装済みです。`rebound` や
`fragmentation` などは仕様上の将来拡張として残し、指定時はエラーにします。

`drift build-release-kernel` は `--beach` を渡すと
`beach_charge_history.h5` または BEACH output directory から target charge
history を読みます。target は `target_object_id` または `target_object_name`
で指定でき、release kernel の `/release/diagnostics/t` と
`/release/diagnostics/Q_target` に保存します。BEACH output directory の場合は
BEACH の Python API `load_fortran_result` を優先し、API が無い環境では
`charge_history.csv`, `mesh_triangles.csv`, `mesh_potential.csv` を直接読みます。
`drift inspect-beach` は同じ reader を使い、snapshot 数、mesh 要素数、総電荷、
target object charge の summary を JSON と stdout に出します。
`[adhesion] model = "vdw_work"` では `_handoff/adh.md` の付着モデルを使い、
pull-off force `F_adh_mean` と付着仕事 `W_adh_mean` も diagnostics に保存します。
MVP の z-sweep は、target mesh 自身を self-force から除外し、frozen mesh charge
から `W_elec_time`, `W_elec_mean`, `W_barrier_mean`, `Q_crit_mean`,
`t_charge_mean`, `W_release_mean`, `launch_probability`, `release_margin`,
`v0_mean` を出します。`[monte_carlo] n_samples > 0` の場合は
`[peeling]`, `[energy_partition]`, `[overcharge]` をサンプルして
`v0_samples`, `release_sample_weight`, `J_emit_charging_weight` も保存します。
既定では `--beach` 使用時の `J_emit` は charging-time weight でスケールされ、
不要な場合は `[source] use_beach_charging_time = false` を指定します。
`--charging-lut` も渡した場合は surface face / size bin ごとの `Q_eq_release`
と `release_allowed_by_charging_lut` を diagnostics に保存します。さらに
`[source] use_charging_lut_release_gate = true` を指定すると、
`Q_eq_release > Q_crit_mean` の face / size bin だけ `J_emit` を残します。
`drift inspect-release-kernel` は face/size bin 数、`J_emit` と半径範囲、
distribution 種別、diagnostics 名と shape/range を JSON と stdout に出します。
`--field field_snapshot.h5` を渡すと、runtime sampling と同じ
`sum(J_emit * source_weight * A_face)` の面積込み総放出率を
`total_source_strength` として出します。`--field` が無い場合は、面積を含まない
`total_source_strength_density` だけが数値になります。

`configs/example_drift.toml` の `[output] layout = "split"`、または
`--output` に拡張子なしのディレクトリを渡すと、SPEC の出力名に合わせて
`dust_trajectories.h5`, `dust_flux.h5`, `accumulation_map.h5`,
`drift_diagnostics.h5` を書きます。既定の `combined` では単一の
`dust_output.h5` に同じ group をまとめます。
