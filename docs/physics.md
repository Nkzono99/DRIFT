# 物理モデル・実装モデルリファレンス

DRIFT は forward のテスト粒子手法を基本にします。ダスト粒子は背景場に影響を
返さない粒子として扱い、軌道、衝突、統計量を後処理可能な形で記録します。
詳細な要求仕様は [../SPEC.md](../SPEC.md) を参照してください。この文書は現在の
実装済みアルゴリズム、物理モデル、主要パラメータ、検証ケースの対応をまとめた
唯一の物理モデルリファレンスです。


## 実装範囲

| 項目 | Python layer | Fortran runner | 主な実装 |
| --- | --- | --- | --- |
| 軌道積分 | prepare/解析のみ | leapfrog + Boris pusher | `src/physics/particles/drift_simulation_particles.f90`, `src/core/utils/drift_integrator.f90` |
| 格子電磁場 | HDF5 `field_snapshot.h5` を生成・検査 | `field_snapshot.h5` の E と設定 B を使用 | `drift/io/field_snapshot.py`, `src/io/hdf5/drift_hdf5_io.F90`, `src/physics/fields/drift_simulation_fields.f90` |
| 表面衝突 | `drift.io.mpiemses_geometry` で finbound primitives と surface mesh を作り、`field_snapshot.h5` に保存 | `field_snapshot.h5` の finbound primitives で `finbound%check_collision`、surface mesh も同 product から読む | `drift/io/mpiemses_geometry.py`, `drift/io/mpiemses.py`, `src/physics/collision/drift_finbound_collision.f90`, `src/physics/particles/drift_simulation_particles.f90` |
| 帯電 | charging LUT を生成・検査 | fixed, equilibrium, relaxation | `drift/io/charging_lut.py`, `src/io/hdf5/drift_hdf5_io.F90`, `src/physics/forces/drift_simulation_forces.f90` |
| 追加力 | パラメータと surface mesh を準備 | polarization, image, ion drag, near-surface | `src/physics/forces/drift_simulation_forces.f90` |
| BEACH release kernel | 実装済み | 代表 kernel と assignment を Fortran が sampling | `drift/release/`, `drift/prepare/release/kernel.py` |
| vdist prepare | grid/surface/both を実装済み | Python が LUT を生成 | `drift/prepare/workflow.py`, `drift/prepare/vdist/jobs.py` |

`drift import-mpiemses` は `emout.Emout(...).unit` と `plasma.toml` の
`[meta.unit_conversion] dx/to_c` から換算係数を作って、
EMSES 正規化単位の `ex/ey/ez/phisp/rho/rhobkac*` と geometry を SI 単位へ変換してから
canonical `field_snapshot.h5` に保存します。vdist が EMSES 単位で返した `psi,j_e,j_i,tau_Q`
は同じ単位 adapter で SI へ戻して
`charging_lut.h5` に保存します。vdist job 入力は SI の `field_snapshot.h5` から作りますが、
`plasma.toml` がある標準 workflow では vdist-solver-fortran 用に EMSES 単位へ戻して
`jobs.csv` / `input.json` を書きます。BEACH と `drift-sim` は SI の product だけを読みます。

Fortran は canonical `field_snapshot.h5` の格子電場を直接読めます。
本線の責務分担は、Python が prepare・変換・解析・可視化、Fortran が
粒子注入から時間発展までのシミュレーション本体です。Python の analysis backend と
Python 側の Fortran 実行 pipeline は削除済みで、dust simulation は `drift-sim` を直接起動します。

現状の DRIFT runner は、canonical HDF5 product と同じ SI 単位を内部状態にも使います。
ただし大規模 MPI/OhHelp 実行では、MPIEMSES3D の
`src/main/initialization/rescale.F90` と `m_unit_conversion.F90` に相当する
内部単位系 layer を導入する方針が自然です。MPIEMSES3D は
`epsilon_0 = 1`, reference `q/m = 1`, `dr = 1`, `dt = 2` の S-unit へ
入力を rescale し、I/O 境界で必要な単位へ戻します。DRIFT でも同様に、
入出力 product と設定は SI のまま保ち、runner 内部だけを grid/step 正規化単位へ
変換する設計を採ります。

この方針では、粒子位置は field grid の index 座標、速度は 1 step あたりの grid displacement、
電場・磁場・電荷・質量・電位・電流密度は一貫した係数で正規化します。OhHelp の
`oh_particle%x/y/z/vx/vy/vz` はすでにこの grid/step 正規化に近い表現なので、
OhHelp 実行時の source injection と active storage は `pbuf/pbase` へ寄せており、この正規化境界を
通して `t_DustParticle` の SI view と往復します。
一方で、`dust_output.h5`、text diagnostics、Python analysis、BEACH/vdist 連携は SI product を
標準境界として維持します。

現在は第一段階として `src/core/utils/drift_internal_units.f90` に grid/step unit の係数と
座標・速度の往復変換を実装しています。OhHelp codec はこの API を使って `t_DustParticle`
の SI state と `oh_particle` の grid-normalized state を変換します。次段階では force update、
field interpolation、charging update もこの単位層を通し、runner 内部を徐々に S-unit 側へ
寄せます。

Canonical `/particles/status` は SPEC の語彙
`active`, `escaped`, `impacted`, `stuck`, `terminated`, `failed` を受け付けます。
現在の Python/Fortran 実装は stick collision のみなので、表面に付着した粒子は
`stuck` として出力します。`impacted` は将来の non-sticking impact/rebound 系モデルや
外部 postprocess からの入力用に予約しています。

## 軌道積分

Fortran runner は連続 source を扱う実行経路で、各 active 粒子に対して
`x_n` と半ステップ速度を状態として持つ leapfrog 型の更新を使います。
step `n` の入口では保存速度を `v_{n+1/2}` として扱い、その速度で
`x_{n+1}` へ drift した後、Boris 更新で次の半ステップ速度を作ります。
Lorentz force の磁場回転は Boris pusher で進め、電場と gravity/image/ion drag などの
追加加速度は drift 後の位置と保存半ステップ速度で評価した kick として扱います。

```text
x_{n+1} = x_n + v_{n+1/2} dt
v_{n+3/2} = Boris(v_{n+1/2}, E_{n+1}, B_{n+1}, a_extra,n+1, dt)
```

Fortran runner の出力間隔は `output_interval` で、dust density/flux と surface
accumulation の累積 record を HDF5 の `/records` に保存します。粒子軌道は重いので
個別粒子 trajectory は本線の出力から外し、final active particles と grid/diagnostic records を保存します。

主要パラメータ:

| TOML key | 既定値 | 説明 |
| --- | --- | --- |
| `[time] dt` | 必須 | 積分 step 幅。 |
| `[time] max_steps` | `0` | 最大 step 数。`max_time` と `dt` がある場合は `ceil(max_time/dt)` に補完。 |
| `[time] output_interval` | `1` | dust grid density / flux / accumulation record の出力間隔。 |
| `[domain] lower`, `upper` | 未設定 | 設定時は非周期軸から出た粒子を escape とする。 |
| `[domain] periodic_axes` | `[false,false,false]` | true の軸は domain 内へ wrap する。 |
| `[collision] mode` | `"stick"` | 実装済みは stick のみ。 |

## 場と表面メッシュ

`field_snapshot.h5` は格子座標、電場、任意の磁場、任意の surface mesh、finbound primitives、表面電位、
表面電荷密度、周期軸などを持つ canonical product です。Python はこの product を
直接補間します。`Bx/By/Bz` が無い product はゼロ磁場として扱います。Fortran runner は
`field_snapshot.h5` を読み、磁場は `[fields] magnetic` の一様値を使います。
finbound primitives は一次衝突判定用で、surface mesh と surface attributes も
`field_snapshot.h5` から直接読みます。

MPIEMSES3D import では `ex/ey/ez/phisp/rho` と `rhobkac*` を読みます。`rho` と
`rhobkac*` が揃う場合は、

```text
space_charge_density = rho - sum(rhobkac*)
accumulated_charge_density = sum(rhobkac*)
```

として分けます。Yee 格子の成分配置は `Ex/Ey/Ez` の各軸 `+0.5 dx` offset として
metadata に保存し、Fortran runner も成分ごとの offset を使って trilinear 補間します。
charging LUT の `psi_eq` と `tau_Q` も dust 位置で空間 trilinear 補間します。
`plasma.toml` から `periodic_axes` と surface geometry も
抽出します。surface geometry の座標は MPIEMSES3D と同じ grid coordinate で、
`nx/ny/nz` が `0..nx`, `0..ny`, `0..nz` の domain を定義します。

対応する `plasma.toml` geometry は、MPIEMSES3D の現行 `[[ptcond.boundaries]]`
で定義されている形状を対象にします。未知の型や必要パラメータが
不足した型は `unsupported` として import 結果に残します。

| 種類 | DRIFT での扱い |
| --- | --- |
| `flat-surface` | `z = zssurf` の有限矩形 surface。 |
| `rectangle`, `rectangle-corners`, `cuboid` | MPIEMSES3D と同じパラメータ解釈で三角形 mesh へ分割。 |
| `sphere` | 三角形 sphere mesh へ近似。 |
| `circlex/y/z` | 軸法線の円板 mesh。 |
| `cylinderx/y/z`, `open-cylinderx/y/z` | 円筒側面、または必要な cap を持つ mesh。 |
| `diskx/y/z` | 外側/内側円筒面と annular cap の mesh。 |
| `rectangle-hole`, `dent-rectangle-hole` | `xlrechole/xurechole/ylrechole/yurechole/zlrechole/zssurf` から穴・cap・壁面を作る。 |
| `cylinder-hole`, `hyperboloid-hole`, `ellipsoid-hole` | hole extent と `rcurv` から円筒/曲面穴を mesh 近似。 |
| `plane-with-circle-hole` | `plane_with_circle_hole_*` と `nx/ny` 中心から上下の穴あき平面と円筒側面を作る。 |
| `plane-with-circlex/y/z` | MPIEMSES3D では無限平面。DRIFT の mesh では domain で切った円形開口付き平面として近似。 |

表面幾何では `closest_point_on_triangle` で最近傍点を求めます。最近傍点は
image force と near-surface correction に使います。
MPIEMSES3D 本体は `finbound` の `check_collision(p_cur,p_end)` を各 boundary に
適用して最小 `t` を採ります。DRIFT は同じ grid 座標・同じ boundary type/parameter
を Python prepare/import で `field_snapshot.h5` の `/geometry/finbound` に正規化し、Fortran runner では
`t_BoundaryList%check_collision` を直接呼びます。hit 位置は `start + t*(finish-start)`
で再計算します。impact / sticking は field grid 上へ CIC で蓄積し、可視化時に必要なら
surface mesh へ補間します。
周期境界を横切る軌道は境界面で分割し、wrap 後の残りの区間でも finbound 衝突を調べます。
衝突・流出が step 途中にある場合、帯電と速度更新には最初のイベントまでの経過時間を使います。

finbound v0.7.1 を使い、衝突位置が同じ（`t` が等しい）場合は primitive の
登録順で後のものを優先します。material tag は DRIFT の内部 hit tag へ `max(1, tag + 1)`
で変換し、`t <= 1e-10` の開始点接触は衝突として採用しません。
探索には `t_BoundaryList` を使い、finbound の任意機能である BVH は使用していません。

`drift import-mpiemses` の surface mesh は既定で `--surface-mesh-target-length 1.0`
grid unit の分割密度を使います。`--surface-mesh-target-length 0` 以下では
coarse face-level mesh を使います。face 数が多い場合、photoelectron raycast の照明判定は
coarse shadow mesh で遮蔽を評価し、細分化した surface mesh へ転写します。
raycast 自体は太陽方向へ垂直な投影 grid index を使い、同じ surface への繰り返し
query では index を再利用します。

## 帯電モデル

`charging_lut.h5` は `psi_grid`, `j_e(node, psi)`, `j_i(node, psi)` を持ちます。
任意で `j_photo`, `j_total`, `tau_Q`, `psi_eq`, `equilibrium_status`,
`solver_status`, `statistical_error` を持てます。`psi_eq` が無い場合は次の
電流バランスを `psi_grid` 上で探します。

```text
I(psi) = pi a^2 (j_e + j_i) + I_photo(psi)
I(psi_eq) = 0
Q_eq = 4 pi eps0 a psi_eq
```

`j_e` と `j_i` は vdist wrapper が EMSES species ごとに解いた捕集電流を、
電荷符号ごとに合算した値です。EMSES で ambient electron と boundary photoelectron が
別 species になっている場合、wrapper はそれぞれの species index について vdist を解き、
どちらも dust へ入射する負電荷粒子として `j_e` に足します。これは EMSES boundary
由来の光電子であり、dust 表面から新たに出る光電子ではありません。

符号が反転する区間があれば線形補間し、完全な 0 があればその点を使います。
根が `psi_grid` 内に無い node は、電流の符号に応じて `equilibrium_status = 1`
（全域で正、根は上側）、`3`（全域で負、根は下側）、`4`（電流が恒等的に 0）として記録し、
`|I|` が最小の grid 点（status 4 は 0 V）を `psi_eq` にします。複数根は `2` です。
OML の電流は ψ について単調なので、根は高々一つです。詳しくは
[帯電モデル](charging_models.md) を参照してください。`solver_status(node, psi)` は
vdist wrapper 側の計算状態です。octree probability solver を使う wrapper は、
capacity 超過、収束失敗、sample 不足などをここに残せます。

`[charging] mode`:

| mode | 更新 |
| --- | --- |
| `fixed` | Fortran runner で初期電荷を保つ。 |
| `equilibrium` | 各 step で `Q = Q_eq(x)`。 |
| `relaxation` | `Q(t+dt) = Q_eq + (Q(t)-Q_eq) exp(-dt/tau_Q)`。 |
| `explicit` | Fortran runner で初期電荷を保つ。runtime current は足さない。 |

`[charging] relaxation_time_s` を指定すると、全位置・全粒径で設定した秒数を使います。局所の平衡電荷が一定なら、1 時定数後に初期電荷との差の約 63.2% が埋まります。設定を省略すると LUT の時定数を使い、`tau_Q <= 0` または未指定の場合は平衡電荷へ移ります。
Fortran runner では HDF5 LUT から得た `psi_eq` を使い、
各粒子の実半径 `a` で `Q_eq = 4 pi eps0 a psi_eq` を再計算します。これにより、
size bin 内で半径をサンプリングする場合も代表半径の `Q_eq` に固定されません。

光電子の current-balance 近似は

```text
I_photo = e current_density pi a^2 max(cos(theta),0) P_escape(psi)
P_escape = 1                 (psi <= 0)
P_escape = exp(-psi/E_escape) (psi > 0)
```

です。`E_escape` は Python の current-balance helper 内のモデル定数で、
`drift.toml` の設定キーではありません。ここでの `I_photo` / `j_photo` は dust-origin
photoemission だけを指します。EMSES boundary photoelectron species は vdist の
電子捕集電流として `j_e` に含めます。dust-origin 光電子電流は prepare/vdist 段階で
`j_photo` または `j_total` に含め、`psi_eq` を作り直してから Fortran runner に渡します。
runner は `dQ = I_photo dt` のような explicit 後足しをしません。
`solver_status` は Python 側の inspect / diagnostics 用です。Fortran runner は `psi_eq` と
`tau_Q` に加え、`equilibrium_status` も読みます。`equilibrium` / `relaxation` モードでは、
補間に使う node に根の無いもの（status が 0 以外）が含まれた更新回数を
`charging_no_equilibrium_lookups` として rank ごとの `drift_diagnostics.txt` に出します。

主要パラメータ:

| TOML key | 既定値 | 説明 |
| --- | --- | --- |
| `[charging] mode` | `"fixed"` Fortran, `"equilibrium"` Python config 経路 | 帯電更新モード。 |
| `[charging] charging_lut` | 未設定 | `charging_lut.h5`。 |
| `[photoemission] current_density` | `0` | prepare/vdist で current-balance LUT に入れる光電子 current density。 |
| `[photoemission] species_index` | 未設定 | MPIEMSES3D の `nflag_emit = 2` species index。 |
| `[photoemission] ray_zenith_angle_deg`, `ray_azimuth_angle_deg` | MPIEMSES `[emissn] ray_*`、未設定なら `vdthz(1)` / `vdthxy(1)-180` | raycast の太陽方向。 |
| `[photoemission] decrease_current_according_to_incident_angle` | `true` | 入射角補正を使うか。 |

## 追加力

基礎加速度は

```text
a = g + (Q/m) E + (Q/m) v x B + a_extra
```

です。`[forces] electrostatic = false` の場合は `Q E / m` だけを切り、磁場項
`Q v x B / m` は残します。

### Polarization

導体球近似です。

```text
F_pol = 2 pi eps0 a^3 f_pol grad(|E|^2)
a_pol = F_pol / m
```

`grad(|E|^2)` は中心差分です。差分幅は `[polarization] step > 0` ならその値、
未指定なら field grid spacing の半分、最後の fallback は `1.0e-6` です。
`mass <= 0`, `radius <= 0`, `factor == 0` ではゼロです。

### Image Force

最近傍 surface triangle を局所 grounded conducting plane とみなします。

```text
|F_image| = f_img Q^2 / (16 pi eps0 d^2)
a_image = direction_to_surface * |F_image| / m
```

`d = max(raw_distance, [image_force] min_distance, tiny)` です。粒子が surface 上に
ある場合は `-normal` 方向を使います。surface が無い、`Q == 0`, `factor == 0`,
`mass <= 0` の場合はゼロです。Fortran runner では surface mesh 付きの
`fields.field_snapshot` が必須です。

### Ion Drag

一様イオン流による momentum-flux drag の MVP です。

```text
u_rel = u_i - v
v_eff = sqrt(|u_rel|^2 + max(v_th,0)^2)
F_ion = C_i pi a^2 n_i m_i v_eff u_rel
a_ion = F_ion / m
```

`radius <= 0`, `n_i <= 0`, `m_i <= 0`, `C_i == 0`, `mass <= 0` ではゼロです。
格子プラズマ量、Coulomb focusing、速度分布の異方性はまだ含めません。

### Near-Surface Correction

最近傍 surface triangle の `surface_charge_density` を局所平面電荷として扱います。

```text
E_near = f_ns sigma_s exp(-d/lambda_D) n_side / (2 eps0)
F_near = Q E_near
a_near = F_near / m
```

`lambda_D <= 0` の場合は screening なしです。`cutoff_distance > 0` かつ
`d > cutoff_distance` ならゼロです。`n_side` は最近傍点から粒子へ向かう側の
face normal です。`sigma_s == 0`, bad normal, surface なし、`Q == 0`,
`factor == 0`, `mass <= 0` ではゼロです。Fortran runner では surface mesh 付きの
`fields.field_snapshot` と、`debye_length` または `cutoff_distance` の正値が必須です。

追加力の主要パラメータ:

| TOML key | 既定値 | 説明 |
| --- | --- | --- |
| `[forces] electrostatic` | `true` | `Q E` を有効化。 |
| `[forces] gravity` | `true` | gravity を有効化。 |
| `[gravity] acceleration` | `[0,0,-1.62]` | gravity acceleration。 |
| `[forces] polarization` | `false` | polarization force。 |
| `[polarization] factor` | `1.0` | `F_pol` の倍率。 |
| `[polarization] step` | 未指定または `0` | 中心差分幅。 |
| `[forces] image_force` | `false` | grounded-plane image force。 |
| `[image_force] factor` | `1.0` | image force の倍率。 |
| `[image_force] min_distance` | `0.0` | `1/d^2` 発散を抑える下限距離。 |
| `[forces] ion_drag` | `false` | 一様 ion drag。 |
| `[ion_drag] ion_density` | `0.0` | `n_i`。有効時は正値必須。 |
| `[ion_drag] ion_velocity` | `[0,0,0]` | `u_i`。 |
| `[ion_drag] ion_mass` / `ion_mass_amu` | proton mass | kg または amu。 |
| `[ion_drag] coefficient` | `1.0` | `C_i`。 |
| `[ion_drag] thermal_speed` | `0.0` | `v_th`。 |
| `[forces] near_surface` | `false` | surface charge density correction。 |
| `[near_surface] factor` | `1.0` | `f_ns`。 |
| `[near_surface] debye_length` | `0.0` | `lambda_D`。 |
| `[near_surface] cutoff_distance` | `0.0` | 有効範囲の hard cutoff。 |

## BEACH Release Kernel

`drift build-release-kernels --beach` は BEACH charge history から release diagnostics
を作り、`release_kernels.h5` に埋め込みます。BEACH path が directory の場合は
`case_*` work directory 内の `beach_charge_history.h5` を読みます。

付着は `_handoff/adh.md` に基づく van der Waals work model です。

```text
R* = a/2   (sphere_sphere)
R* = a     (sphere_plane)
F_adh = N_contact eta A_H R* / (6 z0^2)
W_adh = chi_peel N_contact eta A_H R* / 6 * (1/z0 - 1/s_c)
```

release 判定では付着仕事と重力仕事を barrier とし、target object の charge history
と周辺 mesh charge から launch normal 方向の静電仕事を z-sweep 積分します。

```text
W_barrier = W_adh + m g h_launch
release when W_elec(t, a) >= W_barrier(a)
```

最初に barrier を越えた時刻を線形補間し、`t_charge_mean`, `Q_crit_mean`,
`launch_probability`, `J_emit_charging_weight` を出します。Monte Carlo が有効な場合は、
付着 work の lognormal ばらつき、peeling factor、energy partition、overcharge を
サンプルし、速度 sample と weighted histogram から release kernel の速度分布を
作ります。

BEACH 代表 case から得た速度分布をそのまま全配置へ代表させるのが不安定な場合は、
`release_kernel.toml` の `[launch.<model>.speed]` / `[launch.<model>.angle]` で
analytic launch model を仮定できます。speed は `lognormal`, `energy_exponential`,
`maxwell_speed`, `maxwell_flux`, `histogram`、angle は `surface_normal`, `cone`,
`cosine_power`, `histogram` を保存し、Python sampler と Fortran runner が粒子注入時に
乱数 sampling します。`[launch.local_selector]` で `illumination_flag` または
`solar_incidence_angle` による face-local model 切替もできます。

`[launch] use_beach_q_crit_charge = true` が既定で、BEACH history から
`Q_crit_mean` が得られる場合は release 初期電荷として保存します。無効化した場合、
または `Q_crit_mean` が有限値でない場合は `[launch] charge` / `charge_distribution`
にフォールバックします。

主要パラメータ:

| TOML section | 主な key | 説明 |
| --- | --- | --- |
| `[beach_postprocess]` | `target_object_id`, `target_object_name` | BEACH target object。 |
| `[beach_postprocess]` | `launch_height_factor`, `z_sweep_points` | 静電仕事 z-sweep の高さと分割数。 |
| `[adhesion]` | `hamaker_constant`, `contact_distance`, `cutoff_distance` | van der Waals work。 |
| `[adhesion]` | `roughness_factor`, `contact_geometry`, `contact_count`, `peel_factor` | 実効接触と剥離係数。 |
| `[peeling]`, `[energy_partition]`, `[overcharge]` | `model`, `alpha`, `beta`, `min`, `max`, `mean`, `f_over` | Monte Carlo factor。 |
| `[monte_carlo]` | `n_samples`, `seed` | uncertainty propagation。 |
| `[source]` | `use_beach_charging_time` | charging time weight を `J_emit` に反映。 |
| `[source]` | `use_charging_lut_release_gate` | `Q_eq_release > Q_crit_mean` の bin だけを許可。 |

## Scaffold / Pre-Simulation と vdist 連携

`drift scaffold` は `prepare_manifest.json` に入力、出力、step status を記録し、
DRIFT 内部で作れる vdist job/runlist、BEACH case plan を生成します。
標準では job.sh を持つディレクトリだけを外部 scheduler へ投入し、完了後に
`drift build-kernels` で current table を集約して product へ import します。
`drift pre-sim` はローカルで実行できる runlist を scaffold から実行まで続ける補助経路です。
`scaffold` は grid/surface の per-target runlist に加えて、`prepare/vdist/job.sh` と
`prepare/vdist/run_vdist.sh` も作ります。HPC では通常この集約 `job.sh` を投入し、
内部で存在する target runlist だけを実行します。

基本フロー:

```text
MPIEMSES3D output + plasma.toml -> field_snapshot.h5
inputs/field_snapshot.h5 + psi_grid -> prepare/vdist/{grid,surface}/jobs.csv
jobs.csv + command_template -> prepare/vdist/{grid,surface}/runlist.csv
prepare/vdist/{grid,surface}/runlist.csv -> prepare/vdist/job.sh
vdist output_csv -> currents.csv -> prepare/vdist/{grid,surface}/*.h5
field_snapshot.h5 + surface vdist current summary -> prepare/release_kernels/beach_case_plan.csv
beach_case_plan.csv -> prepare/release_kernels/release_kernel_assignment.csv
beach_case_plan.csv -> prepare/release_kernels/work/case_*/input.json, job.sh
BEACH output + release config -> prepare/release_kernels/release_kernels.h5
release_kernels.h5 -> Fortran direct sampling
charging_lut.h5 -> Fortran direct lookup
```

`--vdist-targets both` では、飛翔中の粒子帯電用 grid LUT と、BEACH surface release
gate 用 surface LUT を分けます。

| target | jobs | currents | LUT |
| --- | --- | --- | --- |
| grid | `prepare/vdist/grid/jobs.csv` | `prepare/vdist/grid/currents.csv` | `prepare/vdist/grid/charging_lut.h5` |
| surface | `prepare/vdist/surface/jobs.csv` | `prepare/vdist/surface/currents.csv` | `prepare/vdist/surface/surface_charging_lut.h5` |

runlist の `command_template` では `{input_json}`, `{output_csv}`, `{workdir}`,
`{target_id}`, `{target_kind}` と、shell quote 済みの `{input_json_q}`,
`{output_csv_q}`, `{workdir_q}` を使えます。外部 vdist wrapper は `psi`, `j_e`,
`j_i` を含む CSV を `output_csv` に書く想定です。vdist の octree probability solver を
使う場合も、wrapper が電流密度へ畳み込んで同じ CSV を書けば DRIFT 側は同じ
`charging_lut.h5` を生成します。`solver_status` と `statistical_error` は optional で、
`drift inspect-charging-lut` の counts/range で確認します。
EMSES species が ambient electron と boundary photoelectron に分かれる場合、wrapper は
それぞれを別に解いてから `j_e` へ合算します。dust 表面からの photoemission は
`P_escape(psi)` を掛けた dust-origin current として `j_photo` に入れます。
`[vdist] species_mode = "auto"` または `"per_species"` では DRIFT の runlist が
species ごとの job に展開され、各 job payload の `species` と command template の
`{species_index}`, `{species_name}`, `{species_charge}`, `{species_mass}` を使えます。
その場合の job output は `psi,j` を書き、`collect-vdist-currents` が電荷符号で
`j_e/j_i` に合算します。`species_mode = "combined"` では従来通り target ごとに
1 job とし、wrapper が `psi,j_e,j_i` を直接出します。

主要パラメータ:

| TOML key / CLI | 既定値 | 説明 |
| --- | --- | --- |
| `[vdist] psi_grid` / `--psi` | 未設定 | potential sweep grid。 |
| `[vdist] command_template` | 未設定 | 外部 vdist/current wrapper 実行コマンド。 |
| `[vdist] workdir` | `prepare/vdist/<target>/work` | job input/output の作業ディレクトリ。通常は未指定でよい。 |
| `[vdist] input_unit_system` | `emses` if `plasma.toml` exists, else `si` | vdist job input の単位系。 |
| `[vdist] output_unit_system` | `emses` if `plasma.toml` exists, else `si` | vdist current output の単位系。 |
| `[vdist] species_mode` | `"auto"` | species runlist 展開。`auto`, `per_species`, `combined`。 |
| `--vdist-targets` | `"both"` | `grid`, `surface`, `both`。 |
| `--run-vdist` | `false` | runlist を実行し LUT import まで進める。 |
| `[charging] surface_charging_lut` | 未設定 | BEACH release gate 用の surface LUT。 |
| `[vdist_velocity_range] enabled` | `false` | target JSON に energy-bound speed range を追加。 |
| `[vdist_velocity_range] reference` | `"z_upper"` | 既知速度分布を置く境界。`z_upper`, `z_lower`, `domain`。 |
| `[vdist_velocity_range] reference_phi_mode` | `"accelerating_extreme"` | 種ごとの加速側 phi extreme を使う。`mean`, `min`, `max` も可。 |
| `[[vdist_velocity_range.species]]` | 未設定 | `name`, optional `species_index`, `charge`, `mass`, `speed_quantile` と margin。 |
| `[beach_cases] representative_count` / `--beach-representative-count` | 未設定 | BEACH を実行する代表 surface face 数。 |
| `[beach_cases] assignment_neighbors` | `3` | 非代表 face に割り当てる近傍代表 case 数。 |
| `[beach_cases] assignment_sigma` | 自動 | 距離重み `exp(-(d/sigma)^2)` の scale。 |
| `[beach_cases] velocity_distribution` | 未設定 | 回転不変な full velocity distribution 距離に使う `surface_velocity_distribution.h5`。 |
| `[beach_cases] velocity_distance_metric` | `"hellinger"` | `hellinger`, `jensen_shannon`, `l2`。 |
| `[beach_cases] velocity_weight` | `1.0` | 速度分布距離の重み。 |
| `[beach_cases] feature_weight` | `0.25` if velocity exists | 局所場・幾何 feature 距離の重み。 |

## Fortran Runner 入力と出力

Fortran runner は `fields.field_snapshot` から
`/grid/x,y,z,Ex,Ey,Ez`、surface mesh、`/geometry/finbound` を直接読めます。
charging は `charging_lut.h5`、release は `release_kernels.h5` を直接読みます。
公開 façade は `src/main/driver/drift_simulator.f90` の `run_configured_simulation` です。
内部実装は `drift_simulation_types`, `drift_parallel_runtime`, `drift_hdf5_io`,
`drift_finbound_collision`, `drift_simulation_source`, `drift_simulation_particles`, `drift_simulation_fields`,
`drift_simulation_forces`, `drift_simulation_geometry`, `drift_simulation_accumulators`,
`drift_simulation_output` に分かれています。

Fortran 出力:

| 出力 | 内容 |
| --- | --- |
| `dust_output.h5` | primary combined HDF5 product。final active particles は `/particles`、grid/surface records は `/records` に入る。 |
| `drift_diagnostics.txt` | escape/impact count, charge, mean flight time など。 |

## 検証対応

| モデル | 検証 |
| --- | --- |
| release sampling | `release_sampling` |
| Fortran integrator / runner / force / collision | `fpm test` |
| charging equilibrium | `charging_equilibrium` |
| source scaling | `source_scaling` |
| Fortran flux / accumulation output | `fpm test`, `hdf5_schema` |
| BEACH postprocess | `beach_release_kernel` |
| prepare split grid/surface vdist + BEACH | `prepare_pipeline` |
| canonical products | `hdf5_schema` |

configured Fortran runner の focused 回帰は MPI launcher 上の
`test/test_mpi_spatial_runner.f90` にあります。Fortran または canonical HDF5 product を
変えた場合は `fpm test`、MPI runtime test、`python -m drift.cli validate --case all`
を実施します。
