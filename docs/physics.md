# 物理モデル

DRIFT は forward のテスト粒子手法を基本にします。ダスト粒子は背景場に影響を
返さない粒子として扱い、軌道、衝突、統計量を後処理可能な形で記録します。
詳細な物理モデル案は [../SPEC.md](../SPEC.md) を参照してください。
実装済みモデル、既定値、パラメータ、検証ケースの対応は
[implemented_models.md](implemented_models.md) にまとめます。

## 現在実装済み

Python MVP は canonical HDF5 product を読み、格子電場、帯電 LUT、release kernel、
surface collision、追加力を使う forward trajectory を実行します。Fortran runner は
CSV bridge 経由で同じ主要モデルを読み、連続 source の粒子群を時間正方向に追跡します。
基本の運動方程式は次の形です。

```text
dv/dt = (q/m) (E + v x B) + g + a_extra
dx/dt = v
```

Python MVP の trajectory integrator は velocity Verlet です。Fortran runner と
`drift_advance_uniform` は semi-implicit Euler です。詳細仕様で必要精度が決まったら、
Boris、Runge-Kutta、adaptive step などに置き換えます。

## 今後固める項目

- ダストの質量・半径・密度の関係。
- 背景プラズマの空間分布を ion drag へ直接入れる方法。
- 二次電子放出の扱い。
- 表面衝突時の付着、反射、破砕、再放出。
- 粒子間相互作用を無視できる条件。

## BEACH 連携の付着モデル

BEACH 後処理の MVP では `_handoff/adh.md` の van der Waals 付着モデルを使います。
pull-off force は診断量、release energy では付着仕事を使う、という分離を明示します。

```text
F_adh = eta A_H R* / (6 z0^2)
W_adh = eta A_H R* / 6 * (1/z0 - 1/s_c)
W_adh_eff = chi_peel * N_contact * W_adh
```

等半径の球-球接触では `R* = a/2`、粒子-平面接触では `R* = a` です。
BEACH の mesh charge から静電仕事を計算する場合、点電荷 Coulomb 力は二重計上を
避けるため実力には足さず、`F_C/F_adh` は診断用途に限定します。
`drift build-release-kernel` はこのモデルから `F_adh_mean`, `W_adh_mean`,
`R_star_adh`, `adhesion_contact_count`, `adhesion_peel_factor` を
`release_kernel.h5` の diagnostics に保存します。

## 帯電モード

`[charging] mode = "equilibrium"` では各 step で `Q=Q_eq(x)` にします。
`[charging] mode = "relaxation"` では `charging_lut.h5` の `tau_Q` を使い、
次の緩和式を解析的に 1 step 更新します。

```text
dQ/dt = (Q_eq(x) - Q) / tau_Q(x)
```

`tau_Q` が無い、または `tau_Q <= 0` の場合は equilibrium と同じ扱いに
フォールバックします。

## 追加力

Python MVP の `drift run` では `[forces] electrostatic = false` で `Q E`
を切れます。`[forces] polarization = true` の場合は導体球近似として

```text
F_pol = 2*pi*eps0*a^3*f_pol*grad(|E|^2)
```

を有限差分で評価して加速度へ足します。`f_pol` は
`[forces] polarization_factor` で指定し、既定は 1 です。差分幅は
`[forces] polarization_step` で指定でき、未指定時は field grid spacing から
推定します。

`[forces] image_force = true` の場合は、最近傍 surface triangle を局所的な
grounded conducting plane とみなす点電荷近似として

```text
|F_image| = q^2 / (16*pi*eps0*d^2)
```

を surface 方向へ足します。`d` は粒子中心から最近傍 surface point までの距離で、
`[forces] image_force_min_distance` による下限で発散を抑えられます。
`[forces] image_force_factor` でスケール係数も指定できます。これは近似モデルであり、
有限サイズ球や複雑形状導体の厳密な image 解ではありません。Fortran runner では
`collision.surface_table` が必須です。

`[forces] ion_drag = true` の場合は、一様な背景イオン流による暫定
momentum-flux drag として

```text
F_ion = C_i*pi*a^2*n_i*m_i*sqrt(|u_i-v|^2+v_th^2)*(u_i-v)
```

を加えます。`u_i` は `[ion_drag] ion_velocity`、`n_i` は
`[ion_drag] ion_density`、`m_i` は `[ion_drag] ion_mass` または
`ion_mass_amu`、`C_i` は `coefficient`、`v_th` は `thermal_speed` です。
これは格子プラズマ量や Coulomb focusing をまだ含まない MVP 近似です。

`[forces] near_surface = true` または `near_surface_correction = true` の場合は、
最近傍 surface triangle の `surface_charge_density` を局所 charged plane とみなし、

```text
E_near = f_ns * sigma_s / (2*eps0) * exp(-d/lambda_D) * n_side
F_near = Q * E_near
```

を足します。`lambda_D` は `[near_surface] debye_length` で、未指定なら
`cutoff_distance` を指定して有限範囲だけに制限します。これは曲率や複雑形状の
厳密解ではなく、surface charge density を使う MVP 近似です。Fortran runner では
`collision.surface_table` と `debye_length` または `cutoff_distance` が必須です。

Fortran runner は現時点で `Q E + Q v x B + m g`、polarization、
上記の image force、一様 ion drag、near-surface correction を実装しています。
`[forces] gravity = false` は重力を 0 にし、`electrostatic = false` は `Q E`
だけを切ります。
