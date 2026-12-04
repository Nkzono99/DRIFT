# DRIFT 仕様書 Draft v0.1

**DRIFT: Dust Release, Impact, and Flight Tracker**

DRIFT は、月面・小天体表面近傍における帯電ダストの **離脱、初期速度サンプリング、飛翔、再衝突、蓄積分布、ダストフラックス場**を計算するテストパーティクル型ダスト輸送シミュレータとする。

---

## 1. 目的

DRIFT の目的は、以下を計算可能にすること。

```text
1. 地形スケール PIC 場におけるダスト軌道
2. BEACH 由来の離脱条件を用いた初速度・初期電荷分布
3. 飛翔中の定常帯電を考慮した運動
4. 再衝突・蓄積・表面到達分布
5. ダストフラックス場・滞在密度場
6. source strength を変えた線形スケーリング解析
```

DRIFT は dust feedback を扱わない。
つまり、ダストはプラズマ場・電場を変化させない test particle として扱う。

---

## 2. DRIFT の位置づけ

全体構成は以下。

```text
MPIEMSES3D
  地形スケール PIC
  → φ_A(x), E_A(x), geometry, illumination

vdist-solver-fortran
  Liouville backtrace による VDF 復元
  → charging_lut, surface_flux

BEACH
  micro-cell 表面帯電計算
  → q_mesh(t), φ_mesh(t), charge history

DRIFT
  release kernel 生成
  dust transport / flux / accumulation 計算
```

DRIFT は **PIC コードでも VDF solver でも BEACH でもない**。
DRIFT は、それらの出力を読み、ダスト輸送を解く独立コンポーネントである。

---

## 3. スコープ

### DRIFT が担当するもの

```text
- release kernel の読み込み・生成
- 初速度 v0, 射出方向 Ω0, 初期電荷 q0 のサンプリング
- 飛翔中の電荷評価
- ダスト運動方程式の時間積分
- 地形衝突判定
- 再付着・再衝突処理
- ダスト軌道出力
- ダストフラックス場出力
- 表面蓄積分布出力
- 感度解析用 source scaling
```

### DRIFT が担当しないもの

```text
- PIC 計算
- Liouville backtrace
- プラズマ VDF の再構成
- BEACH の mesh charge 計算
- BEM field solver 本体
- dust feedback
- dust-dust interaction
- 完全 DEM 粉体層計算
```

---

## 4. 基本仮定

### 4.1 Test particle 仮定

ダストはプラズマ場・電場へ feedback しない。

[
n_d |Q_d| \ll e n_e
]

が成立する領域を主対象とする。

---

### 4.2 静的背景場

MVP では、MPIEMSES3D の 1 snapshot を固定場として扱う。

[
\phi_A(\mathbf{x}), \quad \mathbf{E}_A(\mathbf{x})
]

は時間変化しない。

将来的には multi-snapshot / time-dependent field に拡張可能とする。

---

### 4.3 飛翔中の定常帯電

MVP では、ダスト帯電は運動時間スケールより速いと仮定する。

各位置で、

[
I_\mathrm{tot}(\psi;\mathbf{x})
===============================

I_e(\psi;\mathbf{x})
+
I_i(\psi;\mathbf{x})
+
I_\mathrm{ph}(\psi;\mathbf{x})
=0
]

を解き、

[
Q(t)=Q_\mathrm{eq}(\mathbf{x}(t))
]

とする。

ここで、

[
\psi = \phi_d - \phi_A(\mathbf{x})
]

である。

将来的には、

[
\frac{dQ}{dt}
=============

\frac{Q_\mathrm{eq}(\mathbf{x})-Q}{\tau_Q(\mathbf{x})}
]

による緩和モデルを追加する。

---

### 4.4 絶対フラックスの扱い

DRIFT は絶対フラックスにも対応するが、初期段階では

[
J_\mathrm{emit,c}
=================

J_0 \tilde{J}_c
]

の形を許容する。

ここで、

* (J_0)：未確定な全体スケール
* (\tilde{J}_c)：表面セルごとの相対 source weight

である。

ダスト輸送・蓄積場所・到達傾向は test particle 線形性により (J_0) に対して線形スケールする。

---

## 5. 入力ファイル

DRIFT は canonical HDF5 product を読む。

### 5.1 `field_snapshot.h5`

MPIEMSES3D または integration repo から生成される。

必須項目：

```text
/grid
  x, y, z
  phi
  Ex, Ey, Ez

/surface
  vertices
  faces
  face_center
  face_area
  face_normal
  surface_phi
  surface_charge_density
  illumination_flag
  solar_incidence_angle
```

用途：

```text
- 飛翔中の E field interpolation
- 表面衝突判定
- release kernel の surface cell 対応
- 光電子放出判定
```

---

### 5.2 `charging_lut.h5`

vdist-solver-fortran から生成される。

必須項目：

```text
/charging_lut
  psi_grid
  j_e[node, psi]
  j_i[node, psi]
```

推奨項目：

```text
  j_photo[node, psi]
  j_total[node, psi]
  tau_Q[node, size_bin]
  psi_eq[node, size_bin]
  equilibrium_status[node]
  solver_status[node, psi]
  statistical_error
```

定義：

[
I_s(\psi,a;\mathbf{x})
======================

\pi a^2 j_s(\psi;\mathbf{x})
]

C 側、つまり DRIFT 飛翔中では、

[
\pi a^2
[
j_e(\psi;\mathbf{x}) + j_i(\psi;\mathbf{x})
]
+
I_\mathrm{ph}(\psi;\mathbf{x})
=0
]

を解く。

`j_e` / `j_i` は vdist wrapper が EMSES species ごとに解いた捕集電流を電荷符号ごとに
合算したものとする。EMSES で ambient electron と boundary photoelectron が別 species
で定義される場合、wrapper はそれぞれの species index を別に解いて `j_e` に足す。
`j_photo` は dust 表面から出る dust-origin photoemission 用であり、
`P_escape(psi)` または同等の return/escape モデルを掛けた値を入れる。

`psi_eq` は `j_total(psi)=0` の根を `psi_grid` 上で線形補間して求める。
`equilibrium_status` は次の値をとる。

| 値 | 名前 | 意味 | `psi_eq` |
|---:|---|---|---|
| 0 | root | `psi_grid` 内に根がある（厳密ゼロ、または符号交差の線形補間） | 根 |
| 1 | above_grid | 全域で `j_total > 0`。根は `psi_max` より上にあるか、存在しない | `|j_total|` 最小の格子点（単調なら `psi_max`） |
| 2 | multiple | 符号交差が複数ある（非単調な外部表やノイズ） | 負勾配の最初の交差 |
| 3 | below_grid | 全域で `j_total < 0`。根は `psi_min` より下にあるか、存在しない | `|j_total|` 最小の格子点（単調なら `psi_min`） |
| 4 | no_current | 全域で `j_total = 0`。粒子も日照も届かず電荷が決まらない | 0 V を `psi_grid` に clip |

OML 捕集電流は速度分布の形によらず ψ について単調で、脱出確率つきの光電子電流も単調なので、
`j_total(psi)` は単調非増加になり、根は高々一つである。複数平衡は二次電子放出のような
非単調な項がある場合に限られ、現在のモデルには含まれない。根が存在しないのは、電子しか届かない
影・wake（status 3 の側）、イオンや光電子しか届かない領域（status 1 の側）、何も届かない領域
（status 4）である。こうした node は `equilibrium` / `relaxation` モードでは格子端の電位を
平衡とみなしてしまうため、`current_balance` を使うか `psi_grid` を広げる。
代表点から dense LUT へ補間する場合、ψ に依存しない `psi_eq` と `equilibrium_status` は
補間後の `j_total` から計算し直す（隣接点の根の平均は補間後の電流の根と一致しないため）。`solver_status` は vdist wrapper 側の計算状態を
`node, psi` ごとに保存する optional diagnostic で、octree sampling の capacity 超過や
収束失敗を DRIFT 側の inspect に残すために使う。


#### 飛翔中の `[charging] mode`

mode は `fixed` / `equilibrium` / `relaxation` / `explicit` / `current_balance` /
`stochastic`。未指定は fixed、`drift init --level 1–3` は current_balance、level 0 は fixed。
relaxation の時定数は LUT の tau_Q を補間する。`[charging] relaxation_time_s` に有限の正値を指定すると、全位置・全粒径でその秒数を使う。いずれからも正の時定数を得られない場合は平衡へ移る。

current_balance は `C=4 pi epsilon_0 a`、`psi=Q/C`、
`dQ/dt=pi a^2 J(x,psi)` を LUT の j_total（無ければ j_e+j_i+任意 j_photo）から積分する。
runner が kick に用いる drift 後の位置で、psi_eq と同じ空間 node weight と psi 軸の
線形補間を使う。psi_grid 外では端 segment による線形外挿を行い、rank ごとの
診断カウンタと一度の warning flag に記録する。

時間積分は backward Euler の 1D root solve（secant/Illinois、二分法 fallback）。
単調な場合は psi_n と局所電流の安定零点の間に bracket を作る。node の psi_eq は零点探索の
目安とし、空間平均した電流の零点を求める。`dt/tau_local>=1000` の安定単調な極限は
定常零点を直接採用する近似とし、厳密 BE に残る初期偏差を除く。
非単調または equilibrium_status=1/2 では全 psi_grid segment の BE bracket を調べ、
psi_n に最も近い区間を採る。bracket 不在時は explicit step を psi_grid に clip する。
反復・二分法・fallback・外挿・定常極限の回数を diagnostics に残す。

stochastic は j_e/j_i/任意 j_photo を個別に必要とし、現在の psi での到着率
`pi a^2 |j_e|/e`, `pi a^2 j_i/e`, `pi a^2 j_photo/e` の Poisson 数から
`Delta Q=e(-N_e+N_i+N_photo)` を更新する。合計期待到着数を
`[charging] stochastic_max_mean_per_substep`（既定 0.25、有限かつ正、runtime 上限 1）以下に
抑えるよう subcycle し、電流を再評価する。既存 PCG の rank/thread stream を使う。
macro weight は Q 更新に掛けない。これは単価かつ独立到着の近似である。

新モードも field_snapshot、release_kernels、charging_lut を必須とする。
電流配列は必要なモードだけ、所有・ghost の HDF5 行ブロックから読み込み、OhHelp secondary
refresh で同期する。常駐電流メモリは `nodes_local*npsi*8*配列数` bytes。
モデルの条件、時間尺度、fallback の限界は [docs/charging_models.md](docs/charging_models.md)。

---

### 5.3 `release_kernels.h5`

DRIFT の `build-release-kernels` で生成される。
入力は BEACH charge history でも、`release_kernel.toml` の analytic / histogram
launch model だけでもよい。
model-only の `gaussian_xy` は代表面中心の大域 x/y 座標で、指定した中心と標準偏差に
従うガウス型のフラックスを与える。`flux` は各粒径ビンのピーク値で、各面の放出率は
この局所フラックスと代表面積の積とする。
または外部で生成して DRIFT に渡してもよい。

表面セル・粒径ビンごとの source condition を持つ。
Fortran runner は launch 位置・法線・代表面積をこの product から直接読み、
`field_snapshot.h5` の dense surface mesh には依存しない。
`build-release-kernels` は既定で surface face を面積 stratified sampling で
`source_geometry.max_sources` 以下へ粗視化する。surface face 数が
`source_geometry.max_sources` 以下の場合だけ全 face をそのまま使う。

必須項目：

```text
/release
  face_id                         # release source id
  source_position[face, xyz]      # launch source point, SI
  source_normal[face, xyz]        # outward normal used for launch direction
  source_area[face]               # represented source area used for rate weighting
  size_bin
  J_emit[face, size_bin]
  source_weight[face, size_bin]
  launch_height[face, size_bin]
  radius[size_bin]
  radius_edges[size_bin + 1]   # optional

/release/velocity
  representation
  parameters or histogram

/release/direction
  representation
  parameters or histogram

/release/charge
  representation
  parameters or histogram

/launch_models                  # optional runtime launch sampling table
  model_id
  name
  speed/*
  angle/*
```

`radius` は size bin の代表半径で、charging LUT の `size_bin` と対応する。
bin 内半径もサンプリングしたい場合は `radius_edges` と `radius_sampling`
(`bin_center`, `uniform`, `log_uniform`) を保存する。軌道計算では、まず
`J_emit(face, size_bin) * source_weight(face, size_bin) * source_area(face)` で face と size bin を選び、その後
選ばれた bin の中で半径をサンプルして質量、光電子面積、体積 flux の重みに使う。

推奨診断項目：

```text
/release/diagnostics
  Q_eq_release
  release_allowed_by_charging_lut
  Q_crit_mean
  t_charge_mean
  W_elec_mean
  W_adh_mean
  W_release_mean
  launch_probability
  release_margin
```

---

### 5.4 `beach_charge_history.h5`

BEACH から出力される。
DRIFT が release kernel を生成する場合に読む。

必須項目：

```text
/time
  t[k]

/mesh
  node_position
  element_connectivity
  element_area
  object_id

/charge_history
  q_mesh[k, elem]
  phi_mesh[k, elem]
```

推奨項目：

```text
/object
  object_id
  object_name
  object_type
  target_flag

/snapshots
  selected_snapshot_ids
```

DRIFT はこの mesh charge history から後処理で、

[
Q_\mathrm{target}(t)
====================

\sum_{m \in \mathrm{target}} q_m(t)
]

および必要に応じて、

[
F_{\mathrm{elec},n}(z;t)
]

[
W_\mathrm{elec}(t)
==================

\int_0^{z_h}
F_{\mathrm{elec},n}(z;t),dz
]

を作る。

---

## 6. 出力ファイル

主要な dust simulation output は combined HDF5 product `dust_output.h5` にまとめる。
以下の節は同一ファイル内の group 構成を示す。

### 6.1 `/particles`

runner が最後に保持している active superparticle の metadata を保存する。
impact / escape / sticking した粒子は grid accumulator と diagnostics に集計し、
個別粒子履歴は標準 output には含めない。

```text
/particles
  particle_id
  weight
  size
  mass
  source_face
  source_time
  status
```

`status` は以下。

```text
active
escaped
impacted
stuck
terminated
failed
```

---

### 6.2 `/dust_density`, `/dust_flux`, `/dust_charge_flux`, `/dust_volume_flux`

体積中のダスト滞在密度・フラックス場。個数フラックス、粒子電荷を掛けた
電荷フラックス、粒子固体体積を掛けた体積フラックスを出す。

```text
/dust_density
  n_d[cell, size_bin]
  rho_q[cell, size_bin]
  solid_volume_fraction[cell, size_bin]

/dust_flux
  Gamma_x[cell, size_bin]
  Gamma_y[cell, size_bin]
  Gamma_z[cell, size_bin]

/dust_charge_flux
  Jx[cell, size_bin]
  Jy[cell, size_bin]
  Jz[cell, size_bin]

/dust_volume_flux
  Vx[cell, size_bin]
  Vy[cell, size_bin]
  Vz[cell, size_bin]
```

superparticle weight (\dot{N}_p) を持つ粒子が cell 内を (\Delta t) 滞在したとき、

[
n_d
\mathrel{+}=
\frac{\dot{N}*p \Delta t}{V*\mathrm{cell}}
]

[
\boldsymbol{\Gamma}_d
\mathrel{+}=
\frac{\dot{N}*p \Delta \mathbf{x}}{V*\mathrm{cell}}
]

とする。
体積フラックスは同じ重みへ粒子固体体積
`V_p = 4*pi*a^3/3` を掛けた量とする。これは number flux では見えにくい
大粒径側の輸送寄与を見るために使う。

---

### 6.3 `/grid_accumulation`

grid への release・再衝突・蓄積分布。衝突判定は finbound primitive で行い、
蓄積は dust output grid へ 1 次 CIC で入れる。flight 中の density/flux も
step 線分を grid spacing に応じて分割し、各 subsegment midpoint から CIC で配分する。

```text
/grid_accumulation
  generated_count[x, y, z, size_bin]
  generated_charge[x, y, z, size_bin]
  generated_volume[x, y, z, size_bin]
  impact_count[x, y, z, size_bin]
  impact_charge[x, y, z, size_bin]
  impact_volume[x, y, z, size_bin]
  impact_speed_moment[x, y, z, size_bin]
```

`generated_*` は release 位置、`impact_*` は finbound 衝突位置を CIC で grid へ
配分した累積量である。可視化で surface 表示が必要な場合は、任意の mesh を作成し
`/grid_accumulation` から補間する。

---

### 6.4 `/diagnostics`

実行診断用。

```text
/diagnostics
  total_emission_rate
  total_impact_rate
  total_escape_rate
  active_rate
  particle_conservation_error
  escape_boundary_name
  escape_boundary_count
  escape_boundary_charge
  mean_flight_time
  mean_flight_distance
  mean_charge
  mean_velocity
```

`escape_boundary_count` と `escape_boundary_charge` は、消失境界に到達した粒子を
境界面ごとに記録する。上空へ離散した粒子は通常 `z_max` 成分に入る。

保存則診断：

[
\dot{N}_\mathrm{emit}
=====================

\dot{N}*\mathrm{impact}
+
\dot{N}*\mathrm{escape}
+
\dot{N}_\mathrm{active}
]

が成り立つことを確認する。

---

## 7. 主要モジュール構成

repo 構成案：

```text
drift/
  pyproject.toml
  README.md
  docs/
    SPEC.md
    SCHEMA.md
    VALIDATION.md

  drift/
    __init__.py

    io/
      field_snapshot.py
      charging_lut.py
      release_kernel.py
      beach_history.py

    charging/
      equilibrium.py
      photoemission.py
      raycast_photoemission.py

    release/
      adhesion.py
      beach.py
      stochastic.py

    surface/
      geometry.py
      signed_distance.py

    analysis/
      dataset.py
      plotting.py

    prepare/
      workflow.py
      release/
        assignment.py
        beach_results.py
        distributions.py
        kernel.py
        source_geometry.py
      beach/
        case_plan.py
        case_work.py
        workflow.py
      vdist/
        jobs.py
        runlist.py
        workflow.py

    cli/
      run.py
      analyze.py
      validate.py

  schemas/
    release_kernels.schema.yaml
    dust_output.schema.yaml

  configs/
    example_drift.toml
    example_release_kernel.toml

  tests/
    test_mpi_spatial_runner.f90
    test_charging_equilibrium.py
    test_release_kernel_sampling.py
```

---

## 8. 物理モデル

## 8.1 飛翔中の運動方程式

MVP では、

[
\frac{d\mathbf{x}}{dt}
======================

\mathbf{v}
]

[
m\frac{d\mathbf{v}}{dt}
=======================

Q_\mathrm{eq}(\mathbf{x})
\mathbf{E}*A(\mathbf{x})
+
m\mathbf{g}*\mathrm{Moon}
]

を解く。

オプションとして以下を追加可能にする。

```text
- 誘電分極力
- 表面近傍 image 補正
- ion drag
- time-dependent charging
```

MVP では OFF。

---

## 8.2 定常帯電

charging LUT から、

[
j_e(\psi;\mathbf{x})
]

[
j_i(\psi;\mathbf{x})
]

を補間する。

ダスト自身の光電子放出を

[
I_\mathrm{ph}(\psi,\theta_\odot)
]

とし、

[
I_\mathrm{tot}(\psi)
====================

\pi a^2
[
j_e(\psi;\mathbf{x})
+
j_i(\psi;\mathbf{x})
]
+
I_\mathrm{ph}(\psi,\theta_\odot)
]

を構成する。

平衡条件：

[
I_\mathrm{tot}(\psi^*)=0
]

孤立球近似では、

[
Q_\mathrm{eq}
=============

4\pi\varepsilon_0 a\psi^*
]

を用いる。

必要に応じて、

[
Q_\mathrm{eq}
=============

C_\mathrm{eff}(a,z,\kappa)\psi^*
]

へ拡張する。

---

## 8.3 光電子放出モデル

MVP では簡略モデル。

[
I_\mathrm{ph}
=============

e J_\mathrm{ph,0}
A_\mathrm{illum}
\cos\theta_\odot
P_\mathrm{esc}(\psi)
]

球形ダストでは、

[
A_\mathrm{illum}
================

\pi a^2
]

を基本とする。

`P_esc` は初期実装では以下のような簡略形。

```text
ψ <= 0:
  P_esc = 1

ψ > 0:
  P_esc = exp(-eψ / E_ph)
```

ここで (E_\mathrm{ph}) は代表光電子エネルギー。

---

## 8.4 Release kernel

表面 face (c)、粒径 (a) ごとに、

[
K_c(v,\Omega,q,a)
=================

J_{\mathrm{emit},c}(a)
P_c(v,\Omega,q|a)
]

を持つ。

DRIFT の launch sampler は、

```text
1. face を J_emit * A_face に比例して選ぶ
2. size bin を選ぶ
3. v0 をサンプリング
4. direction Ω0 をサンプリング
5. q0 をサンプリング
6. x0 = face_center + z_h n を設定
```

する。

---

## 9. BEACH 後処理または設定モデルによる release kernel 生成

DRIFT の `build-release-kernels` は、BEACH の mesh charge history から release kernel を生成する。
`--beach` を省略した場合は、`field_snapshot.h5` の surface geometry と
`release_kernel.toml` の `[source_geometry]`, `[dust]`, `[source]`,
`[launch.<model>.speed]`, `[launch.<model>.angle]` だけから仮定 release kernel を生成する。
この model-only 経路では BEACH 由来の `Q_crit_mean`, `t_charge_mean`,
`release_margin` などの diagnostics は入らない。

### 9.1 基本入力

BEACH から、

[
q_m(t),\quad \phi_m(t)
]

を読む。

target object の総電荷：

[
Q_T(t)
======

\sum_{m\in T}q_m(t)
]

---

### 9.2 z-sweep による静電仕事

各 snapshot (t_k) について、target 粒子を仮想的に

[
z=0
\to
z=z_h
]

へ移動させる。

mesh charge を frozen として、

[
F_{\mathrm{elec},n}(z;t_k)
]

を後処理で計算する。

静電仕事：

[
W_\mathrm{elec}(t_k)
====================

\int_0^{z_h}
F_{\mathrm{elec},n}(z;t_k),dz
]

を得る。

この結果から、

```text
t_k
Q_T(t_k)
W_elec(t_k)
```

のテーブルを作る。

---

### 9.3 確率伝播による速度分布

BEACH 1 回では micro-geometry の全ばらつきは得られない。
そのため、DRIFT は未解像不確かさを後処理 Monte Carlo で伝播する。

各 Monte Carlo sample (r) で、

[
W_{\mathrm{adh},r}
==================

\bar{W}*\mathrm{adh}G*{\mathrm{adh},r}
]

[
W_{\mathrm{barrier},r}
======================

\chi_{\mathrm{peel},r}W_{\mathrm{adh},r}
+
W_g
]

とする。

ここで、

* (G_\mathrm{adh})：付着力ばらつき
* (\chi_\mathrm{peel})：剥離モード補正
* (W_g)：重力仕事

である。

MVP の付着モデルは `_handoff/adh.md` の整理に従い、van der Waals 近距離付着を
pull-off force と付着仕事に分ける。接触 (i) について、

[
F_{{\rm adh},i}
===============

\eta_i
\frac{A_H R_i^*}{6z_0^2}
]

[
W_{{\rm adh},i}
===============

\eta_i
\frac{A_H R_i^*}{6}
\left(
\frac{1}{z_0}
-------------

\frac{1}{s_c}
\right)
]

とする。ここで `z0` は最小ギャップ、`s_c` は van der Waals 力の cutoff 距離、
`eta` は粗さ・アスペリティ補正である。等半径の球-球接触では
`R^*=a/2`、粒子-平面接触では `R^*=a` を使う。target 粒子の有効付着仕事は、

[
W_{\rm adh,eff}
===============

\chi_{\rm peel}
\sum_i W_{{\rm adh},i}
]

とする。`F_adh` は pull-off / force threshold 診断に使い、離脱速度や release
energy には `W_adh_eff` を使う。BEACH の mesh charge から `W_elec` を計算する
場合、点電荷 Coulomb 力は実際の力へ足さず、`F_C/F_adh` は診断・スケーリング
確認に限定する。

臨界時刻：

[
W_\mathrm{elec}(t_{\mathrm{crit},r})
====================================

W_{\mathrm{barrier},r}
]

を補間で求める。

臨界電荷：

[
Q_{\mathrm{crit},r}
===================

Q_T(t_{\mathrm{crit},r})
]

---

### 9.4 帯電時間による source flux

BEACH の charging time が物理時間として正規化されている場合、

[
t_{\mathrm{charge},r}
=====================

t_{\mathrm{crit},r}
]

とする。

そうでない場合は、

[
t_{\mathrm{charge},r}
=====================

\int_{Q_\mathrm{init}}^{Q_{\mathrm{crit},r}}
\frac{dQ}{I_\mathrm{tot}(Q)}
]

で評価する。

各 sample の emission weight：

[
w_r
===

\frac{1}{t_{\mathrm{charge},r}}
]

離脱フラックス：

[
J_\mathrm{emit}
===============

N_\mathrm{active}
\frac{1}{N_\mathrm{MC}}
\sum_r
w_r
\mathbf{1}*{Q*\mathrm{eq}>Q_{\mathrm{crit},r}}
]

---

### 9.5 離脱速度

離脱時刻を、

[
t_{\mathrm{rel},r}
==================

t_{\mathrm{crit},r}
+
f_\mathrm{over}
(t_\mathrm{eq}-t_{\mathrm{crit},r})
]

とする。

または電荷で、

[
Q_{\mathrm{rel},r}
==================

Q_{\mathrm{crit},r}
+
f_\mathrm{over}
(Q_\mathrm{eq}-Q_{\mathrm{crit},r})
]

とする。

余剰仕事：

[
W_{\mathrm{rel},r}
==================

## W_\mathrm{elec}(t_{\mathrm{rel},r})

W_{\mathrm{barrier},r}
]

並進エネルギー：

[
K_{\mathrm{trans},r}
====================

\eta_{E,r}
[W_{\mathrm{rel},r}]_+
]

速度：

[
v_{0,r}
=======

\sqrt{
\frac{2K_{\mathrm{trans},r}}{m}
}
]

C に渡す速度分布は、帯電時間重み付きで、

[
P(v_0)
======

\frac{
\sum_r w_r \delta(v_0-v_{0,r})
}{
\sum_r w_r
}
]

とする。

---

## 10. 速度・方向・電荷分布の表現

release kernel では、分布を 2 方式で保存可能にする。

### 10.1 Parametric representation

```text
velocity:
  type = "lognormal"
  mean
  sigma_ln

direction:
  type = "cone"
  axis
  theta_rms

charge:
  type = "normal"
  mean
  std
```

軽量で扱いやすい。

---

### 10.2 Histogram representation

```text
velocity_bin_edges
velocity_pdf

direction_theta_bin_edges
direction_phi_bin_edges
direction_pdf

charge_bin_edges
charge_pdf
```

BEACH postprocess の Monte Carlo 結果をそのまま保存できる。

MVP では histogram representation を推奨する。
parametric representation は補間・可視化・軽量ケース用に使う。

---

## 11. 軌道積分

### 11.1 積分器

MVP では以下のどちらかを実装する。

```text
default:
  leapfrog state x_n plus v_{n+1/2}
  Boris pusher for Lorentz E/B updates in the Fortran runner

optional:
  velocity Verlet / RK4 for non-Lorentz comparison runs
```

背景場が固定で、磁場が効く場合も速度ノルムを壊しにくい Boris 更新を標準とする。

時間刻みは、

```text
dt_dust
max_steps
max_time
```

で制御する。

---

### 11.2 衝突判定

地形 collision は MPIEMSES3D `finbound` primitive と particle path segment の
交差判定を本線にする。surface mesh は raycast、image / near-surface 補正、
可視化の補助 product として使う。

[
\mathbf{x}^n \to \mathbf{x}^{n+1}
]

が finbound primitive と交差した場合、impact event とする。

MVP では衝突した粒子は stick とする。

```text
impact:
  status = "stuck"
```

将来的に、

```text
rebound
re-launch
fragmentation
rolling on surface
```

を追加可能にする。

---

## 12. CLI 仕様

### 12.1 release kernel 生成

```bash
# BEACH history route
drift build-release-kernels \
  --field field_snapshot.h5 \
  --beach beach_charge_history.h5 \
  --charging-lut charging_lut.h5 \
  --release-config release_kernel.toml \
  --output release_kernels.h5

# model-only route
drift build-release-kernels \
  --field field_snapshot.h5 \
  --release-config release_kernel.toml \
  --output release_kernels.h5

drift inspect-release-kernels \
  --input release_kernels.h5 \
  --output release_kernel_summary.json

drift inspect-beach \
  --input beach_charge_history.h5 \
  --target-object-id 20 \
  --output beach_summary.json
```

---

### 12.2 ダスト飛翔計算

```bash
drift inspect-field \
  --input field_snapshot.h5 \
  --output field_summary.json

drift-sim drift.toml
```

---

### 12.3 prepare phase

```bash
drift build-vdist-jobs \
  --field field_snapshot.h5 \
  --targets surface \
  --output vdist_jobs.csv

drift build-vdist-runlist \
  --jobs prepare/vdist/grid/jobs.csv \
  --psi -5.0 \
  --psi 0.0 \
  --psi 5.0 \
  --command-template "python run_vdist_current.py --input {input_json_q} --output {output_csv_q}" \
  --output prepare/vdist/grid/runlist.csv

drift run-vdist-runlist \
  --runlist prepare/vdist/grid/runlist.csv \
  --log prepare/vdist/grid/execution.csv

drift collect-vdist-currents \
  --runlist prepare/vdist/grid/runlist.csv \
  --output prepare/vdist/grid/currents.csv

drift import-vdist-currents \
  --input prepare/vdist/grid/currents.csv \
  --output prepare/vdist/grid/charging_lut.h5

drift inspect-charging-lut \
  --input prepare/vdist/grid/charging_lut.h5 \
  --output charging_lut_summary.json
```

同じ流れは `drift prepare --execute --run-vdist` でも実行できる。`drift.toml` の
`[vdist] command_template` または CLI の `--vdist-command-template` で、各 target の
`output_csv` に `psi,j_e,j_i` を含む current table を書く外部 wrapper を指定する。
外部 wrapper は vdist の通常積分でも octree probability solver でもよく、DRIFT 側は
同じ CSV から `charging_lut.h5` を作る。wrapper が `solver_status` や
`statistical_error` を出せば、`drift inspect-charging-lut` で sweep 点ごとの非 OK 状態を
確認できる。
ambient electron と boundary photoelectron が EMSES 上で別 species の場合は、
wrapper が両方を species ごとに解き、負電荷捕集電流として `j_e` に合算する。
dust-origin photoemission は `P_escape(psi)` を含む `j_photo` として追加する。
DRIFT の runlist は `species_mode = auto/per_species` で `[[vdist_velocity_range.species]]`
を species ごとの job に展開できる。この場合、各 species job は `psi,j` を出し、
`collect-vdist-currents` が `species_charge` の符号で `j_e/j_i` へ合算する。
`species_mode = combined` では wrapper が target ごとに全 species をまとめて解き、
`psi,j_e,j_i` を直接出す。
標準 workflow では `drift scaffold` が `prepare/vdist/{grid,surface}/work/job_*/job.sh`
を作り、外部 scheduler で実行したあと `drift build-kernels` が
`prepare/vdist/grid/charging_lut.h5`,
`prepare/vdist/surface/surface_charging_lut.h5`,
`prepare/release_kernels/release_kernels.h5` を生成する。`drift pre-sim` は同じ
処理をローカル実行まで続ける補助経路で、`prepare_manifest.json` に各 step を記録する。
BEACH 代表 case を使う場合、`drift scaffold` は
`prepare/release_kernels/work/case_*/input.json` を作り、
`[beach_cases].command_template` があれば同じ directory に `job.sh` も作る。

---

### 12.4 解析

```bash
drift analyze \
  --input dust_output.h5 \
  --output analysis/ \
  --source-scale 0.5 \
  --source-scale 2.0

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

---

### 12.5 検証

```bash
drift validate \
  --case hdf5_schema
```

---

## 13. 設定ファイル例

### `drift.toml`

```toml
[run]
random_seed = 12345

[time]
dt = 1.0e-4
max_time = 100.0
max_steps = 1000000

[dust]
density = 3000.0

[charging]
mode = "fixed"

[photoemission]
current_density = 1.0e-5

[forces]
electrostatic = true
gravity = true
polarization = false
image_force = false
ion_drag = false
near_surface = false

[ion_drag]
ion_density = 1.0e6
ion_velocity = [0.0, 0.0, 0.0]
ion_mass_amu = 1.007276466621
coefficient = 1.0
thermal_speed = 0.0

[near_surface]
debye_length = 1.0e-3
cutoff_distance = 0.0
factor = 1.0

[collision]
mode = "stick"

[source]
scale = 1.0
release_kernels = "inputs/release_kernels.h5"
```

---

### `release_kernel.toml`

```toml
[beach_postprocess]
target_object_name = "top_particle"
launch_height_factor = 10.0
z_sweep_points = 32

[adhesion]
model = "lognormal_work"
Wadh_mean = 1.0e-15
sigma_ln = 0.7

[peeling]
model = "beta"
alpha = 3.0
beta = 2.0
min = 0.3
max = 1.0

[energy_partition]
model = "beta"
alpha = 3.0
beta = 3.0
mean = 0.5

[overcharge]
mode = "constant"
f_over = 0.2

[monte_carlo]
n_samples = 10000
seed = 777
```

---

## 14. 検証項目

### 14.1 軌道検証

#### Case 1: (E=0), (g \neq 0)

解析解：

[
\mathbf{x}(t)
=============

\mathbf{x}_0
+
\mathbf{v}_0 t
+
\frac{1}{2}\mathbf{g}t^2
]

#### Case 2: 一様 (E), 固定 (Q)

[
\mathbf{a}
==========

\frac{Q}{m}\mathbf{E}
+
\mathbf{g}
]

解析解と比較する。

---

### 14.2 帯電検証

charging LUT に解析 Maxwellian OML 電流を入れ、

[
I_e(\psi)+I_i(\psi)+I_\mathrm{ph}(\psi)=0
]

の根が期待値と一致するか確認する。

---

### 14.3 release kernel sampling 検証

以下を確認する。

```text
- sampled face probability ∝ J_emit * A_face
- velocity histogram が input distribution と一致
- direction distribution が input distribution と一致
- charge distribution が input distribution と一致
```

---

### 14.4 flux conservation

steady source に対して、

[
\dot{N}_\mathrm{emit}
---------------------

## \dot{N}_\mathrm{impact}

## \dot{N}_\mathrm{escape}

\dot{N}_\mathrm{active}
\approx 0
]

を確認する。

---

### 14.5 accumulation map 検証

単純な平面地形・一様重力場で、発射粒子が期待される落下位置分布を作るか確認する。

---

## 15. バージョン計画

### v0.1 MVP

```text
- field_snapshot 読み込み
- charging_lut 読み込み
- release_kernel 読み込み
- Q_eq による定常帯電
- Q E + mg による軌道計算
- 地形 surface collision
- stick model
- particles / accumulation / diagnostics 出力
```

---

### v0.2 BEACH postprocess

```text
- beach_charge_history 読み込み
- Q_target(t) 計算
- F_elec,n(z;t) 後処理
- W_elec(t) 計算
- 確率伝播による velocity distribution
- charging-time weighted J_emit
- release_kernel 生成
```

---

### v0.3 高度な帯電

```text
- Q_eq relaxation model
- tau_Q 使用
- shadow transition handling
- time-dependent charging option
```

---

### v0.4 追加力

```text
- polarization force
- image force correction
- ion drag (MVP: uniform ion-flow momentum-flux model)
- near-surface correction (MVP: local charged-plane surface correction)
```

---

### v1.0

```text
- DRIFTLINK pipeline との安定連携
- schema version 固定
- 主要検証ケース完了
- sample campaigns 整備
- documentation 完備
```

---

## 16. DRIFT と DRIFTLINK の関係

DRIFT は単体シミュレータ。
DRIFTLINK は workflow / integration repo とする。

```text
DRIFTLINK:
  MPIEMSES3D output conversion
  vdist execution
  BEACH execution
  DRIFT execution
  campaign management
  parameter sweep
  provenance tracking
```

DRIFT は DRIFTLINK に依存しない。
DRIFTLINK が DRIFT に依存する。

依存関係は以下。

```text
MPIEMSES3D      independent
vdist-solver    independent
BEACH           independent
DRIFT           independent
DRIFTLINK       depends on all
```

---

## 17. 設計方針

DRIFT の設計原則は以下。

```text
1. PIC には依存しすぎない
2. BEACH 内部実装には依存しすぎない
3. canonical HDF5 product を読む
4. dust transport の責務に集中する
5. source strength は線形スケーリング可能にする
6. deterministic trajectory と stochastic launch を分離する
7. 物理モデルの ON/OFF を明示できるようにする
8. 診断量を必ず出す
```

---

## 18. 最小実装で最初に作るべきもの

最初に作る実装は以下でよい。

```text
1. release_kernels.h5 を手書きまたは簡易生成できるようにする
2. field_snapshot.h5 を読む
3. charging_lut.h5 を読む
4. surface face から粒子を発射する
5. Q_eq(x) を毎ステップ解く
6. Q E + mg で軌道を進める
7. surface collision で stick
8. accumulation map を出す
```

BEACH postprocess は v0.2 でよい。
まず DRIFT 本体の飛翔計算を動かす。

---

## 19. まとめ

DRIFT は以下の役割に集中する。

[
\boxed{
\text{release kernel}
+
\text{dust flight}
+
\text{impact}
+
\text{accumulation}
}
]

DRIFT の最重要入力は、

```text
field_snapshot.h5
charging_lut.h5
release_kernels.h5
```

である。

DRIFT の最重要出力は、

```text
dust_output.h5
```

である。

初期実装では、飛翔中帯電は定常近似、

[
Q=Q_\mathrm{eq}(\mathbf{x})
]

でよい。

BEACH 連携では、BEACH は mesh charge 時系列を出し、DRIFT が後処理で

[
Q_T(t),\quad W_\mathrm{elec}(t),\quad Q_\mathrm{crit},\quad v_0,\quad J_\mathrm{emit}
]

を生成する。

この構成なら、MPIEMSES3D、vdist-solver-fortran、BEACH、DRIFT の責務が明確に分離され、DRIFTLINK で全体 pipeline を構成しやすい。
