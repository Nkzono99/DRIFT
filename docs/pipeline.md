# DRIFT Pipeline Design

この文書は、MPIEMSES3D、vdist-solver-fortran、BEACH、DRIFT をつなぐ
運用 pipeline の設計メモです。実装済みの scaffold / pre-simulation と、今後
DRIFTLINK 側に持たせる campaign 管理を分けて記述します。

## 基本方針

MPIEMSES3D の simulation directory は入力として扱い、DRIFT/DRIFTLINK の case
directory を別に作ることを推奨します。EMSES 側の `plasma.toml`、出力 HDF5、
`mpiemses3D`、`job.sh` は provenance として参照し、派生 product、job plan、
checkpoint、log は case directory 側に置きます。

```text
case-A/
  drift.toml
  release_kernel.toml
  inputs/
    field_snapshot.h5
    plasma.toml
    charging_lut.h5
    release_kernels.h5
  prepare/
    vdist/
      job.sh
      run_vdist.sh
      work/
      grid/
        jobs.csv
        runlist.csv
        currents.csv
        charging_lut.h5
        work/job_000000/{input.json,job.sh,currents.csv}
      surface/
        jobs.csv
        runlist.csv
        currents.csv
        surface_charging_lut.h5
        work/job_000000/{input.json,job.sh,currents.csv}
    release_kernels/
      beach_case_plan.csv
      release_kernel_assignment.csv
      release_kernels.h5
      work/case_000000/{input.json,job.sh,beach_charge_history.h5}
    prepare_manifest.json
  run/
    raw/
    staging/
  output/
    dust_output.h5
  analysis/
```

DRIFT 本体は canonical HDF5 product を扱います。大規模な
job 分割、再実行、代表 case 選定、HPC scheduler script 生成は DRIFTLINK 側の
責務に寄せます。

## Product DAG

推奨する依存関係は次の通りです。

```text
MPIEMSES3D plasma.toml + output
  -> field_snapshot.h5

field_snapshot.h5 + vdist-solver-fortran
  -> surface_velocity_distribution.h5
  -> charging_lut.h5
  -> surface_charging_lut.h5

surface_velocity_distribution.h5 + local field/geometry diagnostics
  -> beach_case_plan.csv
  -> BEACH representative cases
  -> beach_charge_history.h5
  -> release_kernel_assignment.csv
  -> release_kernels.h5

field_snapshot.h5 + release_kernel.toml
  -> release_kernels.h5      # model-only route; BEACH を仮定で置き換える場合

field_snapshot.h5 + charging_lut.h5 + release_kernels.h5
  -> Fortran runner
  -> dust_output.h5
```

`field_snapshot.h5`、current 場、release kernel は SI 単位の canonical product ですが、
MPIEMSES grid の node/face 対応は保持します。Fortran runner は field、charging、
release、surface、finbound primitives を HDF5 から直接読みます。

現実装の `drift scaffold` は、`drift.toml` の次の設定で代表 case plan を作ります。

```toml
[beach_cases]
representative_count = 64
assignment_neighbors = 3
# assignment_sigma = 0.0  # 未指定または 0 なら距離分布から自動推定
# velocity_distribution = "products/surface_velocity_distribution.h5"
# velocity_distance_metric = "hellinger"
# velocity_weight = 1.0
# feature_weight = 0.25
```

`representative_count` が正のとき、prepare は `beach_case_plan.csv` と
`release_kernel_assignment.csv` を出力します。`--beach-representative-count` を
渡すと TOML の値を上書きします。

## Current Kernel

current-phi kernel は、スパコン上の 1 scheduler job で全 target を処理する設計で
よいです。ただし、job 内部では target catalog、chunk、checkpoint を持たせます。

```text
prepare/vdist/{grid,surface}/jobs.csv
  target_id
  target_kind = grid | surface
  emses_index
  position
  normal
  psi_grid
  field diagnostics

prepare/vdist/{grid,surface}/currents.csv
  target_id
  psi
  J_e(psi)
  J_i(psi)
  status
  provenance
```

1 target の 100x100 速度分布が 100 core で数十秒程度なら、1000 core x 数日で
数万 target 規模は現実的な可能性があります。一方で、全 3D grid node を常に
そのまま解くと target 数が大きくなりやすいので、まず target catalog に必要な
node/face を明示し、途中再開できる形にしておくのが重要です。

## Velocity Range Planning

初期実装では、既知境界速度分布の quantile speed と energy bound から、target ごとの
速度範囲 hint を作ります。`drift.toml` では次を使います。

```toml
[vdist_velocity_range]
enabled = true
reference = "z_upper"
reference_phi_mode = "accelerating_extreme"
margin_fraction = 0.2
margin_speed = 0.0

[[vdist_velocity_range.species]]
name = "electron"
charge = -1.602176634e-19
mass = 9.1093837015e-31
speed_quantile = 2.0e6
```

target の速度上限は

```text
0.5*m*v^2 + q*phi = const
v_max = sqrt(max(0, v_q^2 + 2*q*(phi_ref - phi_target)/m))
speed_max = v_max * (1 + margin_fraction) + margin_speed
```

で見積もります。これは厳密な support ではなく、vdist solver が速度 grid を張るための
保守的な hint です。`reference_phi_mode = "accelerating_extreme"` では、正電荷なら
参照境界の最大 `phi`、負電荷なら最小 `phi` を使います。`build-vdist-runlist` はこの
結果を target JSON の `velocity_range` に展開します。

将来方針:

- `plasma.toml` の boundary / periodic / surface 設定に基づき、z 層固定ではなく
  参照境界を自動選択する。
- 計算済みの `surface_velocity_distribution.h5` / grid velocity distribution から
  support envelope を保存し、隣接 cell の速度範囲初期値として使う。
- `(x, v) -> (x_boundary, v_boundary)` の characteristic map を cache し、分布そのものを
  中間境界条件にせず、Liouville 写像の再利用で support refinement を行う。
- velocity range の端に分布質量が残る target だけを adaptive に再計算する。

## Release Kernel

BEACH は 1 case あたり数百 core で数時間かかる想定なので、全 surface face または
全 grid で直接実行するのは現実的ではありません。vdist-solver-fortran で得た
surface 速度分布は比較的安い product として全 face で作り、そこから代表 case を
選びます。

推奨 flow:

```text
surface face 全体
  -> face ごとの surface_velocity_distribution.h5
  -> 分布、局所場、幾何、照射条件で距離を定義
  -> clustering / adaptive sampling で代表 face を選ぶ
  -> 代表 face だけ BEACH を実行
  -> 非代表 face は代表 case の距離重みで補間
  -> release_kernels.h5 へ展開
```

代表 case は、全体を均等に粗く覆うより、局所変動が大きく release flux への寄与が
大きい領域へ重点配置します。優先度の例は
`area * expected_flux * nearest_distance * release_uncertainty` です。

現在の prepare 実装では、`surface_velocity_distribution.h5` を渡せる場合は
回転不変な速度分布距離を使います。`pdf(face, v_n, v_t, phi)` は phi 方向を集約し、
`pdf(face, v_n, v_t1, v_t2)` は `v_t = sqrt(v_t1^2 + v_t2^2)` の radial bin に集約します。
その後、正規化した axisymmetric distribution に Hellinger 距離
または Jensen-Shannon 距離を適用します。`drift build-release-kernels --beach`
は代表 case の BEACH 結果を assignment に従って release source へ展開します。
BEACH 代表 case の妥当性をまだ固定しない段階では、`drift build-release-kernels`
を `--beach` なしで使い、`release_kernel.toml` の analytic / histogram launch model
から同じ canonical `release_kernels.h5` を作れます。

`surface_velocity_distribution.h5` が無い場合は、surface face の `phi`, `E_n`,
`|E_t|`, face area, normal, surface charge, illumination, solar incidence と、
利用可能なら surface vdist current summary を使います。標準化した feature 空間で
deterministic farthest-point selection を行い、非代表 face は近傍代表 case へ
`exp(-(d/sigma)^2)` で割り当てます。

## 回転方向の扱い

BEACH 側で周期境界を使い、表面法線まわりの方位角が release 結果の差に繋がらない
なら、代表 case 選定ではその角度差を距離から除外できます。平らな周期粒子層 model
では、法線まわりの回転を同一視するため、prepare は axisymmetric distribution へ
集約して距離を計算できます。

既定案:

```text
d_rot(P, Q) = min_theta d(P, rotate_around_normal(Q, theta))
```

実装済みの既定経路は次です。

```text
P_axisym(v_n, v_t) = sum_phi P(v_n, v_t, phi)
P_axisym(v_n, v_t) = sum_{v_t1,v_t2 in radial bin} P(v_n, v_t1, v_t2)
d(P,Q) = Hellinger(normalize(P_axisym), normalize(Q_axisym))
```

これは BEACH model、境界条件、局所場、照射条件、micro-geometry が法線まわりの
回転に対して等価な場合に安全です。接線電場の向き、太陽入射方位、非対称な
micro-geometry、周期境界と整合しない入力が release に効く場合は、方位角平均で
情報を落とさず、将来的に `d_rot(P, Q) = min_theta d(P, rotate(Q, theta))` 型へ
切り替えます。


## 代表 Case の距離特徴

速度分布だけでなく、release 結果に効く scalar diagnostics も距離に含めます。

```text
feature(face) =
  velocity_distribution
  + phi, |E|, E_n, |E_t|
  + Q_eq_release, psi_eq_release, current scale
  + illumination_flag, solar_incidence_angle
  + face area, normal, curvature proxy, primitive type
  + expected incident/release flux
```

速度分布の距離は Hellinger distance または Jensen-Shannon distance を第一候補に
します。連続速度空間での移動量を強く見たい場合は Wasserstein distance を追加候補
にしますが、初期実装では計算量と安定性を優先します。

非代表 face への割り当ては、近傍の代表 case `k` に対して

```text
w_k(face) = exp(-(d_rot(face, rep_k) / sigma)^2)
```

を正規化して使います。hard assignment では最近傍 1 case のみ、soft assignment
では上位 K case を使います。`release_kernel_assignment.csv` には最近傍距離、
有効代表数、重み entropy、外挿 flag を保存し、後から BEACH 代表点を増やすべき
場所を診断できるようにします。

## 実装ステータス

現状の DRIFT repository には、MPIEMSES3D import、field/surface/finbound を含む
`field_snapshot.h5`、surface/grid vdist prepare、BEACH charge-history
postprocess、BEACH 代表 case plan、Fortran runner が入っています。

次の項目は運用設計中です。

- `surface_velocity_distribution.h5`
- 回転同値な速度分布距離
- BEACH 代表 case adaptive refinement
- DRIFTLINK による HPC job orchestration
