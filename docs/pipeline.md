# DRIFT Pipeline

## 宣言と DAG

`drift.toml` を設定入口とし、`[pipeline]` の 3 つの source 宣言から step を導きます。
`level` は init の preset ID です。宣言を編集した場合はその宣言が実体になります。
`release_config` の既定は `release_kernel.toml`。相対 path は config の directory が基準です。

| 宣言 | 内部 step / 入力 | 外部 job | product |
|---|---|---|---|
| fields=uniform | 原則不要。release builder/runner が必要とする平面 snapshot を小さく合成 | なし | 必要時 inputs/field_snapshot.h5 |
| fields=mpiemses | 計算済み MPIEMSES3D を import。fields/domain/photoemission/力設定の更新キーを表示 | なし | inputs/field_snapshot.h5, inputs/plasma.toml |
| fields=file | field_snapshot の HDF5 schema 検証 | なし | 指定ファイル |
| charging=fixed | なし | なし | なし |
| charging=oml_maxwell | field + plasma/手動 species から OML 積分。release が必要なら surface も生成 | なし | products/charging_lut.h5, 必要時 surface_charging_lut.h5 |
| charging=vdist | field + plasma → jobs.csv → runlist.csv。外部出力を collect/import | vdist_grid, vdist_surface の各 1 job | products/charging_lut.h5, products/surface_charging_lut.h5 |
| charging=file | grid LUT と必要な surface LUT の schema 検証 | なし | 指定ファイル |
| release=model | field + release_config、必要なら surface LUT → release builder | なし | products/release_kernels.h5 |
| release=beach | field/geometry + 任意 velocity distribution → case plan / assignment。全 history を収集 | 代表 case ごとに 1 job | products/release_kernels.h5 |
| release=file | release_kernels の HDF5 schema 検証 | なし | 指定ファイル |

surface LUT の条件は release config の `launch.charge_model = "surface_equilibrium"` または
`source.use_charging_lut_release_gate = true` です。BEACH の代表点選定は field/geometry を
使って vdist と独立に準備します。vdist が後から完成しても代表点を変えません。
追加の velocity-distribution 特徴量は `[beach_cases] velocity_distribution` で明示します。
従来 tool 経路の current summary 付き case-plan 生成も引き続き使えます。

```text
mpiemses import / supplied field / synthetic uniform surface
  ├── OML ───────────────────────────────────┐
  ├── vdist jobs → external currents → LUT ──┤
  └── BEACH plan → external histories ───────┤
release_kernel.toml + field + required LUT ──┴→ release_kernels.h5
```

## 状態と鮮度

`prepare/state.json` が新 workflow の状態です。step は name、category、依存 step、status
(`done`, `pending_external`, `missing_input`, `stale`, `failed`)、input fingerprints、output paths、
output fingerprints、created/updated/completed timestamps、message を記録します。

- ファイル入力: size + mtime_ns。64 MiB 未満は sha256 も記録。
- TOML 設定: step が読む section/キーを canonical JSON（キー順ソート、空白なし）にして sha256。
  release config も意味上の内容を使い、コメント追加だけでは再構築しない。
- 入力 fingerprint の相違、出力の欠損・変更、依存 step の未完了で鮮度を失う。
  無関係な `[output]` / `[time]` の変更では prepare product を再構築しない。
- status は保存済み状態と現ファイルを比較する読み取り専用操作。
- 外部 job は全 expected output があれば done。vdist は全 per-target currents.csv が必要。
  非同期 scheduler は監視しないため、未完了 job の submitted は出力が揃うまで維持する。
- stale な外部入力で prepare を再実行すると、旧 work/job directory を `prepare/archive/` に
  退避して再生成する。過去の currents/history を新 job の完了として使わない。
- 完成済み product は内部 step が再生成するまで stale と表示する。

prepare は実行可能な内部 step を順に進め、外部計算待ちは状態を残して正常終了します。
2 回目以降は欠損・stale step だけを処理します。`--only` はカテゴリを限定し、依存 step を
暗黙実行しません。build は collection/product step のみに限定し、欠損一覧付きで失敗します。
`--allow-missing` は不完全 step を保留します。

新 workflow は prepare_manifest.json を生成しません。旧 `drift tool prepare/scaffold/pre-sim`
と旧 build/inspect API が使う manifest は互換用として残します。
`drift tool inspect-prepare --input prepare/state.json` も新状態を読めます。

## Job directory

```text
case/
  drift.toml
  release_kernel.toml
  inputs/{field_snapshot.h5,plasma.toml}
  products/{charging_lut.h5,surface_charging_lut.h5,release_kernels.h5}
  prepare/
    state.json
    jobs/
      vdist_grid/{input.json,job.json,job.sh,status.json,log/}
      vdist_surface/{input.json,job.json,job.sh,status.json,log/}
      beach_0000/ -> ../release_kernels/work/case_000000/
      beach_0001/ -> ../release_kernels/work/case_000001/
    vdist/{grid,surface}/
      jobs.csv
      runlist.csv
      currents.csv
      work/job_000000/{input.json,job.sh,currents.csv}
    release_kernels/
      beach_case_plan.csv
      release_kernel_assignment.csv
      work/case_000000/{input.json,job.json,job.sh,status.json,log/,beach_charge_history.h5}
    archive/
  output/dust_output.h5
  analysis/
```

vdist aggregate job は同じ Python environment の `drift tool run-vdist-runlist` を実行します。
BEACH job は従来 case work へのリンクです。job.json は kind、所属 step、expected outputs を
記録します。submit 後の status.json は投入時刻、展開 command、stdout/stderr と scheduler
output、return code、解析できた job id を記録します。local 実行では終了時刻も記録します。

`[jobs.vdist]` / `[jobs.beach] launcher_template` には scheduler を明示します。placeholders は
`{job_sh}`, `{job_sh_q}`, `{job_dir}`, `{job_dir_q}`, `{name}`。既定 launcher はありません。
`--local` は bash を順次実行、`--dry-run` は展開だけで状態を変更しません。
failed / missing output は再投入対象、submitted / done は再投入しません。
scheduler の完了検知・cancel・ジョブ依存チェーン・大規模 batch 分割は今後の拡張です。

runtime path と生成先の整合は prepare 開始時に検証します。non-file charging/release の
生成先は products/ に固定し、違う場合は修正行を表示します。file source は任意 path を
検証して使用します。MPIEMSES3D import に伴う既存の config 更新以外で runtime path を
書き換えることはありません。

以下は数値 product と将来の大規模運用に関する設計メモです。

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
または Jensen-Shannon 距離を適用します。`drift tool build-release-kernels --beach`
は代表 case の BEACH 結果を assignment に従って release source へ展開します。
BEACH 代表 case の妥当性をまだ固定しない段階では、`drift tool build-release-kernels`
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
- production 規模の batch 分割と scheduler dependency/campaign 管理
