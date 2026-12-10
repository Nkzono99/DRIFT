# 解析 Maxwell–OML 帯電モデル（level 1、暫定モデル）

`drift build-oml-charging-lut --config drift.toml` は、SI の `field_snapshot.h5` と
`plasma.toml` から、vdist を実行せずに球形ダストの電流 LUT を作る。
モデル名は `oml_maxwell`。設定と CLI は [inputs.md](inputs.md)、実行例は
[usage.md](usage.md) を参照する。prepare DAG の自動選択は後続フェーズであり、
ここでは専用 builder を明示的に呼ぶ。

## 電流と基準電位

species s の電荷を q、質量を m、基準数密度を n、温度を T、ドリフト速度の大きさを
u >= 0 とする。v_t = sqrt(2 k_B T / m)、局所プラズマ電位を phi(x)、ダスト表面の
局所プラズマに対する電位を psi、Delta = phi(x) - phi_ref とする。
基準位置の drifting Maxwellian を方向平均した速度密度は、

```text
g(v) = v / (u v_t sqrt(pi)) [ exp(-(v-u)^2/v_t^2) - exp(-(v+u)^2/v_t^2) ]   (u > 0)
g(v) = 4 v^2 / (sqrt(pi) v_t^3) exp(-v^2/v_t^2)                            (u = 0)
```

である。すべての方向が到達可能と仮定した Liouville のエネルギーフィルタを適用する。
電流密度はダスト断面積 pi a^2 当たりであり、球表面積 4 pi a^2 当たりではない。

```text
j_s(psi; x) = q n integral g(v_r) max(0, v_r^2 - 2 q (Delta + psi)/m) / v_r dv_r
範囲: v_r >= 0 かつ v_r^2 > 2 q Delta / m
I_s = pi a^2 j_s
j_e = sum(q < 0 の j_s),  j_i = sum(q > 0 の j_s)
```

到達制限と捕集障壁の大きい方を積分下端に採る。特に、背景電位で排除された粒子は
ダストが引力を与えても復活しない。従って一般には Delta を単に psi へ足すだけではない。
一方、u=0 で psi と Delta がともにその species に斥力を与える場合には
`j(psi; Delta) = j(psi+Delta; 0)` となる。

解析検証には Delta=0、chi=q psi/(k_B T) に対し、

```text
<v> = 2 v_t / sqrt(pi)
j = q n <v> exp(-chi)       (chi > 0)
j = q n <v> (1 - chi)       (chi <= 0)
```

を用いる。psi=Delta=0、M=u/v_t>0 のときは、

```text
j = q n v_t [exp(-M^2)/sqrt(pi) + (M + 1/(2M)) erf(M)]
```

となる。無ドリフト極限には安定な Maxwell 形、微小な有限 u には `expm1` を用いる。

## plasma.toml からの species 導出

`[oml] species="auto"` が既定。`[[species]]` の `species_groups` を展開し、各 entry
の値を group より優先する。従来形式の `[intp] qm/path/peth/vdri`、`[plasma] wp`、
`[emissn] nflag_emit/curf` の species 配列も読める。species index は **0 始まり**。

EMSES 正規化値を SI にする尺度 U は import と同じ `EmsesUnitSystem`、すなわち
`emout.Emout(...).unit` から求める。`[meta.unit_conversion] dx, to_c` がその入口となる。
正規化パラメータが存在する場合は、それを simulation の実際の値として優先する。

```text
q_s = sign(qm_s) e                      （既定は一価粒子）
(q/m)_SI = qm_s U_charge / U_mass
m_s = e / |(q/m)_SI|
omega_p,SI = wp_s / U_time
n_s = epsilon_0 m_s omega_p,SI^2 / q_s^2
u_s = |vdri_s| U_velocity
sigma_parallel = path_s U_velocity
sigma_perpendicular = peth_s U_velocity
k_B T_s = m_s (sigma_parallel^2 + 2 sigma_perpendicular^2) / 3
v_t,s = sqrt(2 (sigma_parallel^2 + 2 sigma_perpendicular^2) / 3)
temperature_ev = k_B T_s / e
```

`path/peth` は Gaussian の各速度成分の標準偏差であり、v_t 自体ではない。
異方的な場合は平均熱エネルギーを保存する等方温度に置き換える。ドリフト角度は使わない。
多価イオン等には SI override の charge/mass を指定する。
正規化パラメータがない場合は `[meta.physical]` / `[[meta.physical.species]]`
（こちらの `species_groups` も展開）の `mass_ratio`（電子質量比）、`qm_sign`、
`density_m3`、`temperature_eV`、`drift_velocity_m_s` を使う。共通 density と drift は
physical 親テーブルからも継承する。根拠のない温度・密度は補わずエラーとする。

`nflag_emit != 0` の放出種（境界光電子を含む）には `wp` 由来の密度を使わない。放出電流密度の正の大きさ
J は physical species の `emission_current_density_A_m2`、なければ `curf U_current_density`
から求め、半 Maxwellian の等方化として、

```text
n_eff = J / (2 e sqrt(k_B T / (2 pi m))) = J sqrt(pi) / (e v_t)
phi_ref = mean(surface.surface_phi)
```

を用いる。これはダスト自身の光電子電流とは別のプラズマ species で、負電荷なら j_e に合算する。
ambient species の phi_ref は `[oml] reference="z_upper"` が既定。
`z_lower` は下端面、`domain` は全格子の phi の算術平均。
`vdist/velocity_range.py` と同じ `phi[:, :, -1]` / `phi[:, :, 0]` / 全領域を参照するが、
ここでは常に平均を使い、加速側極値は使わない。

`[[oml.species]]` は名前、または species_index で auto entry を上書きできる。
追加 entry には charge [C]、mass [kg]、density [m^-3]、temperature_ev [eV]
または thermal_speed [m/s、v_t の定義] が必要。drift_speed は非負の m/s。
reference は上記の三つ、`surface_mean`、または数値 [V]。`enabled=false` は除外する。

TOML は `species="auto/manual"` と `[[oml.species]]` を同時には保持できない。
そのためテーブルがある場合は `species_mode="auto"`（省略時も auto）または
`species_mode="manual"` を `[oml]` に書く。manual は override テーブルだけを使い、
plasma.toml を必須にしない。temperature_ev と thermal_speed の明示的な同時指定はエラー。

## ダスト自身の光電子放出

`[photoemission] current_density` は A/m^2。球の太陽への投影面積は常に pi a^2 なので
面法線の cos 係数は掛けず、既存 `escape_probability` と同じ E_escape=2 eV を使う。

```text
j_photo = J_photo * escape_probability(psi, 2 eV)   (照明あり)
escape_probability = 1 (psi <= 0), exp(-psi / 2 V) (psi > 0)
j_total = j_e + j_i + j_photo
```

`[oml] dust_photoemission` は `none` / `uniform` / `raycast`。
J_photo>0、surface mesh と sun direction が揃うときは raycast が既定、それ以外は none。
明示的な raycast で幾何・方向が不足すればエラー。`uniform` は遮蔽を計算しない。
raycast は既存 `PhotoelectronRaycastModel` の projected index による batch query を使う。
格子点または face centre から太陽への線分が遮られれば j_photo=0、face centre は自面を除外する。
球なので裏面法線による cos gating はしない。有限 mesh に対する既存の線分判定であり、
周期像を新たに複製する処理は含めない。

## 数値積分・出力契約

無次元速度 v/v_t で Gauss–Legendre 64 点積分を行い、到達・捕集閾値とドリフトピークで
区間を分ける。上限は u+10 v_t、u が大きい場合は u-10 v_t より下の極小 tail も除く。
各 species の Delta に対して最大 4097 点の表を作り、全 psi を一括積分し、
各 node には線形補間する。異なる Delta が 4097 個以下ならその値を直接使う。
格子 node の Python 逐次ループは使わない。非常に広い phi range や極端に低温の species では
Delta 補間の解像度も誤差要因となる。大規模 HDF5 生成は計算ノードで実行する。

`[oml] psi_grid` は有限かつ厳密昇順の V 値を明示できる。既定は enabled species の
`max(k_B T_s/e)` の -12 倍から +12 倍までの等間隔 257 点。
平衡探索は vdist と共有する。最初の厳密ゼロ、なければ最初の負勾配の符号交差
（なければ最初の交差）を線形補間する。交差なしは |j_total| 最小点を採る。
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

`drift status` と `drift tool inspect-charging-lut` は status ごとの node 数を表示し、
根の無い node があれば警告と対処（`psi_grid` を広げる、`current_balance` を使う）を出す。
件数は LUT の `/charging_lut` 属性 `equilibrium_summary_json` にも保存する。
代表点 vdist から dense LUT へ kNN 補間する場合、`psi_eq` と status は補間後の `j_total` から
計算し直す。補間に使う重み付き平均は単調性を保つので、補間後も根は高々一つである。

既定の出力は drift.toml からの相対パスで、
`prepare/charging/oml_maxwell/charging_lut.h5` と `surface_charging_lut.h5`。
`targets="grid" / "surface" / "both"`、library のみの `output_dir` に対応する。
格子行は `i + nx*(j + ny*k)`（x 最速）、surface 行は face index 順。
surface の局所 phi は face centre における field phi、surface_phi は放出 species の基準に使う。
既存 `ChargingLUT`、単位、dataset、schema を維持し、root attrs に model、target_kind、node_order、
SI species と reference_phi を含む species_json、dust_photoemission、config_path を追加する。
`tau_Q` は計算・保存しない。runtime の relaxation は `charging.relaxation_time_s` も指定しない場合、従来どおり平衡値へ移る。

## 適用範囲と vdist LUT との違い

- a << 局所 Debye 長。OML 捕集領域の背景電位変化がダスト電位差に比べて小さいこと。
- drifting Maxwellian と半 Maxwellian は等方化する。方向依存、磁場に沿った到達制約、
  地形によるプラズマ粒子の遮蔽や loss cone は再構成しない。
- すべての方向が基準源へ接続できるという近似。捕捉粒子は加えない。
- test particle としてダストから場・プラズマへの逆作用はなく、dust–dust 相互作用もない。
- 放出直後の接触・微視的表面障壁を解くモデルではない。BEACH の離脱判定を代替する物理計算ではない。

vdist LUT は実際の背景場で backtrace した VDF の電流 moment を使える。
本モデルはその方向・軌道情報を等方 Maxwellian と電位差だけに置き換えた level 1 の比較基準である。
canonical product は同一なので、同じ forward runner に投入してモデル差を比較できる。

## 飛翔中の過渡帯電（Phase 6）

`[charging] mode="current_balance"` を level 1–3 の init 既定値とする。
level 0 と Fortran parser の未指定時は従来どおり `fixed`。
この runtime は OML と vdist の同じ canonical LUT を使う。

```text
C(a) = 4 pi epsilon_0 a
psi = Q/C                         [V、局所プラズマに対するダスト表面電位]
dQ/dt = pi a^2 J(x, psi)          [A]
J = j_total                       [A/m2、投影面積 pi a^2 当たり]
  = j_e + j_i + j_photo           [j_total が無い場合、j_photo は任意]
```

面積係数を 4 pi a^2 に変更してはいけない。光電子電流は既に LUT に含まれるので
runtime で `[photoemission] current_density` を再加算しない。
粒子の macro weight は電荷更新率にも到着率にも掛けない。Q は実粒子 1 個の電荷である。

### 空間・電位補間と時間積分

runner の drift–kick 更新の drift 後の位置 `x_(n+1)` で評価する。
`psi_eq` と同じ trilinear node weight で各 psi における電流を合成し、psi 軸は線形補間する。
空間補間は既存 runner と同じ local-grid/ghost 範囲への clamp を継承する。drift 後の
位置が担当領域の ghost を越えれば端 node の値を使うため、そのような大きい変位では
時間刻みや分割を見直す必要がある。このフェーズでは領域移送・ghost 幅の規則を変更しない。
psi_grid の外側は **端の 2 点を結ぶ直線で外挿** する。外挿はモデルの有効範囲を
拡張する物理的根拠ではなく数値規則であり、必要なら LUT の範囲を広げる。

```text
Q_(n+1) = Q_n + dt pi a^2 J(x_(n+1), Q_(n+1)/C)
h = dt a / (4 epsilon_0)
F(psi) = (psi - psi_n)/h - J(x_(n+1), psi)
```

通常は psi_n と安定な電流零点の間で bracket を作る。node の psi_eq の空間平均は
電流曲線の空間平均の零点と一致するとは限らないため、前者を探索の目安として
後者の区分線形な零点を求める。近傍の区間が単調非増加なら解は psi_n とこの零点の間に
あり、過大な時間刻みでも overshoot しない。secant / Illinois 法を使い、4 回ごと、
または secant が bracket の外へ出た場合は二分法に切り替える。

**強剛性の定常極限**: 安定な単調電流かつ `dt/tau_local >= 1000` の場合は、
`tau_local = -C/(pi a^2 dJ/dpsi)` を零点の segment 勾配から求め、その零点を直接採用する。
これは定常極限を round-off 精度で再現するための明示的な近似である。
厳密な backward Euler だけでは、線形電流でも dt=1000 tau で初期偏差の 1/1001 が残る。
この分岐以外は backward Euler であり、dt/tau が微小なら explicit Euler と一次まで一致する。
`tau_Q` dataset はこの新モードには使わない。

非単調、通常の bracket が得られない、または補間に関与する node の
`equilibrium_status` が 0 以外（根なし・複数交差・電流なし）の場合は、psi_grid の各 segment で
F の符号交差を探索する。複数の bracket があれば psi_n に最も近い区間、同距離なら
低電位側を選ぶ。全区間で bracket がなければ explicit Euler を psi_grid の両端に clip
した値を採る。これは診断付き fallback であり、物理的に信頼できる定常解を保証しない。

各 rank の `drift_diagnostics.txt` に `charging_updates`, `charging_iterations`,
`charging_bisections`, `charging_fallbacks`, `charging_no_bracket`,
`charging_stiff_limits`, `charging_extrapolations` を記録する。
外挿回数は psi 軸の範囲外での電流評価数であり、粒子数ではない。
`charging_extrapolation_warning=1` はその rank で一度以上外挿したことを示す。
粒子ごとの警告は出力しない。OpenMP のカウンタ集約は排他制御する。

### 離散到着による確率的帯電

`mode="stochastic"` は LUT の j_e<=0、j_i>=0 と、存在すれば j_photo>=0 を必要とする。
`j_total` のみから species 到着率を分離できないため、これを代用してはならない。
負の electron 捕集、正の ion 捕集、dust-origin photoelectron の離脱を独立な Poisson 到着とする。

```text
lambda_e  = dt_sub pi a^2 |j_e(psi)| / e
lambda_i  = dt_sub pi a^2 j_i(psi) / e
lambda_ph = dt_sub pi a^2 j_photo(psi) / e
Q <- Q + e (-N_e + N_i + N_ph),  N_s ~ Poisson(lambda_s)
```

各 substep で現在の Q から psi と到着率を再評価し、期待 **合計到着数** が
`[charging] stochastic_max_mean_per_substep` 以下となるよう dt_sub を決める。
既定値は 0.25。有限かつ正の設定を要求し、1 より大きい設定も runtime では 1 に抑える。
正味到着数が相殺される場合も subcycle を省略しない。
電位外挿で species の電流符号が反転した場合、到着率はゼロに抑え、外挿回数は記録する。
既存 PCG64 の rank / thread stream を使い、seed・rank 配置・thread 配置・粒子処理順が
同じなら再現する。rank 数や thread 数を変えた bit 一致は要求しない。
`charging_stochastic_substeps` に実行した substep 数を残す。
粒子 weight に依存しない shot noise であり、個々の macro particle が独立な実粒子の
電荷履歴を代表する。大粒子、高密度、長い dt では離散到着の計算量が大きくなる。

### 時間尺度、適用範囲、既存モード

計画 section 7 の目安では、太陽風（n~5e6 m^-3、10 eV）における a=1 μm の
荷電時間は ~100 s、表面光電子鞘（n~1e8–1e9 m^-3）でも秒程度である。
~1 s の弾道飛行より遅い、または同程度の場合は瞬時平衡近似が適切でなく、
LUT 電流を積分する `current_balance` を物理計算の基本とする。
これらはオーダーの目安で、実際の時定数は種組成・温度・光電子・半径・局所電流勾配による。
|Q|/e が小さい場合（a=0.1 μm、|psi|=3 V なら ~200 個）は確率的モデルも検討する。
定常近似が妥当なのは荷電時間が飛行・環境変化の時間尺度より十分短い極限である。

- `fixed`: 飛翔中の電荷を固定する。
- `equilibrium`: 補間した psi_eq から Q=C psi_eq を毎 step 設定する。既存挙動を維持する。
- `relaxation`: `Q_eq+(Q-Q_eq) exp(-dt/tau_Q)`。`charging.relaxation_time_s`（秒）を指定すると LUT の tau_Q に優先する。両方から正の値を得られない場合は平衡へ移る。
  後方互換用として残し、物理計算には電流の非線形性を含む current_balance を優先する。
- `explicit`: 既存の予約モード。Fortran runner での電荷更新を追加しない。

新モードも静的な背景 LUT の test-particle モデルであり、背景プラズマの時間発展、
ダストによる場への逆作用、多価粒子・二次電子・相関した到着を新たに解かない。
Poisson モデルの電荷変化単位は ±e（単価の到着近似）。LUT の物理精度と psi 解像度が
時間積分の精度の上限になる。

### Reader と rank ごとのメモリ

HDF5 current datasets は Python 契約の `[node, psi]`、node は x 最速。
primary の所有領域と ghost node の行ブロックだけを読み、secondary 再割当時は
既存 OhHelp の可変長 broadcast で同じ node 順の電流・status を更新する。
psi_eq/tau_Q は従来の固定成分数の field broadcast のままとする。
current_balance は j_total（無ければ species の合計）を 1 配列、stochastic は
j_e/j_i と任意の j_photo を 2–3 配列保持する。equilibrium/relaxation は psi_eq が
あれば電流を読まず、psi_eq が無い旧 LUT の場合だけ一時的に読んで平衡値を求める。
fixed/explicit は電流を読まない。

電流配列の常駐量は **nodes_local * npsi * 8 bytes * 配列数**。
nodes_local には ghost を含み、secondary が active なら両領域の node 数を足す。
これに psi_grid（8*npsi）、status（8*nodes_local）、従来の psi_eq/tau_Q と
OhHelp buffer の領域が加わる。row-block read / species 合算と broadcast のため、
初期化・refresh のピークにはローカル電流配列の一時コピーも必要となる。
全 rank にグローバル電流を複製しないが、dense `[node, psi]` product のディスク量と
総メモリ量は依然として node 数と npsi の積に比例する。大格子への対応は未決事項である。

## vdist（batch backend）

`[pipeline] charging = "vdist"` は、既定では vdist-solver-fortran >= 1.8 の
`vdsolverf-batch` を実行する。`backend = "command"` は従来の wrapper/runlist/CSV 経路。
batch は背景 EMSES 場を一度 field bundle にし、target と species ごとに VDF を backtrace して
全 psi の OML flux moment を同時に積分する。ダストは静止系、psi は局所プラズマ電位からの
差で、実行中のダスト速度に合わせた VDF shift は行わない。

```text
F_s(psi) = integral p_s(v) |v| max(0, 1 - 2 qm_s psi / |v|^2) d^3v
j_s,SI   = q_s,SI * n_multiplier,s,SI * V_unit * F_s,EMSES
I_s      = pi a^2 j_s
```

F の速度単位を SI に直す因子は **V_unit を 1 回**。psi は入力時に Phi_unit で割る。
canonical LUT の j は A/m²、psi は V。負電荷 species を j_e、正電荷 species を j_i に合算し、
solver_status は species 間の最大値、statistical_error は
`sqrt(sum_s (q_s n_multiplier,s V_unit flux_error_s)^2)` とする。
vdist の flux_error は terminal box 内のサンプル変動量であり、統計的な信頼区間でも厳密な上限でもない。

### source ごとの密度係数

確認した vdist source は `src/core/probabilities.f90` の
`new_MaxwellianProbability` / `maxwellianProbability_at` と
`src/emses/emses_simulator_builder.f90` の source 登録処理。

- **外部境界 Maxwellian**: coefficient=1 の PDF。共有 SI species resolver が
  `n = epsilon_0 m (wp / t_unit)^2 / q^2`（または SI density override）を求めて掛ける。
- **明示的な放出 patch (`nepl > 0`, `nflag_emit != 0`)**: PDF は既に
  `C_patch = curf_or_curfs / I(u_normal, sigma_normal)` 倍される。
  `curfs >= 0` が patch ごとの優先値。vdist の実装する
  `I(u,sigma) = u/2 * (1 + erf(u/(sqrt(2)*sigma))) + sigma/sqrt(2*pi) * exp(-u^2/(2*sigma^2))`
  は単位密度 Gaussian の外向き片側 flux。`u_normal` は放出向きへの drift 射影、
  `sigma_normal = path`、接線方向の sigma は `peth`（いずれも EMSES 速度単位）。
  C は curf/curfs に対応する物理的な電荷等価密度で、macro 粒子数ではない。
  patch ごとに C が異なるため、DRIFT では F を再正規化しない。
  `n_multiplier = rho_unit / abs(q_SI)` とし、
  `j_SI = sign(q_SI) J_unit F_EMSES`（`J_unit = rho_unit V_unit`）とする。
  curf/curfs の係数を再度掛けず、patch 間の違いも F のまま保つ。
- **raycast 光電子 (`use_raycast`, `nflag_emit = 2`, `nepl = 0`)**:
  PDF は外向き・日照 gate のある `2 * Maxwellian`。curf は PDF に入らない。
  OML と同じ等方化 half-Maxwellian 密度
  `n_half = J_emit / (abs(q) * v_t / sqrt(pi))`, `v_t = sqrt(2 kT/m)` を掛ける。
  これはゼロドリフト・等方分布の正規化。ドリフトや異方性が強いときの換算は **暫定**。
  `density_normalization = raycast_half_maxwellian_provisional` を batch input.json に残す。

`[[vdist.species]] density` は上記 n_multiplier の明示 override とし、正規化 label に
`:density_override` を付ける。同じ species に raycast と明示 patch が混在すると、一方は密度 1、
他方は C_patch 倍で単一の係数にできないため prepare は拒否する。source 分離が必要。

この patch 正規化は vdist 1.8 で修正済みで、1.8 が最低要件。
erf helper に `sqrt(2)*sigma_normal` と放出向き drift を名前付き引数で渡すため、
旧実装の幅・引数順の不整合はない。DRIFT の `rho_unit/abs(q_SI)` 係数はそのまま正しく、
余分な sqrt(2) 補正や curf の再乗算はしない。

### target と速度範囲

既存 grid/surface 代表点選択を使い、surface は face centre から outward normal 方向へ
`surface_offset * length_unit` 移動する。移動後の位置で phi を評価する。位置を domain 内に
clamp しないため、offset はプラズマ領域内に収まる値を設定する。

thermal tier 1 の SI box は次の cube とする。

```text
vmax = sqrt(max(0, (abs(u) + coverage_sigma*sigma)^2
                  + 2*q*(phi_ref - phi_target)/m)) * (1+margin_fraction) + margin_speed
box  = [-vmax, vmax]^3
sigma = sqrt(kT/m) = v_t/sqrt(2)
```

coverage_sigma=5、margin_fraction=0.2、margin_speed=0 が既定。
異方 EMSES source では最大 principal sigma を用いて全成分を保守的に覆う。
reference は共有 species resolver の平均電位（外部境界は z_upper、放出種は surface_mean）を
既定とし、species override で変更できる。manual tier 0 は既存 speed_quantile と
energy bound を使う。各 target の range_source を input.json に保存する。
root 自動拡張は safety net であり、tail・時間刻み・細分化予算の収束を別途確認する。
tier 2 `mode="autorange"` は別の forward-trace range job を先に実行し、
包含 grid cell / offset 後の最近傍 surface cell の異方 box を使う。
無効 surface cell は近傍 union、なお無効または非対応 source は上の tier 1 へ戻す。
いずれも共通 margin を一度適用する。設定・node/cell 規約・二段階投入は
[入力仕様](inputs.md#tier-2-vdist_velocity_rangeautorange) と [usage](usage.md#level-2-の-autorangetier-2) を参照。

j_photo は共有した dust-origin photoemission helper で `[oml] dust_photoemission` と
`[photoemission]` の同じ規則を適用する。背景の EMSES 光電子 species は負電荷種として j_e に入る。
代表点電流は既存 feature kNN で dense grid/surface LUT へ展開する。
OML の小粒径・無衝突・捕集領域内の弱い背景電位変化の仮定、および source につながらない
捕捉粒子を含まない制約は vdist でも残る。

## Fortran runner の診断（平衡が無い node）

`equilibrium` / `relaxation` モードでも runner は `equilibrium_status` を読み、粒子位置の
補間 stencil（重みのある node）の最大 status が 0 以外なら件数を数える。rank ごとの
`drift_diagnostics.txt` に次を出す。

| key | 意味 |
|---|---|
| `charging_no_equilibrium_lookups` | 根の無い node を含む帯電更新の回数 |
| `charging_no_equilibrium_by_status` | status 1,2,3,4,その他 の内訳 |
| `charging_no_equilibrium_warning` | 1 なら上記が 1 回以上ある |

`current_balance` / `stochastic` モードは平衡が無くても電流に従って電荷を時間発展させるため、
この件数は数えない（`charging_fallbacks` などの既存診断を見る）。
