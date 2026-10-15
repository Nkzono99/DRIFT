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

`nflag_emit=2` の境界光電子には `wp` 由来の密度を使わない。放出電流密度の正の大きさ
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
`equilibrium_status` は 0=根あり、1=区間内に根なし、2=複数交差。
厳密ゼロがあれば既存規則どおり status=0。status=1 は psi_grid の見直しを要する。

既定の出力は drift.toml からの相対パスで、
`prepare/charging/oml_maxwell/charging_lut.h5` と `surface_charging_lut.h5`。
`targets="grid" / "surface" / "both"`、library のみの `output_dir` に対応する。
格子行は `i + nx*(j + ny*k)`（x 最速）、surface 行は face index 順。
surface の局所 phi は face centre における field phi、surface_phi は放出 species の基準に使う。
既存 `ChargingLUT`、単位、dataset、schema を維持し、root attrs に model、target_kind、node_order、
SI species と reference_phi を含む species_json、dust_photoemission、config_path を追加する。
`tau_Q` は計算・保存しない。runtime の relaxation は緩和時間がない場合、従来どおり平衡値へ移る。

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
