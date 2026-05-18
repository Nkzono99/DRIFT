# 物理モデル

DRIFT は forward のテスト粒子手法を基本にします。ダスト粒子は背景場に影響を
返さない粒子として扱い、軌道、衝突、統計量を後処理可能な形で記録します。
詳細な物理モデル案は [../SPEC.md](../SPEC.md) を参照してください。

## 現在実装済み

一様電磁場中の荷電粒子の 1 step 更新だけを実装しています。

```text
dv/dt = (q/m) (E + v x B)
dx/dt = v
```

Python MVP の trajectory integrator は velocity Verlet です。Fortran の
`drift_advance_uniform` は ABI 確認用の 1 step semi-implicit Euler として
残しています。詳細仕様で必要精度が決まったら、Boris、Runge-Kutta、adaptive
step などに置き換えます。

## 今後固める項目

- ダストの質量・半径・密度の関係。
- 背景プラズマ、光電子、二次電子放出の扱い。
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
