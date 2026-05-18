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

## 帯電モード

`[charging] mode = "equilibrium"` では各 step で `Q=Q_eq(x)` にします。
`[charging] mode = "relaxation"` では `charging_lut.h5` の `tau_Q` を使い、
次の緩和式を解析的に 1 step 更新します。

```text
dQ/dt = (Q_eq(x) - Q) / tau_Q(x)
```

`tau_Q` が無い、または `tau_Q <= 0` の場合は equilibrium と同じ扱いに
フォールバックします。
