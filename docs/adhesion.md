# BEACH Adhesion Model

`_handoff/adh.md` の内容を DRIFT/BEACH 後処理用に整理した付着モデルです。

MVP では、月面外部の毛管力は無視し、接触近傍の van der Waals 付着を
release barrier として扱います。BEACH の mesh charge 後処理で得る静電仕事
`W_elec` と二重計上しないため、点電荷 Coulomb 力は実力に足さず、
`F_C/F_adh` は診断用途に限定します。

接触ごとの pull-off force:

```text
F_adh = eta A_H R* / (6 z0^2)
```

接触ごとの付着仕事:

```text
W_adh = eta A_H R* / 6 * (1/z0 - 1/s_c)
```

target 粒子全体の有効 barrier:

```text
W_adh_eff = chi_peel * sum_i W_adh,i
```

`z0` は最小ギャップ、`s_c` は van der Waals 力の cutoff 距離、`eta` は
粗さ・アスペリティ補正、`chi_peel` は剥離・転がり補正です。
等半径の球-球接触では `R* = a/2`、粒子-平面接触では `R* = a` を使います。

`drift build-release-kernels` は `[adhesion] model = "vdw_work"` のとき、
このモデルから `F_adh_mean`, `W_adh_mean`, `R_star_adh`,
`adhesion_contact_count`, `adhesion_peel_factor` を
`release_kernels.h5` の `/release/diagnostics` に保存します。
