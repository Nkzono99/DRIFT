# 使用方法

現時点の API は、実装・ビルド経路を確認するための最小例です。

```bash
fpm test
make
```

```python
from drift import Particle, advance_uniform

p = Particle(position=[0.0, 0.0, 0.0], velocity=[0.0, 1.0, 0.0])
p = advance_uniform(
    p,
    charge=1.0,
    mass=1.0,
    electric_field=[0.0, 0.0, 0.0],
    magnetic_field=[0.0, 0.0, 1.0],
    dt=1e-3,
)
```

SPEC.md の CLI 案に合わせ、仕様確定後は単一 step API ではなく次のような高水準
API と CLI を追加する予定です。

```python
from drift import Simulation

sim = Simulation.from_file("drift.toml")
sim.run()
sim.write("output/")
```

```bash
drift build-release-kernel \
  --field field_snapshot.h5 \
  --beach beach_charge_history.h5 \
  --charging-lut charging_lut.h5 \
  --config configs/example_release_kernel.toml \
  --output release_kernel.h5
drift run \
  --field field_snapshot.h5 \
  --charging-lut charging_lut.h5 \
  --release-kernel release_kernel.h5 \
  --config configs/example_drift.toml \
  --output dust_output.h5
drift analyze --input dust_output.h5 --output analysis/
```

現在の `drift run` は SPEC v0.1 MVP の最小経路として、次の入力を要求します。

```bash
python -m drift.cli run \
  --field field_snapshot.h5 \
  --charging-lut charging_lut.h5 \
  --release-kernel release_kernel.h5 \
  --config configs/example_drift.toml \
  --output dust_output.h5
```

実装済み検証ケースはまとめて実行できます。

```bash
python -m drift.cli validate --case all
```

実装済みの範囲は、定常帯電 `Q_eq(x)`、`Q E + m g` の trajectory integration、
triangle surface collision、stick model、trajectory / accumulation /
diagnostics の HDF5 出力です。`drift analyze` は現時点では
`diagnostics` group を `summary.txt` に書き出す最小実装です。combined
`dust_output.h5` と split output directory のどちらも読めます。

飛翔中帯電は `[charging] mode = "equilibrium"` と
`[charging] mode = "relaxation"` に対応しています。`relaxation` は
`charging_lut.h5` の `tau_Q` を使い、`dQ/dt=(Q_eq-Q)/tau_Q` で更新します。

`release_kernel.h5` の分布表現は、速度・電荷の `constant` / `histogram`、
速度の `lognormal`、電荷の `normal`、方向の `surface_normal` / `cone` /
`histogram` に対応しています。

`drift validate --case all` は、解析解 trajectory、release sampling、
surface collision、charge relaxation、source scaling、flux conservation、
accumulation map を確認します。

`[collision] mode` は MVP では `stick` のみ実装済みです。`rebound` や
`fragmentation` などは仕様上の将来拡張として残し、指定時はエラーにします。

`drift build-release-kernel` は `--beach` を渡すと
`beach_charge_history.h5` から target charge history を読み、release kernel の
`/release/diagnostics/t` と `/release/diagnostics/Q_target` に保存します。
z-sweep と Monte Carlo による本格的な BEACH 後処理はまだ未実装です。

`configs/example_drift.toml` の `[output] layout = "split"`、または
`--output` に拡張子なしのディレクトリを渡すと、SPEC の出力名に合わせて
`dust_trajectories.h5`, `dust_flux.h5`, `accumulation_map.h5`,
`drift_diagnostics.h5` を書きます。既定の `combined` では単一の
`dust_output.h5` に同じ group をまとめます。
