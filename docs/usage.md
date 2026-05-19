# 使用方法

DRIFT の本線は `drift run` です。Python が外部データを canonical HDF5 product
と Fortran runner 用 CSV bridge に整え、シミュレーション本体は Fortran runner が
実行し、Python が raw CSV/text 出力を HDF5 product に戻します。

この文書は、実際に使う順番で説明します。

1. install
2. prepare
3. prepare-simulation
4. dust-simulation
5. analysis

コマンド例は `pip install -e .` 後の `drift` コマンドを前提にします。未インストールの
作業ツリーから直接実行する場合は、`drift ...` を `python -m drift.cli ...` に
置き換えてください。

## 0. 全体像

DRIFT が扱う主要 product は次の通りです。

| product | 作り方 | 次に使う場所 |
|---|---|---|
| `field_snapshot.h5` | `drift import-mpiemses`、または外部生成 | vdist、BEACH 後処理、dust simulation |
| `charging_lut.h5` | vdist current-phi 結果を `drift import-vdist-currents` | 飛翔中帯電 |
| `surface_charging_lut.h5` | surface target の vdist 結果 | BEACH release gate |
| `release_kernel.h5` | `drift build-release-kernel` | ダスト注入条件 |
| `dust_output.h5` | `drift run` | 解析 |
| `prepare/prepare_manifest.json` | `drift prepare` | 入力不足と pending step の確認 |

既に `field_snapshot.h5`, `charging_lut.h5`, `release_kernel.h5` が揃っている場合は、
prepare-simulation を飛ばして dust-simulation へ進めます。

## 1. Install

必要な外部コマンドは `gfortran`, `make`, `fpm` です。Python は 3.11 以上を使います。

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -U pip
python -m pip install -e ".[plot]"
```

インストール後、Fortran runner と Python workflow が動くことを確認します。

```bash
fpm test
drift validate --case all
```

`drift validate --case all` は canonical HDF5 schema、release sampling、
charging equilibrium、prepare pipeline、Fortran pipeline bridge などの smoke
validation です。軌道積分、force、collision などの Fortran 回帰は `fpm test` が
担当します。

## 2. Prepare

prepare では、外部シミュレーターや既存 product から DRIFT の入力を揃えます。
最初に必要なのは、多くの場合 `field_snapshot.h5` です。

### 2.1 MPIEMSES3D 出力を import する

MPIEMSES3D の `ex/ey/ez/phisp` と `plasma.toml` から、EMSES grid 座標の
`field_snapshot.h5` を作ります。

```bash
drift import-mpiemses \
  --output-directory MPIEMSES3D_OUTPUT \
  --plasma-toml plasma.toml \
  --output field_snapshot.h5
```

電荷密度成分 `rho` / `rhobkac*` が不要な場合は、読み込みを省略できます。

```bash
drift import-mpiemses \
  --output-directory MPIEMSES3D_OUTPUT \
  --plasma-toml plasma.toml \
  --skip-charge-components \
  --output field_snapshot.h5
```

生成物は inspect してから次へ進みます。

```bash
drift inspect-field \
  --input field_snapshot.h5 \
  --output field_summary.json
```

`inspect-field` は grid shape、Yee offset、周期軸、surface 要素数、charge component
の有無を出力します。

### 2.2 Prepare manifest を作る

`drift prepare` は、入力から実行可能な step と外部で必要な step を
`prepare_manifest.json` にまとめます。まず `--execute` なしで plan を確認するのが
安全です。

```bash
drift prepare \
  --config configs/example_drift.toml \
  --output prepare/ \
  --field field_snapshot.h5

drift inspect-prepare \
  --input prepare/prepare_manifest.json
```

`status` の意味は次の通りです。

| status | 意味 |
|---|---|
| `pending` | DRIFT が実行できるが、`--execute` が付いていない |
| `done` | `--execute` により生成済み |
| `pending_external` | vdist-solver-fortran や BEACH など外部処理が必要 |
| `missing_input` | 必要な入力 product がまだ無い |

既に `charging_lut.h5` と `release_kernel.h5` がある場合、`--execute` で
Fortran runner 用 bridge table まで生成できます。

```bash
drift prepare \
  --config configs/example_drift.toml \
  --output prepare/ \
  --field field_snapshot.h5 \
  --charging-lut charging_lut.h5 \
  --release-kernel release_kernel.h5 \
  --execute
```

このとき `prepare/field_table.csv`, `prepare/surface_table.csv`,
`prepare/launch_table.csv`, `prepare/charging_table.csv` などが作られます。
通常の `drift run` では同じ bridge を staging directory に自動生成するため、
手動で config に書き戻す必要はありません。

## 3. Prepare-Simulation

ここでは dust simulation の入力 product を外部 physics workflow から作ります。
代表的には vdist による charging LUT と、BEACH による release kernel です。

### 3.1 vdist で charging LUT を作る

`charging_lut.h5` が無い場合は、まず vdist target と runlist を作ります。
`--vdist-targets grid` は飛翔中帯電用、`surface` は BEACH release gate 用、
`both` は両方です。

```bash
drift prepare \
  --config configs/example_drift.toml \
  --output prepare/ \
  --field field_snapshot.h5 \
  --plasma-toml plasma.toml \
  --vdist-targets both \
  --execute
```

この段階では、次のようなファイルが生成されます。

| file | 内容 |
|---|---|
| `prepare/vdist_grid_jobs.csv` | grid target の vdist 入力点 |
| `prepare/vdist_grid_runlist.csv` | grid target の job JSON と実行 command |
| `prepare/vdist_surface_jobs.csv` | surface target の vdist 入力点 |
| `prepare/vdist_surface_runlist.csv` | surface target の job JSON と実行 command |
| `prepare/vdist_grid_work/job_*/input.json` | 外部 vdist wrapper へ渡す入力 |
| `prepare/vdist_surface_work/job_*/input.json` | 外部 vdist wrapper へ渡す入力 |

外部 vdist wrapper が、各 job の `input.json` を読み、`psi`, `j_e`, `j_i` を含む
CSV を `output_csv` に書く必要があります。command template を渡すと、
DRIFT から runlist を実行して LUT import まで進められます。

```bash
drift prepare \
  --config configs/example_drift.toml \
  --output prepare/ \
  --field field_snapshot.h5 \
  --plasma-toml plasma.toml \
  --vdist-targets both \
  --vdist-command-template "python run_vdist_current.py --input {input_json_q} --output {output_csv_q}" \
  --execute \
  --run-vdist
```

成功すると、`prepare/charging_lut.h5` と
`prepare/surface_charging_lut.h5` ができます。個別コマンドで同じ処理を進める場合は、
次の順番です。

```bash
drift build-vdist-jobs \
  --field field_snapshot.h5 \
  --targets grid \
  --output prepare/vdist_jobs.csv

drift build-vdist-runlist \
  --jobs prepare/vdist_jobs.csv \
  --output prepare/vdist_runlist.csv \
  --psi -5.0 --psi 0.0 --psi 5.0 \
  --command-template "python run_vdist_current.py --input {input_json_q} --output {output_csv_q}"

drift run-vdist-runlist \
  --runlist prepare/vdist_runlist.csv \
  --log prepare/vdist_execution.csv

drift collect-vdist-currents \
  --runlist prepare/vdist_runlist.csv \
  --output prepare/vdist_currents.csv

drift import-vdist-currents \
  --input prepare/vdist_currents.csv \
  --output charging_lut.h5

drift inspect-charging-lut \
  --input charging_lut.h5 \
  --output charging_lut_summary.json
```

### 3.2 BEACH から release kernel を作る

BEACH 本体は DRIFT の外部です。DRIFT は BEACH の charge history または output
directory を読み、ダスト放出率、初速、電荷、方向分布を `release_kernel.h5` に
まとめます。

```bash
drift build-release-kernel \
  --field field_snapshot.h5 \
  --beach beach_charge_history.h5 \
  --charging-lut surface_charging_lut.h5 \
  --config configs/example_release_kernel.toml \
  --output release_kernel.h5

drift inspect-release-kernel \
  --input release_kernel.h5 \
  --field field_snapshot.h5 \
  --output release_kernel_summary.json
```

`--charging-lut` は任意です。渡した場合、surface face / size bin ごとの
`Q_eq_release` と `release_allowed_by_charging_lut` が diagnostics に保存されます。
`configs/example_release_kernel.toml` の
`[source] use_charging_lut_release_gate = true` を指定すると、
charging gate を満たす face / size bin だけを残します。

高コストな BEACH case を surface 全体で代表化したい場合は、prepare phase で
case plan を作れます。

```bash
drift prepare \
  --config configs/example_drift.toml \
  --output prepare/ \
  --field field_snapshot.h5 \
  --surface-charging-lut surface_charging_lut.h5 \
  --beach beach_charge_history.h5 \
  --release-config configs/example_release_kernel.toml \
  --beach-representative-count 16 \
  --execute
```

この場合、`prepare/beach_case_plan.csv` と
`prepare/release_kernel_assignment.csv` が生成されます。
`release_kernel.h5` も作れる条件が揃っていれば、同じ `prepare/` に出力されます。

BEACH output の確認だけを行う場合は次を使います。

```bash
drift inspect-beach \
  --input beach_charge_history.h5 \
  --target-object-name top_particle \
  --output beach_summary.json
```

## 4. Dust-Simulation

`field_snapshot.h5`, `charging_lut.h5`, `release_kernel.h5` が揃ったら、
Fortran runner でダスト飛翔を計算します。通常は `drift run` を使います。

```bash
drift run \
  --config configs/example_drift.toml \
  --field field_snapshot.h5 \
  --charging-lut charging_lut.h5 \
  --release-kernel release_kernel.h5 \
  --output dust_output.h5
```

`drift run` は内部で次を行います。

1. `field_snapshot.h5` から `field_table.csv` と `surface_table.csv` を作る
2. `plasma.toml` があれば `finbound_table.csv` を作る
3. `release_kernel.h5` から `launch_table.csv` を作る
4. `charging_lut.h5` から `charging_table.csv` を作る
5. 準備済み `drift_fortran.toml` で Fortran runner を実行する
6. Fortran raw CSV/text 出力を `dust_output.h5` に変換する

SPEC 名に合わせた split output が欲しい場合は、出力をディレクトリにします。

```bash
drift run \
  --config configs/example_drift.toml \
  --field field_snapshot.h5 \
  --charging-lut charging_lut.h5 \
  --release-kernel release_kernel.h5 \
  --output drift_products/ \
  --layout split
```

split layout では次の HDF5 product が書かれます。

| file | 内容 |
|---|---|
| `dust_trajectories.h5` | 粒子履歴 |
| `dust_flux.h5` | cell / size bin ごとの密度と flux |
| `accumulation_map.h5` | surface accumulation と source-to-sink |
| `drift_diagnostics.h5` | emission、impact、escape、境界別 summary |

raw 出力や staging directory を固定したい場合は、明示できます。

```bash
drift run \
  --config configs/example_drift.toml \
  --field field_snapshot.h5 \
  --charging-lut charging_lut.h5 \
  --release-kernel release_kernel.h5 \
  --raw-output drift_raw/ \
  --staging drift_staging/ \
  --output dust_output.h5
```

低レベルに Fortran runner だけを直接動かすこともできます。この場合は HDF5 への変換を
別途実行します。

```bash
fpm run drift_run -- configs/example_drift.toml

drift convert-fortran-output \
  --input-directory drift_output \
  --output dust_output.h5 \
  --layout combined
```

Fortran runner が読む主な設定は `configs/example_drift.toml` と
`docs/Parameters.md` を参照してください。現時点で実装済みの力は
`Q E + Q v x B + m g`、polarization、image force、一様 ion drag、
near-surface correction です。衝突は `stick` を実装済みです。

## 5. Analysis

まず output を inspect して、粒子数、diagnostics、flux、surface accumulation を確認します。

```bash
drift inspect-output \
  --input dust_output.h5 \
  --output analysis/dust_summary.json \
  --source-scale 2.0
```

解析用の CSV をまとめて書く場合は `drift analyze` を使います。

```bash
drift analyze \
  --input dust_output.h5 \
  --field field_snapshot.h5 \
  --output analysis/ \
  --source-scale 0.5 \
  --source-scale 2.0
```

`analysis/` には、`summary.txt`, `escape_boundaries.csv`, `flux_totals.csv`,
`generated_surface.csv`, `impact_surface.csv`, `source_to_sink.csv`,
`source_scaling.csv` などが書かれます。`--source-scale` は test particle 線形性を
使い、再計算なしで source strength を倍率換算します。

surface 上の量を画像にする場合は `drift plot-surface` を使います。

```bash
drift plot-surface \
  --input dust_output.h5 \
  --field field_snapshot.h5 \
  --quantity generated_count \
  --output analysis/generated_count.png
```

Python から直接読む場合は `Drift` accessor を使います。

```python
from drift import Drift

result = Drift("dust_output.h5")
diagnostics = result.diagnostics()
flux = result.flux_totals()
surface = result.surface_accumulation()
scaled = result.source_scaling([0.5, 2.0])
```

`Drift(path)` は combined `dust_output.h5` と split output directory の両方を読めます。
主な accessor は `diagnostics()`, `particles()`, `trajectory()`,
`flux_totals()`, `surface_accumulation()`, `source_to_sink()`,
`generated_surface()`, `impact_surface()`, `surface_totals()`,
`source_scaling()`, `escape_boundaries()` です。

## 6. 典型的な実行順

### 6.1 canonical product が既にある場合

```bash
drift run \
  --config configs/example_drift.toml \
  --field field_snapshot.h5 \
  --charging-lut charging_lut.h5 \
  --release-kernel release_kernel.h5 \
  --output dust_output.h5

drift analyze \
  --input dust_output.h5 \
  --field field_snapshot.h5 \
  --output analysis/
```

### 6.2 MPIEMSES3D + vdist + BEACH から始める場合

```bash
drift import-mpiemses \
  --output-directory MPIEMSES3D_OUTPUT \
  --plasma-toml plasma.toml \
  --output field_snapshot.h5

drift prepare \
  --config configs/example_drift.toml \
  --output prepare/ \
  --field field_snapshot.h5 \
  --plasma-toml plasma.toml \
  --vdist-targets both \
  --vdist-command-template "python run_vdist_current.py --input {input_json_q} --output {output_csv_q}" \
  --execute \
  --run-vdist

drift build-release-kernel \
  --field field_snapshot.h5 \
  --beach beach_charge_history.h5 \
  --charging-lut prepare/surface_charging_lut.h5 \
  --config configs/example_release_kernel.toml \
  --output release_kernel.h5

drift run \
  --config configs/example_drift.toml \
  --field field_snapshot.h5 \
  --charging-lut prepare/charging_lut.h5 \
  --release-kernel release_kernel.h5 \
  --output dust_output.h5

drift analyze \
  --input dust_output.h5 \
  --field field_snapshot.h5 \
  --output analysis/
```

### 6.3 外部 step をまだ実行しない場合

```bash
drift prepare \
  --config configs/example_drift.toml \
  --output prepare/ \
  --mpiemses-output MPIEMSES3D_OUTPUT \
  --plasma-toml plasma.toml \
  --beach beach_charge_history.h5 \
  --release-config configs/example_release_kernel.toml \
  --vdist-targets both

drift inspect-prepare \
  --input prepare/prepare_manifest.json
```

manifest の `pending_external` と `missing_input` を潰してから `--execute` を付けて
再実行し、最後に dust-simulation へ進みます。
