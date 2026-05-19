# 使用方法

DRIFT の本線は `drift run` です。Python が外部データを canonical HDF5 product
と Fortran runner 用 CSV bridge に整え、シミュレーション本体は Fortran runner が
実行し、Python が raw CSV/text 出力を HDF5 product に戻します。

この文書は、実際に使う順番で説明します。

1. install
2. setup: DRIFT simulation root を作る
3. scaffold: `drift.toml` から連携用の雛形を作る
4. pre-sim: vdist / BEACH などの事前計算を実行・取り込む
5. dust-simulation
6. analysis

コマンド例は `pip install -e .` 後の `drift` コマンドを前提にします。未インストールの
作業ツリーから直接実行する場合は、`drift ...` を `python -m drift.cli ...` に
置き換えてください。

## 1. Install

必要な外部コマンドは `gfortran`, `make`, `fpm` です。Python は 3.11 以上を使います。
`matplotlib` は通常依存に含めているため、plot 用の extra 指定は不要です。

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -U pip
python -m pip install -e .
```

インストール後、Fortran runner と Python workflow が動くことを確認します。

```bash
fpm test
drift validate --case all
```

## 2. DRIFT Simulation Root

DRIFT の各ケースは、1 つの DRIFT simulation root で管理します。以後の
`drift scaffold`, `drift pre-sim`, `drift import-mpiemses`, `drift inspect-field`, `drift run` は
この root で実行します。

```bash
drift init drift_case
cd drift_case
```

標準ディレクトリは次の通りです。

| path | 役割 |
|---|---|
| `drift.toml` | dust simulation と prepare の主設定 |
| `release_kernel.toml` | BEACH から release kernel を作る設定 |
| `inputs/field_snapshot.h5` | MPIEMSES3D などから import した背景場 |
| `inputs/plasma.toml` | import 時に見つかった MPIEMSES3D `plasma.toml` のコピー |
| `inputs/charging_lut.h5` | 既にある charging LUT を置く場所 |
| `inputs/release_kernel.h5` | 既にある release kernel を置く場所 |
| `prepare/` | manifest、vdist job、BEACH case plan、bridge table、prepare 生成 product |
| `run/raw/` | Fortran runner の raw CSV/text 出力 |
| `run/staging/` | `drift run` が作る一時 bridge と prepared TOML |
| `output/dust_output.h5` | combined HDF5 出力の標準場所 |
| `analysis/` | 解析 CSV、summary、plot |

`drift init` は標準ディレクトリを作り、`drift.toml` と `release_kernel.toml` を
テンプレートから配置します。既存ファイルは `--force` を付けない限り上書きしません。

`charging_lut.h5` や `release_kernel.h5` は、外部から持ち込む場合は `inputs/` に置きます。
`drift scaffold` / `drift pre-sim` や `drift build-release-kernel` で作る場合は `prepare/` に出してもよく、
`drift run` は `inputs/` と `prepare/` の標準場所を順に見ます。

## 3. Scaffold

scaffold では、外部シミュレーターや既存 product から DRIFT の入力を揃えるための
雛形を作ります。
最初に必要なのは、多くの場合 `inputs/field_snapshot.h5` です。

### 3.1 MPIEMSES3D 出力を import する

DRIFT root で、MPIEMSES3D simulation root を指定します。`drift import-mpiemses` は
その下から `ex00_*.h5`, `ey00_*.h5`, `ez00_*.h5` が揃う出力ディレクトリと
`plasma.toml` を自動探索します。

```bash
drift import-mpiemses /path/to/MPIEMSES3D_CASE
```

標準では次が作られます。

| output | 内容 |
|---|---|
| `inputs/field_snapshot.h5` | DRIFT canonical field snapshot |
| `inputs/plasma.toml` | import に使った `plasma.toml` のコピー |

import 結果は、DRIFT root で引数なしに確認できます。

```bash
drift inspect-field
```

`inspect-field` は `inputs/field_snapshot.h5` を読み、grid shape、Yee offset、周期軸、
surface 要素数などを stdout と `prepare/field_summary.json` に出します。

### 3.2 連携ファイルを scaffold する

`drift scaffold` は、DRIFT root の `drift.toml` と標準ディレクトリを見て、
DRIFT 内部で作れる連携ファイルを作り、外部で必要な step を
`prepare/prepare_manifest.json` にまとめます。

```bash
drift scaffold
drift inspect-prepare
```

`status` の意味は次の通りです。

| status | 意味 |
|---|---|
| `done` | scaffold または pre-sim により生成済み |
| `pending_external` | vdist-solver-fortran や BEACH など外部処理が必要 |
| `missing_input` | 必要な入力 product がまだ無い |

既に `charging_lut.h5` と `release_kernel.h5` がある場合、Fortran runner 用
bridge table まで生成できます。

```bash
drift scaffold
```

このとき `prepare/field_table.csv`, `prepare/surface_table.csv`,
`prepare/launch_table.csv`, `prepare/charging_table.csv` などが作られます。
通常の `drift run` では同じ bridge を `run/staging/` に自動生成するため、
手動で config に書き戻す必要はありません。

## 4. Pre-Simulation

ここでは dust simulation の入力 product を外部 physics workflow から作ります。
代表的には vdist による charging LUT と、BEACH による release kernel です。

### 4.1 vdist で charging LUT を作る

`charging_lut.h5` が無い場合は、まず vdist target と runlist を作ります。
`--vdist-targets grid` は飛翔中帯電用、`surface` は BEACH release gate 用、
`both` は両方です。

```bash
drift scaffold \
  --vdist-targets both \
  --vdist-command-template "python run_vdist_current.py --input {input_json_q} --output {output_csv_q}"
```

この段階では、次のようなファイルが生成されます。

| file | 内容 |
|---|---|
| `prepare/vdist_grid_jobs.csv` | grid target の vdist 入力点 |
| `prepare/vdist_grid_runlist.csv` | grid target の job JSON と実行 command |
| `prepare/vdist_surface_jobs.csv` | surface target の vdist 入力点 |
| `prepare/vdist_surface_runlist.csv` | surface target の job JSON と実行 command |
| `prepare/vdist_grid_work/job_*/input.json` | 外部 vdist wrapper へ渡す入力 |
| `prepare/vdist_grid_work/job_*/job.sh` | command template 指定時の実行 script |
| `prepare/vdist_surface_work/job_*/input.json` | 外部 vdist wrapper へ渡す入力 |
| `prepare/vdist_surface_work/job_*/job.sh` | command template 指定時の実行 script |

外部 vdist wrapper が、各 job の `input.json` を読み、`psi`, `j_e`, `j_i` を含む
CSV を `output_csv` に書く必要があります。command template を渡すと、
scaffold が `job.sh` を作り、`drift pre-sim` がそれを実行して LUT import まで進めます。

```bash
drift scaffold \
  --vdist-targets both \
  --vdist-command-template "python run_vdist_current.py --input {input_json_q} --output {output_csv_q}"

drift pre-sim \
  --vdist-targets both \
  --vdist-command-template "python run_vdist_current.py --input {input_json_q} --output {output_csv_q}"
```

成功すると、`prepare/charging_lut.h5` と
`prepare/surface_charging_lut.h5` ができます。個別コマンドで同じ処理を進める場合は、
次の順番です。

```bash
drift build-vdist-jobs \
  --field inputs/field_snapshot.h5 \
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
  --output prepare/charging_lut.h5

drift inspect-charging-lut \
  --input prepare/charging_lut.h5 \
  --output prepare/charging_lut_summary.json
```

### 4.2 BEACH から release kernel を作る

BEACH 本体は DRIFT の外部です。BEACH の `job.sh` は BEACH 側の workflow で実行し、
完了後の charge history または output directory を DRIFT に渡します。DRIFT はその
結果を読み、ダスト放出率、初速、電荷、方向分布を `release_kernel.h5` にまとめます。

```bash
drift build-release-kernel \
  --field inputs/field_snapshot.h5 \
  --beach /path/to/beach_charge_history.h5 \
  --charging-lut prepare/surface_charging_lut.h5 \
  --config release_kernel.toml \
  --output prepare/release_kernel.h5

drift inspect-release-kernel \
  --input prepare/release_kernel.h5 \
  --field inputs/field_snapshot.h5 \
  --output prepare/release_kernel_summary.json
```

`--charging-lut` は任意です。渡した場合、surface face / size bin ごとの
`Q_eq_release` と `release_allowed_by_charging_lut` が diagnostics に保存されます。
`release_kernel.toml` の `[source] use_charging_lut_release_gate = true` を指定すると、
charging gate を満たす face / size bin だけを残します。

BEACH charge history が既にある場合は、`drift pre-sim` でも release kernel 生成まで
進められます。

```bash
drift pre-sim \
  --beach /path/to/beach_charge_history.h5 \
  --release-config release_kernel.toml \
  --surface-charging-lut prepare/surface_charging_lut.h5
```

高コストな BEACH case を surface 全体で代表化したい場合は、scaffold で
case plan を作れます。

```bash
drift scaffold \
  --surface-charging-lut prepare/surface_charging_lut.h5 \
  --beach /path/to/beach_charge_history.h5 \
  --release-config release_kernel.toml \
  --beach-representative-count 16
```

この場合、`prepare/beach_case_plan.csv` と
`prepare/release_kernel_assignment.csv` が生成されます。
`release_kernel.h5` も作れる条件が揃っていれば、`prepare/release_kernel.h5` に
出力されます。

BEACH output の確認だけを行う場合は次を使います。

```bash
drift inspect-beach \
  --input /path/to/beach_charge_history.h5 \
  --target-object-name top_particle \
  --output prepare/beach_summary.json
```

## 5. Dust-Simulation

DRIFT root に `drift.toml` があり、`inputs/field_snapshot.h5` と
`inputs/` または `prepare/` の `charging_lut.h5`, `release_kernel.h5` が揃ったら、
Fortran runner でダスト飛翔を計算します。

```bash
drift run
```

標準では `run/raw/` に Fortran raw 出力、`run/staging/` に bridge table、
`output/dust_output.h5` に combined HDF5 が書かれます。

`drift run` は内部で次を行います。

1. `field_snapshot.h5` から `field_table.csv` と `surface_table.csv` を作る
2. `plasma.toml` があれば `finbound_table.csv` を作る
3. `release_kernel.h5` から `launch_table.csv` を作る
4. `charging_lut.h5` から `charging_table.csv` を作る
5. 準備済み `drift_fortran.toml` で Fortran runner を実行する
6. Fortran raw CSV/text 出力を HDF5 に変換する

標準場所を使わない場合は、明示的に渡します。

```bash
drift run \
  --config drift.toml \
  --field inputs/field_snapshot.h5 \
  --charging-lut prepare/charging_lut.h5 \
  --release-kernel prepare/release_kernel.h5 \
  --raw-output run/raw/ \
  --staging run/staging/ \
  --output output/dust_output.h5
```

SPEC 名に合わせた split output が欲しい場合は、出力をディレクトリにします。

```bash
drift run \
  --output output/products/ \
  --layout split
```

split layout では `dust_trajectories.h5`, `dust_flux.h5`,
`accumulation_map.h5`, `drift_diagnostics.h5` が書かれます。

低レベルに Fortran runner だけを直接動かすこともできます。この場合は HDF5 への変換を
別途実行します。

```bash
fpm run drift_run -- drift.toml

drift convert-fortran-output \
  --input-directory run/raw \
  --output output/dust_output.h5 \
  --layout combined
```

Fortran runner が読む主な設定は `configs/example_drift.toml` と
`docs/Parameters.md` を参照してください。現時点で実装済みの力は
`Q E + Q v x B + m g`、polarization、image force、一様 ion drag、
near-surface correction です。衝突は `stick` を実装済みです。

## 6. Analysis

まず output を inspect して、粒子数、diagnostics、flux、surface accumulation を確認します。

```bash
drift inspect-output \
  --input output/dust_output.h5 \
  --output analysis/dust_summary.json \
  --source-scale 2.0
```

解析用の CSV をまとめて書く場合は `drift analyze` を使います。

```bash
drift analyze \
  --input output/dust_output.h5 \
  --field inputs/field_snapshot.h5 \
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
  --input output/dust_output.h5 \
  --field inputs/field_snapshot.h5 \
  --quantity generated_count \
  --output analysis/generated_count.png
```

Python から直接読む場合は `Drift` accessor を使います。

```python
from drift import Drift

result = Drift("output/dust_output.h5")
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

## 7. 典型的な実行順

### 7.1 canonical product が既にある場合

```bash
drift init drift_case
cd drift_case
mkdir -p inputs
cp /path/to/field_snapshot.h5 inputs/field_snapshot.h5
cp /path/to/charging_lut.h5 inputs/charging_lut.h5
cp /path/to/release_kernel.h5 inputs/release_kernel.h5

drift inspect-field
drift run
drift analyze \
  --input output/dust_output.h5 \
  --field inputs/field_snapshot.h5 \
  --output analysis/
```

### 7.2 MPIEMSES3D + vdist + BEACH から始める場合

```bash
drift init drift_case
cd drift_case

drift import-mpiemses /path/to/MPIEMSES3D_CASE

drift scaffold \
  --vdist-targets both \
  --vdist-command-template "python run_vdist_current.py --input {input_json_q} --output {output_csv_q}"

drift pre-sim \
  --vdist-targets both \
  --vdist-command-template "python run_vdist_current.py --input {input_json_q} --output {output_csv_q}" \
  --beach /path/to/beach_charge_history.h5 \
  --release-config release_kernel.toml

drift run

drift analyze \
  --input output/dust_output.h5 \
  --field inputs/field_snapshot.h5 \
  --output analysis/
```

### 7.3 外部 step をまだ実行しない場合

```bash
drift import-mpiemses /path/to/MPIEMSES3D_CASE

drift scaffold \
  --beach /path/to/beach_charge_history.h5 \
  --release-config release_kernel.toml \
  --vdist-targets both

drift inspect-prepare
```

manifest の `pending_external` と `missing_input` を潰してから `drift pre-sim` を実行し、
最後に dust-simulation へ進みます。
