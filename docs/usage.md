# 使用方法

DRIFT の本線は `drift run` です。Python が外部データを canonical HDF5 product
と Fortran runner 用 CSV bridge に整え、シミュレーション本体は Fortran runner が
実行し、Python が raw CSV/text 出力を HDF5 product に戻します。

標準 workflow は次の順番です。

1. install
2. setup: `drift init` で DRIFT simulation root を作る
3. import: `drift import-mpiemses` で EMSES 出力を取り込む
4. scaffold: `drift scaffold` で vdist / BEACH / bridge の雛形と `job.sh` を作る
5. external jobs: 必要な `job.sh` を自分の環境で投入して実行する
6. build kernels: `drift build-kernels` で vdist / BEACH 結果を product 化する
7. dust-simulation: `drift run`
8. analysis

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

確認:

```bash
fpm test
drift validate --case all
```

## 2. DRIFT Simulation Root

DRIFT の各ケースは、1 つの DRIFT simulation root で管理します。

```bash
drift init drift_case
cd drift_case
```

標準ディレクトリは次の通りです。

| path | 役割 |
|---|---|
| `drift.toml` | dust simulation と scaffold の主設定 |
| `release_kernel.toml` | BEACH 結果から release kernel を作る設定 |
| `inputs/field_snapshot.h5` | MPIEMSES3D などから import した背景場 |
| `inputs/plasma.toml` | import 時に見つかった MPIEMSES3D `plasma.toml` のコピー |
| `inputs/charging_lut.h5` | 既存の charging LUT を持ち込む場合の置き場所 |
| `inputs/release_kernel.h5` | 既存の release kernel を持ち込む場合の置き場所 |
| `prepare/bridge/` | Fortran runner 用 CSV bridge |
| `prepare/vdist/grid/` | 飛翔中帯電用 vdist job と `charging_lut.h5` |
| `prepare/vdist/surface/` | BEACH release gate 用 vdist job と `surface_charging_lut.h5` |
| `prepare/release_kernel/` | BEACH case plan、assignment、`release_kernel.h5` |
| `run/raw/` | Fortran runner の raw CSV/text 出力 |
| `run/staging/` | `drift run` が作る一時 bridge と prepared TOML |
| `output/dust_output.h5` | combined HDF5 出力 |
| `analysis/` | 解析 CSV、summary、plot |

`drift init` は既存ファイルを `--force` なしでは上書きしません。

## 3. Import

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

確認:

```bash
drift inspect-field
```

`inspect-field` は `inputs/field_snapshot.h5` を読み、stdout と
`prepare/field_summary.json` に summary を出します。

## 4. Scaffold

`drift scaffold` は、DRIFT root の `drift.toml` と標準ディレクトリを見て、
標準 workflow に必要なディレクトリ、CSV、job input、`job.sh`、manifest を作ります。
grid vdist と surface vdist の両方を作るのが既定です。

```bash
drift scaffold
```

`[vdist].command_template` を `drift.toml` に書いておくと、各 job directory に
`job.sh` が作られます。CLI で一時指定する場合だけ
`--vdist-command-template "..."` を渡します。渡さない場合も `input.json` と runlist は
作られるため、後で command template を決めて再度 `drift scaffold` できます。

主な生成物:

| file | 内容 |
|---|---|
| `prepare/prepare_manifest.json` | 入力、出力、step status |
| `prepare/bridge/field_table.csv` | Fortran 用 field bridge |
| `prepare/bridge/surface_table.csv` | Fortran 用 surface bridge |
| `prepare/bridge/finbound_table.csv` | `inputs/plasma.toml` 由来の finbound bridge |
| `prepare/vdist/grid/jobs.csv` | grid target の vdist 入力点 |
| `prepare/vdist/grid/runlist.csv` | grid job 一覧 |
| `prepare/vdist/grid/work/job_*/input.json` | grid vdist job input |
| `prepare/vdist/grid/work/job_*/job.sh` | command template 指定時の実行 script |
| `prepare/vdist/surface/jobs.csv` | surface target の vdist 入力点 |
| `prepare/vdist/surface/runlist.csv` | surface job 一覧 |
| `prepare/vdist/surface/work/job_*/input.json` | surface vdist job input |
| `prepare/vdist/surface/work/job_*/job.sh` | command template 指定時の実行 script |
| `prepare/release_kernel/beach_case_plan.csv` | BEACH 代表 case plan |
| `prepare/release_kernel/release_kernel_assignment.csv` | 非代表 face の割当 |

確認:

```bash
drift inspect-prepare
```

`status` の意味:

| status | 意味 |
|---|---|
| `done` | scaffold で生成済み |
| `pending_external` | vdist-solver-fortran や BEACH の外部実行が必要 |
| `missing_input` | 必要な入力 product がまだ無い |

## 5. External Jobs

vdist は、`prepare/vdist/*/work/job_*/job.sh` を実行します。投入対象は環境に合わせて
選びます。例:

```bash
find prepare/vdist -name job.sh -print
```

ローカルでまとめて実行するだけなら、補助コマンドとして `drift pre-sim` も使えます。
HPC scheduler に投げる場合は、`job.sh` を自分の投入方法で実行してください。

BEACH 本体も DRIFT の外部です。BEACH 側の workflow を実行し、完了後の
charge history または output directory を `drift build-release-kernels` に渡します。

## 6. Build Kernels

vdist の `currents.csv` が各 job directory に揃ったら、charging LUT を作ります。

```bash
drift build-charging-kernels
```

標準出力:

| product | 内容 |
|---|---|
| `prepare/vdist/grid/charging_lut.h5` | 飛翔中帯電用 LUT |
| `prepare/vdist/surface/surface_charging_lut.h5` | release gate 用 surface LUT |

BEACH 結果から release kernel を作ります。

```bash
drift build-release-kernels \
  --beach /path/to/beach_charge_history_or_output
```

標準出力:

| product | 内容 |
|---|---|
| `prepare/release_kernel/release_kernel.h5` | dust source / launch distribution |

vdist と BEACH 結果がどちらも揃っている場合は、まとめて実行できます。

```bash
drift build-kernels \
  --beach /path/to/beach_charge_history_or_output
```

`build-release-kernels` は、`prepare/vdist/surface/surface_charging_lut.h5` があれば
release gate に使い、無ければ `prepare/vdist/grid/charging_lut.h5` を使います。

## 7. Dust-Simulation

標準場所に product が揃ったら、Fortran runner でダスト飛翔を計算します。

```bash
drift run
```

`drift run` は標準では次を読みます。

| input | fallback |
|---|---|
| `inputs/field_snapshot.h5` | `prepare/field_snapshot.h5` |
| `inputs/charging_lut.h5` | `prepare/vdist/grid/charging_lut.h5` |
| `inputs/release_kernel.h5` | `prepare/release_kernel/release_kernel.h5` |
| `inputs/plasma.toml` | config 指定があればそれを優先 |

標準出力:

| path | 内容 |
|---|---|
| `run/raw/` | Fortran raw CSV/text |
| `run/staging/` | run 用 bridge と `drift_fortran.toml` |
| `output/dust_output.h5` | combined HDF5 product |

明示的に渡す場合:

```bash
drift run \
  --config drift.toml \
  --field inputs/field_snapshot.h5 \
  --charging-lut prepare/vdist/grid/charging_lut.h5 \
  --release-kernel prepare/release_kernel/release_kernel.h5 \
  --raw-output run/raw/ \
  --staging run/staging/ \
  --output output/dust_output.h5
```

split output が欲しい場合:

```bash
drift run \
  --output output/products/ \
  --layout split
```

## 8. Analysis

まず output を inspect します。

```bash
drift inspect-output \
  --input output/dust_output.h5 \
  --output analysis/dust_summary.json \
  --source-scale 2.0
```

解析 CSV をまとめて書く場合:

```bash
drift analyze \
  --input output/dust_output.h5 \
  --field inputs/field_snapshot.h5 \
  --output analysis/ \
  --source-scale 0.5 \
  --source-scale 2.0
```

surface 上の量を画像にする場合:

```bash
drift plot-surface \
  --input output/dust_output.h5 \
  --field inputs/field_snapshot.h5 \
  --quantity generated_count \
  --output analysis/generated_count.png
```

Python から直接読む場合:

```python
from drift import Drift

result = Drift("output/dust_output.h5")
diagnostics = result.diagnostics()
flux = result.flux_totals()
surface = result.surface_accumulation()
scaled = result.source_scaling([0.5, 2.0])
```

## 9. 最短例

### 既存 product がある場合

```bash
drift init drift_case
cd drift_case
mkdir -p inputs
cp /path/to/field_snapshot.h5 inputs/field_snapshot.h5
cp /path/to/charging_lut.h5 inputs/charging_lut.h5
cp /path/to/release_kernel.h5 inputs/release_kernel.h5

drift run
drift analyze \
  --input output/dust_output.h5 \
  --field inputs/field_snapshot.h5 \
  --output analysis/
```

### MPIEMSES3D + vdist + BEACH から始める場合

```bash
drift init drift_case
cd drift_case

drift import-mpiemses /path/to/MPIEMSES3D_CASE

drift scaffold

# Submit or run prepare/vdist/*/work/job_*/job.sh here.
# Run BEACH externally if beach_charge_history_or_output is not ready yet.

drift build-kernels \
  --beach /path/to/beach_charge_history_or_output

drift run

drift analyze \
  --input output/dust_output.h5 \
  --field inputs/field_snapshot.h5 \
  --output analysis/
```
