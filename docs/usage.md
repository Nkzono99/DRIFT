# 使用方法

DRIFT の標準入口は Python CLI の `drift` です。`drift` は DRIFT root の管理、
MPIEMSES3D import、vdist / BEACH pre-simulation、解析、可視化を担当します。
ダスト飛翔シミュレーション本体は Fortran runner が担当します。

Fortran runner は `field_snapshot.h5`, `charging_lut.h5`, `release_kernels.h5`
を直接読み、`dust_output.h5` も直接書けます。
ダスト飛翔シミュレーションは Python CLI を経由せず、`drift-sim drift.toml` で
Fortran 実行ファイルを直接起動します。Python CLI の `drift` と名前が衝突するため、
Fortran executable は `drift-sim` とします。

標準 workflow は次の順番です。

1. install
2. setup: `drift init` で DRIFT simulation root を作る
3. import: `drift import-mpiemses` で EMSES 出力を取り込む
4. scaffold: `drift scaffold` で vdist / BEACH の雛形と `job.sh` を作る
5. external jobs: 必要な vdist / BEACH `job.sh` を自分の環境で投入して実行する
6. build kernels: `drift build-kernels` で vdist 結果と release kernel を product 化する
7. dust-simulation: `drift-sim drift.toml`
8. analysis

release kernel は 2 経路あります。BEACH 由来の `beach_charge_history.h5` から
付着・離脱診断を使って作る経路と、`release_kernel.toml` の source geometry /
launch model だけから仮定 product として作る経路です。後者を使う場合、BEACH の
external job は不要です。

コマンド例は `pip install -e .` 後の `drift` コマンドを前提にします。未インストールの
作業ツリーから直接実行する場合は、`drift ...` を `python -m drift.cli ...` に
置き換えてください。

入力 TOML とパラメータ仕様は [inputs.md](inputs.md)、出力 HDF5/CSV の
内容は [output_data.md](output_data.md) にまとめています。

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

標準ディレクトリは次の通りです。`drift scaffold` は `prepare/` 以下の
vdist / release-kernel pre-simulation 用ディレクトリを作ります。`run/` は
Fortran runner の raw/debug 出力や実行時の一時領域として予約します。

```text
root/
├── drift.toml
├── release_kernel.toml
├── inputs/
│   ├── field_snapshot.h5
│   ├── plasma.toml
│   ├── charging_lut.h5              # 既存 product を持ち込む場合
│   └── release_kernels.h5            # 既存 product を持ち込む場合
├── prepare/
│   ├── prepare_manifest.json
│   ├── field_summary.json
│   ├── vdist/
│   │   ├── job.sh
│   │   ├── run_vdist.sh
│   │   ├── work/
│   │   ├── grid/
│   │   │   ├── jobs.csv
│   │   │   ├── runlist.csv
│   │   │   ├── execution.csv
│   │   │   ├── currents.csv
│   │   │   ├── charging_lut.h5
│   │   │   └── work/
│   │   │       └── job_000000/
│   │   │           ├── input.json
│   │   │           ├── job.sh
│   │   │           └── currents.csv
│   │   └── surface/
│   │       ├── jobs.csv
│   │       ├── runlist.csv
│   │       ├── execution.csv
│   │       ├── currents.csv
│   │       ├── surface_charging_lut.h5
│   │       └── work/
│   │           └── job_000000/
│   │               ├── input.json
│   │               ├── job.sh
│   │               └── currents.csv
│   └── release_kernels/
│       ├── beach_case_plan.csv
│       ├── release_kernel_assignment.csv
│       ├── release_kernels.h5
│       └── work/
│           └── case_000000/
│               ├── input.json
│               ├── job.sh
│               └── beach_charge_history.h5
├── run/
│   ├── staging/
│   └── raw/
├── output/
│   └── dust_output.h5
└── analysis/
```

`prepare/vdist/grid/charging_lut.h5` は dust simulation が読みます。
`prepare/vdist/surface/surface_charging_lut.h5` は BEACH 由来の release kernel を
作るときの release gate 用です。dust simulation が直接読むのは grid LUT です。
grid LUT は `[vdist].max_grid_targets` を設定している場合、代表 grid 点だけを
vdist で解いた後、位置・電場・密度・電位の特徴量空間 kNN で全 grid へ補間して作ります。

`run/` は最終成果物の置き場ではありません。`run/raw/` には debug/fallback 出力や
diagnostics text を置けます。正式な dust simulation output は `output/` に置きます。

`drift init` は既存ファイルを `--force` なしでは上書きしません。

## 3. Import

DRIFT root で、MPIEMSES3D simulation root を指定します。`drift import-mpiemses` は
その下から `ex00_*.h5`, `ey00_*.h5`, `ez00_*.h5` が揃う出力ディレクトリと
`plasma.toml` を自動探索します。`plasma.inp` しか無い場合は先に `inp2toml` で
`plasma.toml` を作るか、`--plasma-toml` で明示してください。

```bash
drift import-mpiemses /path/to/MPIEMSES3D_CASE
```

標準では次が作られます。

| output | 内容 |
|---|---|
| `inputs/field_snapshot.h5` | DRIFT canonical field snapshot |
| `inputs/plasma.toml` | import に使った `plasma.toml` のコピー |

カレントに `drift.toml` があれば、`[fields] field_snapshot`,
`plasma_toml`, `emses_output_directory` も import 結果に合わせて更新します。
更新したくない場合は `--no-update-config` を指定します。

MPIEMSES3D の HDF5 出力は EMSES 正規化単位です。`drift import-mpiemses` は
`emout.Emout(...).unit` を使って、
座標、電場、電位、電荷密度、surface/finbound geometry を SI 単位へ変換してから
`field_snapshot.h5` にまとめます。`plasma.toml` にこの metadata が無い
場合は、SI product として扱えないため import を止めます。

vdist の job はこの SI `field_snapshot.h5` から生成します。vdist-solver-fortran 本体の
simulation-directory 入力 API を直接使うのではなく、DRIFT が target ごとの
`input.json` を作って `command_template` に渡す低レベル連携です。`plasma.toml` がある
標準 workflow では `jobs.csv`、`input.json`、`psi_grid` を vdist 用の EMSES 単位に
変換して出し、vdist の current 出力は `build-kernels` で SI の
`charging_lut.h5` に戻します。
低レベルの `build-vdist-jobs` と `build-vdist-runlist` を手動で使う場合は、両方に同じ
`--input-units` と `--plasma-toml` を渡してください。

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
`[vdist] max_grid_targets` と `max_surface_targets` を設定すると、代表点だけを
vdist で解き、dense LUT は特徴量空間 kNN で補間します。

```bash
drift scaffold
```

`[vdist].command_template` を `drift.toml` に書いておくと、各 job directory に
`job.sh` が作られ、`prepare/vdist/job.sh` から対象 runlist をまとめて実行できます。CLI で一時指定する場合だけ
`--vdist-command-template "..."` を渡します。渡さない場合も `input.json` と runlist は
作られるため、後で command template を決めて再度 `drift scaffold` できます。

主な生成物:

| file | 内容 |
|---|---|
| `prepare/prepare_manifest.json` | 入力、出力、step status |
| `prepare/vdist/job.sh` | grid/surface vdist runlist をまとめて実行する入口 |
| `prepare/vdist/run_vdist.sh` | `prepare/vdist/job.sh` から呼ばれる集約 script |
| `prepare/vdist/work/` | vdist 全体のログや scheduler 作業用の共通 work directory |
| `prepare/vdist/grid/jobs.csv` | grid target の vdist 入力点 |
| `prepare/vdist/grid/runlist.csv` | grid job 一覧 |
| `prepare/vdist/grid/work/job_*/input.json` | grid vdist job input |
| `prepare/vdist/grid/work/job_*/job.sh` | command template 指定時の実行 script |
| `prepare/vdist/surface/jobs.csv` | surface target の vdist 入力点 |
| `prepare/vdist/surface/runlist.csv` | surface job 一覧 |
| `prepare/vdist/surface/work/job_*/input.json` | surface vdist job input |
| `prepare/vdist/surface/work/job_*/job.sh` | command template 指定時の実行 script |
| `prepare/release_kernels/beach_case_plan.csv` | BEACH 代表 case plan |
| `prepare/release_kernels/release_kernel_assignment.csv` | 非代表 face の割当 |
| `prepare/release_kernels/work/case_*/input.json` | BEACH representative case input |
| `prepare/release_kernels/work/case_*/job.sh` | command template 指定時の BEACH 実行 script |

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

vdist は、通常は `prepare/vdist/job.sh` を scheduler に投入します。この script は
存在する `grid/runlist.csv` と `surface/runlist.csv` を順に実行します。個別に投げたい場合は
`prepare/vdist/*/work/job_*/job.sh` も使えます。例:

```bash
find prepare/vdist -name job.sh -print
```

ローカルでまとめて実行するだけなら、補助コマンドとして `drift pre-sim` も使えます。
HPC scheduler に投げる場合は、`job.sh` を自分の投入方法で実行してください。

BEACH 本体も DRIFT の外部です。`[beach_cases].command_template` を設定している場合は
`prepare/release_kernels/work/case_*/job.sh` も投入対象になります。完了後の
`beach_charge_history.h5` を `drift build-release-kernels` に渡します。
`release_kernel.toml` のモデルだけで release kernel を作る場合、この BEACH 実行は
スキップできます。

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

vdist current output は `j_e`, `j_i` に加えて `j_photo` または `j_total` を含められます。
`j_photo` がある場合、`build-kernels` は `j_total = j_e + j_i + j_photo` から
`psi_eq` と `equilibrium_status` を計算します。`equilibrium_status` は、0 が一意な根、
1 が `psi_grid` 内に根なしで `|j_total|` 最小点を使った fallback、2 が複数根です。
vdist wrapper が octree probability solver などを使う場合も、最終的に同じ CSV へ
`psi,j_e,j_i` を書けば同じ経路で LUT 化できます。`solver_status` を optional column として
出すと、各 `node, psi` の solver 側状態を `charging_lut.h5` に保存できます。
EMSES で ambient electron と boundary photoelectron が別 species の場合、vdist wrapper は
各 species を別に解き、負電荷 species の捕集電流を `j_e` へ合算します。`j_photo` は
dust 表面から出る dust-origin photoemission 用で、`P_escape(psi)` を掛けた値を入れます。
`[vdist] species_mode = "auto"` では `[[vdist_velocity_range.species]]` があると
runlist は species ごとの job に展開されます。この場合、各 job の output CSV は
`psi,j` を書けばよく、`collect-vdist-currents` が `species_charge` の符号で `j_e/j_i` に
合算します。従来通り wrapper が全 species をまとめて `psi,j_e,j_i` として出す場合は
`species_mode = "combined"` を使います。

release kernel は、BEACH 結果から作るか、設定ファイルの model だけから作ります。
BEACH 結果を使う場合は次のようにします。

```bash
drift build-release-kernels \
  --beach /path/to/beach_charge_history.h5 \
  --charging-lut prepare/vdist/surface/surface_charging_lut.h5
```

`prepare/release_kernels/work/case_*/beach_charge_history.h5` がある場合は
`--beach` を省略できます。複数の representative case 結果がある場合は、
`release_kernel_assignment.csv` の `case_id` と対応する代表 kernel として読み込みます。
release gate や `Q_eq_release` diagnostics が必要な場合は surface LUT を `--charging-lut` で明示します。
古い `prepare/vdist/*/charging_lut.h5` は自動選択しません。

標準出力:

| product | 内容 |
|---|---|
| `prepare/release_kernels/release_kernels.h5` | dust source / launch distribution |

vdist と BEACH 結果がどちらも揃っている場合は、まとめて実行できます。

```bash
drift build-kernels \
  --beach /path/to/beach_charge_history.h5 \
  --charging-lut prepare/vdist/surface/surface_charging_lut.h5
```

`--charging-lut` を省略した場合、release kernel は BEACH history と
`release_kernel.toml` だけから作られ、charging LUT による gate は使いません。

BEACH をまだ使わず、仮定した release model だけで進める場合は `--beach` を渡しません。
この経路では `field_snapshot.h5` の surface geometry、`release_kernel.toml` の
`[source_geometry]`, `[dust]`, `[source]`, `[launch.*]` から
`release_kernels.h5` を作ります。

```bash
drift build-release-kernels \
  --field inputs/field_snapshot.h5 \
  --release-config release_kernel.toml \
  --output prepare/release_kernels/release_kernels.h5
```

最小例:

```toml
[dust]
size_bins = [1.0e-6, 3.0e-6, 10.0e-6]

[source]
flux = 1.0

[source_geometry]
method = "area_stratified"
max_sources = 8192

[launch.default.speed]
distribution = "maxwell_flux" # constant, lognormal, energy_exponential, maxwell_speed, maxwell_flux, histogram
mean_speed = 0.2

[launch.default.angle]
distribution = "cosine_power" # surface_normal, cone, cosine_power, histogram
power = 1.0
```

日照条件などで局所的に分ける場合は、複数 model と selector を書きます。

```toml
[launch.illuminated.speed]
distribution = "maxwell_flux"
mean_speed = 0.2

[launch.illuminated.angle]
distribution = "cosine_power"
power = 1.0

[launch.shadow.speed]
distribution = "lognormal"
mean = 0.03
sigma_ln = 0.5

[launch.shadow.angle]
distribution = "cone"
direction_theta_rms_deg = 5.0

[launch.local_selector]
kind = "illumination_flag"
illuminated_values = [1]
shadow_values = [0]
```

`drift build-kernels` も `--beach` なしで model-only release kernel を作れます。
vdist の runlist と `currents.csv` が揃っていれば charging LUT も同時に作ります。
vdist が未完了の状態で release kernel だけを書きたい場合は、上の
`drift build-release-kernels` を使ってください。BEACH 由来の `Q_crit_mean`,
`t_charge_mean`, `release_margin` などの diagnostics は、この model-only 経路では入りません。

## 7. Dust-Simulation

標準場所に product が揃ったら、Fortran runner でダスト飛翔を計算します。

```bash
drift-sim drift.toml
```

configured `drift-sim` は MPI/OhHelp-only です。`[parallel] nodes` の product は
MPI world size と一致させ、`fields.field_snapshot` を必ず指定します。single-rank の
smoke run では `nodes = [1, 1, 1]` のまま MPI runtime 有効 build で実行できます。

`drift-sim` は `drift.toml` に明示された path だけを読みます。標準 workspace では
次の path を使う想定ですが、Fortran runner 側では自動 fallback 探索をしません。

| key | 標準 path |
|---|---|
| `fields.field_snapshot` | `inputs/field_snapshot.h5` |
| `charging.charging_lut` | `inputs/charging_lut.h5` |
| `source.release_kernels` | `inputs/release_kernels.h5` |

`fields.field_snapshot` から grid field、surface mesh、finbound primitives、
`source.release_kernels` から launch 条件と source geometry、
`charging.charging_lut` から平衡電位を読みます。launch sampling は
`release_kernels.h5` から作った runtime sampler が step ごとに行い、事前に
固定個数の launch rows へ展開しません。`build-release-kernels` の既定では
release source も面積 stratified sampling で粗視化されるため、dense surface mesh の
face 数がそのまま runtime cost になることは避けます。

標準出力:

| path | 内容 |
|---|---|
| `run/dust_output.h5` | `drift-sim` の combined HDF5 product |
| `run/drift_diagnostics.txt` | human-readable diagnostics |
| `run/staging/` | 手動の scratch/staging 領域 |

`drift-sim` は、`[output] hdf5` を省略した場合も `[output] directory` の下へ
`dust_output.h5` を直接書きます。別の場所へ置く場合だけ
次を指定します。

```toml
[output]
directory = "run"
hdf5 = "output/dust_output.h5"
```

`[time] output_interval` ごとに grid 蓄積量を `/records/record_######/` へ逐次書き、
HDF5 を flush します。途中でジョブが落ちても、flush 済み record は読み出せます。
各 record の dataset shape は final field と同じ `(x, y, z, size_bin)` です。record step は
`/records/record_######/step` で確認します。`fields.field_snapshot` がある場合、grid 蓄積は
MPIEMSES 由来の field grid に自動で合わせます。粗く出したい場合は `[output] grid_shape` を
指定します。field snapshot が無い場合も `[output] grid_shape` が蓄積 grid になります。

個別粒子履歴は容量と OhHelp rank 移動の扱いが重いため、標準 output から外しています。
最終時刻の active 粒子 metadata は `/particles`、release/impact/sticking は
`/grid_accumulation` と `/diagnostics` で確認します。

`fields.field_snapshot` に finbound primitives がある場合、衝突判定は finbound を使い、
release/impact/sticking の蓄積は grid へ 1 次 CIC で入れます。可視化で surface 表示が
必要な場合は、解析側で任意の mesh を作り `/grid_accumulation` から補間します。

MPI 実行は OhHelp 空間分割を使います。streaming `/records` は MPI 対応 HDF5 を必須とし、
`<output.directory>/dust_output.h5` へ rank-local hyperslab として逐次 flush します。
final output も同じ shared HDF5 へ grid hyperslab と `/particles` の rank-local slice として集約します。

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
  --output analysis/ \
  --source-scale 0.5 \
  --source-scale 2.0
```

`generated_grid.csv` と `impact_grid.csv` は非ゼロ cell のみを書きます。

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
grid_accumulation = result.grid_accumulation()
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
cp /path/to/release_kernels.h5 inputs/release_kernels.h5

drift-sim drift.toml
drift analyze \
  --input output/dust_output.h5 \
  --output analysis/
```

### MPIEMSES3D + vdist + BEACH から始める場合

```bash
drift init drift_case
cd drift_case

drift import-mpiemses /path/to/MPIEMSES3D_CASE

drift scaffold

# Submit or run prepare/**/work/*/job.sh here.
# Run BEACH externally if beach_charge_history.h5 is not ready yet.

drift build-kernels \
  --beach /path/to/beach_charge_history.h5

drift-sim drift.toml

drift analyze \
  --input output/dust_output.h5 \
  --field inputs/field_snapshot.h5 \
  --output analysis/
```

### Level 1: EMSES 場 + 解析 OML + model-only 放出

EMSES の import 後、外部 vdist/BEACH 計算なしで電流 LUT と放出 kernel を作れる。
`drift.toml` には次を設定する（既存の同名 section は置き換える）。

```toml
[pipeline]
level = 1
fields = "mpiemses"
charging = "oml_maxwell"
release = "model"

[fields]
field_snapshot = "inputs/field_snapshot.h5"
plasma_toml = "inputs/plasma.toml"

[charging]
mode = "equilibrium"
charging_lut = "prepare/charging/oml_maxwell/charging_lut.h5"
surface_charging_lut = "prepare/charging/oml_maxwell/surface_charging_lut.h5"

[oml]
species = "auto"
reference = "z_upper"

[source]
release_kernels = "prepare/release_kernels/release_kernels.h5"
scale = 1.0
macro_particles_per_step = 100
```

`release_kernel.toml` は、例えば `[launch] charge_model="surface_equilibrium", speed=0.1`、
`[source] flux=1.0, rate_model="uniform"` とし、dust.size_bins 等は既存例に従う。
以下の LUT 生成・simulation は KUDPC では計算ノード上で実行する。

```bash
drift build-oml-charging-lut --config drift.toml --targets both
drift build-release-kernels \
  --field inputs/field_snapshot.h5 \
  --release-config release_kernel.toml \
  --charging-lut prepare/charging/oml_maxwell/surface_charging_lut.h5
drift-sim drift.toml
```

builder は drift.toml からの相対パスに出力する。既存の build-release-kernels は現在の
作業ディレクトリを基準にするため、上の例では case のルートから実行する。
OML LUT は tau_Q を持たない。mode=relaxation でも現状の fallback により平衡値になる。
`pipeline` 宣言からの DAG 自動選択・init の level 選択 UI は後続フェーズの対象。
モデルの仮定と species override は [charging_models.md](charging_models.md) を参照。
