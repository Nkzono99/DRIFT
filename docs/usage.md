# 使用方法

## 最短手順: level 0（外部計算なし）

```bash
drift init case0 --level 0
cd case0
drift prepare
drift status
drift-sim drift.toml
drift analyze --input output/dust_output.h5 --output analysis/
```

一様 E/B、重力、有限 domain と平面 source を使います。放出速度・粒径・初期電荷は
`release_kernel.toml`、時間刻みと力は `drift.toml` を編集します。既存 release builder と
configured runner が snapshot を必要とするため、prepare は domain 下端の平面 2 面と
2×2×2 grid を持つ `inputs/field_snapshot.h5` を生成します。snapshot の格子 E/B はゼロで、
runtime は `[fields] electric/magnetic` を加算します。電位は一様 E に対応する線形電位です。

## 最短手順: level 1（MPIEMSES3D + 解析 OML）

```bash
drift init case1 --level 1
cd case1
# drift.toml の [fields] emses_output_directory に計算済み MPIEMSES3D root を設定
drift prepare
drift status
drift-sim drift.toml
drift analyze --input output/dust_output.h5 --output analysis/
```

`plasma.toml` と ex/ey/ez HDF5 が必要です。prepare は SI の field snapshot と plasma.toml を
`inputs/` に取り込み、Maxwell–OML の grid/surface LUT と model-only release kernel を
`products/` に生成します。runtime の charging mode は current_balance（LUT 電流の過渡積分）、初期電荷は surface
LUT の平衡電位から求めます。import が更新した fields/domain/photoemission、力設定などの
キーは実行結果に表示します。2 回目の prepare は入力が同じなら `up to date` になります。

level 1–3 の飛翔中は `current_balance` が既定です。初期の表面平衡電荷から出発しても、
局所電流と飛行時間に応じて Q が変化します。瞬時平衡比較には `[charging] mode="equilibrium"`、
小粒子の離散到着には次を指定します。

```toml
[charging]
mode = "stochastic"
charging_lut = "products/charging_lut.h5"
stochastic_max_mean_per_substep = 0.25
```

stochastic には LUT 内の j_e/j_i が必要で、任意の j_photo も使います。
各 rank の `drift_diagnostics.txt` で charging の反復、fallback、外挿、substep 数を確認します。
外挿 warning があれば LUT の psi_grid を見直します。モデルと強剛性時の定常近似は
[charging_models.md](charging_models.md#飛翔中の過渡帯電phase-6) を参照。

## 最短手順: level 2（MPIEMSES3D + vdist）

```bash
drift init case2 --level 2
cd case2
# drift.toml: emses_output_directory、[vdist] command_template、[jobs.vdist] launcher_template を設定
drift prepare
drift status
drift submit
# 外部計算完了後
drift build
drift-sim drift.toml
drift analyze --input output/dust_output.h5 --output analysis/
```

vdist wrapper は `input.json` を読み、各 target の `currents.csv` を書きます。
DRIFT は grid/surface 各 1 個の aggregate job を投入します。
小さなローカル検証では `drift submit --local` で順に実行できます。
`build` の代わりに `prepare` を再実行しても収集できます。

## 最短手順: level 3（MPIEMSES3D + vdist + BEACH）

```bash
drift init case3 --level 3
cd case3
# drift.toml: emses_output_directory、vdist/beach_cases の command_template、jobs.* の launcher_template を設定
drift prepare
drift status
drift submit
# vdist と BEACH の両方が完了後
drift build
drift-sim drift.toml
drift analyze --input output/dust_output.h5 --output analysis/
```

BEACH の代表 case は field/geometry と任意の velocity distribution に基づいて選び、
vdist と同時に準備します。各 case が `beach_charge_history.h5` を出力すると、
assignment を使って release kernel に展開します。BEACH の物理入力を構成して計算する
wrapper 自体は外部に用意します。preset の空 command_template は実計算を行いません。

level は preset ID です。実際の DAG は `[pipeline] fields/charging/release` の宣言から
決まります。level 間で共通 runtime 設定を維持し、必要な prepare section だけを追加します。

## 設定と日常操作

通常の prepare 操作は `drift.toml` を唯一の設定入口とし、相対 path はこのファイルの
ある directory を基準にします。別 root から使う場合は `--config case/drift.toml` を指定します。
release 設定の場所は `[pipeline] release_config`（既定 `release_kernel.toml`）です。

| command | 用途 |
|---|---|
| `init [root] --level 0..3 [--force]` | preset と標準 directory を生成。既存設定は force 指定時だけ上書き。 |
| `prepare [--only fields\|charging\|release]` | 準備できる step を実行、job を生成、完了結果を収集。 |
| `status [--json]` | 宣言、product の存在と鮮度、job 状態、次の command。読み取りのみ。 |
| `submit [--only vdist\|beach] [--local] [--dry-run]` | 未投入・失敗・出力欠損 job を投入。submitted/done は再投入しない。 |
| `build [--only charging\|release] [--allow-missing]` | product 構築・収集のみ。import/job 生成は行わない。 |

上の init 以外の 4 コマンドは `--config` を受け付けます。`--only` は依存 step を暗黙実行せず、
指定カテゴリだけを処理します。入力不足は status に残ります。build は欠損 path を列挙して
失敗します。`--allow-missing` は未完了 step を残し、完成済みの入力だけで実行可能な step を
進めます。欠損 target を補間して不完全な product を作ることはしません。

通常の生成先は次の通りです。init が runtime path を設定するので、生成後のコピーは不要です。

| 設定 | path |
|---|---|
| `fields.field_snapshot` | `inputs/field_snapshot.h5` |
| `charging.charging_lut` | `products/charging_lut.h5`（level 1–3） |
| `charging.surface_charging_lut` | `products/surface_charging_lut.h5`（level 1–3） |
| `source.release_kernels` | `products/release_kernels.h5` |

non-file source で charging/release path が生成先と違う場合は、修正すべき TOML 行を示して
エラーにします。prepare はこの 3 つの path を自動で書き換えません。
既存 HDF5 を持ち込むときは宣言を `file` にして、対応 runtime path を指定します。
HDF5 schema を検証し、ファイルを上書きしません。

scheduler launcher の例:

```toml
[jobs.vdist]
launcher_template = "tssrun -p <partition> -t 1:00:00 --rsc p=1:t=8:c=8 bash {job_sh_q}"

[jobs.beach]
launcher_template = "sbatch {job_sh_q}"
```

`<partition>` は利用可能な partition 名に置換してください。`{job_sh_q}` / `{job_dir_q}` は
shell quote 済みです。生の `{job_sh}` / `{job_dir}` と `{name}` も使えます。
launcher がない場合は設定例付きで失敗します。`--dry-run` は command の表示だけを行い、
status.json を書きません。`--local` は `bash job.sh` をそのプロセスで順次実行します。
本番外部計算と drift-sim は KUDPC の計算ノードで実行してください。

## Install と dust simulation

Python 3.11 以上、Fortran toolchain、fpm、MPI/OhHelp と MPI-HDF5 が必要です。

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e .
drift validate --case all
```

configured runner は MPI/OhHelp を使い、`[parallel] nodes` の積と MPI world size を一致させます。
`[output] directory` の既定 preset は `output` です。`[output] grid_shape` で蓄積 grid を
粗くできます。`/records/record_######/` は output_interval ごとに flush され、final active
particle は `/particles`、生成・衝突量は `/grid_accumulation` と `/diagnostics` へ保存されます。
finbound primitives を含む snapshot では runtime の衝突判定にそれを使います。

## 解析

```bash
drift analyze --input output/dust_output.h5 --output analysis/ --source-scale 0.5 --source-scale 2.0
drift plot-surface --input output/dust_output.h5 --field inputs/field_snapshot.h5 \
  --quantity generated_count --output analysis/generated_count.png
```

`generated_grid.csv` と `impact_grid.csv` は非ゼロ cell のみを出力します。
Python では `from drift import Drift` として `Drift("output/dust_output.h5")` を読み、
`diagnostics()`, `flux_totals()`, `grid_accumulation()`, `source_scaling([0.5, 2.0])` を使えます。

## 上級利用: drift tool

個別処理には従来の引数を保った低レベル API を使えます。

```bash
drift tool --help
drift tool import-mpiemses --help
drift tool build-vdist-jobs --help
drift tool inspect-field --input inputs/field_snapshot.h5
drift tool inspect-output --input output/dust_output.h5 --output analysis/summary.json
drift tool inspect-prepare --input prepare/state.json
```

tool 一覧: build-vdist-jobs, build-vdist-runlist, run-vdist-runlist,
collect-vdist-currents, import-vdist-currents, build-beach-case-plan,
build-beach-case-work, build-kernels, build-charging-kernels, build-release-kernels,
build-oml-charging-lut, import-mpiemses, inspect-field, inspect-charging-lut,
inspect-release-kernels, inspect-beach, inspect-output, inspect-prepare,
prepare, scaffold, pre-sim。

旧トップレベル名は 1 リリースだけ非表示 alias として残り、stderr に新しい form を通知します。
旧 prepare は旧 override flag がある呼出しだけ互換経路へ送ります。明示的な旧経路は
`drift tool prepare` です。新しい prepare/status/submit/build に値ごとの override はありません。
legacy tool が生成する prepare_manifest.json は互換用です。新 workflow は state.json を使います。

検証は `drift validate --case workflow` で level 0–3 の synthetic flow を実行できます。
小規模で 60 秒未満のため `--case all` にも含みます。実 solver の精度・scheduler 接続と
Fortran の軌道計算は、この Python workflow 検証とは別に確認します。
