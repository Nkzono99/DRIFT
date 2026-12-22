# 使用方法

## 最短手順: level 0（外部計算なし）

```bash
drift init case0 --level 0
cd case0
drift prepare
drift status
drift run             # [jobs.sim] を設定。計算ノード内では --local も可
drift analyze --input output/dust_output.h5 --output analysis/
```

一様 E/B、重力、有限 domain と平面 source を使います。放出速度・粒径・初期電荷は
`release_kernel.toml`、時間刻みと力は `drift.toml` を編集します。既存 release builder と
configured runner が snapshot を必要とするため、prepare は domain 下端の平面 2 面と
2×2×2 grid を持つ `inputs/field_snapshot.h5` を生成します。snapshot の格子 E/B はゼロで、
runtime は `[fields] electric/magnetic` を加算します。電位は一様 E に対応する線形電位です。

## 局所放出から再着地分布を求める

月重力下の平面で、半径 1 µm の粒子を局所的に一度放出する例です。
`drift init case0 --level 0` で作った 2 ファイルの該当する表に次のキーを設定します。
放出後も 0.8 s まで追跡します。初速 0.55 m/s で鉛直に投げたときの往復時間は約 0.68 s です。

```toml
# drift.toml
[pipeline]
uniform_grid_shape = [40, 40, 4]

[time]
dt = 0.004
max_time = 0.8
max_steps = 200
output_interval = 200

[source]
start_step = 1
end_step = 1
macro_particles_per_step = 4096
```

```toml
# release_kernel.toml
[source]
rate_model = "gaussian_xy"
flux = 100.0
center_xy = [-0.20, 0.0]
sigma_xy = [0.08, 0.12]

[launch]
speed = 0.55

[launch.default.angle]
distribution = "cosine_power"
power = 1.0
```

`drift prepare`、`drift run`、`drift analyze --input output/dust_output.h5 --output analysis` を
順に実行します。`analysis/generated_grid.csv` と `analysis/impact_grid.csv` の
`generated_count` と `impact_count` をそれぞれ `(i,j)` ごとに合計すると、放出位置と
着地位置の重み付き水平分布が得られます。物理座標は出力 HDF5 の `/grid/x,y` にあります。
`summary.txt` の `total_emission_rate`、`total_impact_rate`、`total_escape_rate` と
`active_rate` で粒子の収支を確認できます。
上の条件で seed 12345、1 MPI rank の例では、セル中心で測った水平標準偏差
`(σx, σy)` は放出時の (0.082, 0.120) m から再着地時の (0.138, 0.163) m に広がり、
全放出粒子が下端に戻りました。

同じ `[source]` と速度・角度分布を level 1、2 の `release_kernel.toml` でも使えます。
その場合は preset の `[launch] charge_model = "surface_equilibrium"` を保持すると、
初期電荷は表面 LUT、飛翔中の帯電は格子 LUT から計算します。

## 最短手順: level 1（MPIEMSES3D + 解析 OML）

```bash
drift init case1 --level 1 --emses-dir /path/to/emses
cd case1
drift prepare
drift status
drift run             # [jobs.sim] を設定。計算ノード内では --local も可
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

## パラメータスイープ

BEACH を実行する前に、level 0–2 の model-only release を格子上で比較できます。
base の `drift prepare`（level 2 は submit/build も）を完了し、field と charging product を
fresh にしてください。sweep は共有 product を再計算せず、case ごとの release kernel を
Python 内で生成します。`release_kernel.toml` には比較する分布を先に設定します。

```toml
# release_kernel.toml に追加（既存 [launch] speed/charge は保持可能）
[launch.default.speed]
distribution = "maxwell_speed"
mean_speed = 0.1
[launch.default.angle]
distribution = "cosine_power"
power = 1.0
```

設定の入口は `drift.toml` です。

```toml
[sweep]
name = "launch_speed"
mode = "grid"
[sweep.parameters]
"release.launch.default.speed.mean_speed" = [0.05, 0.1, 0.2]
"release.launch.default.angle.power" = [1.0, 4.0]
"drift.source.scale" = [1.0]

[jobs.sim]
executable = "drift-sim" # PATH または base drift.toml からの相対 path
launcher_template = "sbatch {job_sh_q}"
run_prefix = "srun --mpi=pmi2"
```

`sbatch` は利用先の partition/time/--rsc 指定を含む wrapper に置き換えてください。
KUDPC の短い 1-rank run なら、例えば `[jobs.sim]` に次の launcher を設定できます。
`parallel.nodes` の積と MPI rank 数は一致させ、`executable` は MPI/OhHelp 有効の build を指します。

```toml
launcher_template = "SLURM_CONF=/etc/slurm/sysB/slurm.conf tssrun -p <queue> -t 0:10:0 --rsc p=1:t=1:c=1 -sopt srun --mpi=pmi2 bash {job_sh_q}"
run_prefix = ""
```

SysA の login node から SysB の partition `<queue>` を使う例です。別 system/partition を使う場合は
`sinfo -h -o %P` で確認して変更してください。ここでは外側の tssrun/srun が MPI 環境を
用意するため run_prefix は空にします。内部に srun を重ねると controller の step と競合して
待機する場合があります。batch shell からの実行では上の `run_prefix="srun --mpi=pmi2"` を使います。

```bash
drift sweep prepare
drift sweep status
drift sweep submit --dry-run
drift sweep submit
# 完了後。計算ノード上なら submit --local で順次実行も可能
drift sweep analyze
```

`grid` は直積、`zip` は同じ長さのリストを位置ごとに組み合わせます。同一組み合わせの重複は
1 case にまとめます。`release.` は release 設定、`drift.` は runtime 設定を指します。
未知の key はその key 名を示して拒否します。共有 product を変える section と管理用 path の
制約は [inputs.md](inputs.md#sweep-と-jobssim) を参照してください。

生成先は `sweeps/launch_speed/case_NNNN/` です。各 case に `drift.toml`,
`release_kernel.toml`, `products/release_kernels.h5`, `job.sh`, `case.json` と job 状態を置きます。
field/charging/plasma の参照は base の絶対 path、release と output は case 固有です。
`cases.csv` は現在の組み合わせの一覧です。組み合わせに対する番号を保存するため、リストの追加・
並べ替えで既存 case を再生成しません。リストから外した case は保存したまま集計対象から除外します。
設定・共有 product・生成物が変わった case だけ再生成し、旧 directory は `archive/` に保存します。
投入中の case の再生成は拒否するため、完了後に prepare を再実行してください。

`status` は pending/submitted/done/failed と次の command を表示します。終了 code が 0 かつ
出力がある case が done です。`analyze` は現在の fresh な完了 case のみを読み、未完了数も表示します。
`summary.csv` に emission/impact/escape/active rate、平均飛行時間・距離・電荷、grid accumulation と
flux の合計、平均 impact speed/charge を出します。既存 diagnostics の定義・単位を引き継ぎ、
無粒子時などの未定義平均は NaN とします。各数値 scalar parameter に対する散布図を
`figures/` に保存します。他の parameter が異なる点も表示し、統計的有意性の判定や平均化は行いません。

base 単独実行も同じ `[jobs.sim]` で `drift run`（または計算ノード内で `drift run --local`）を
使えます。`drift status` は準備完了時に `drift run`、投入中に `drift status`、実行完了時に
`drift analyze` を案内します。`--dry-run` は投入・実行状態・出力を変更しません。

KUDPC で sweep 全体を `--local` で順次実行する場合は、batch shell から
`run_prefix="srun --mpi=pmi2"` で case ごとに独立した MPI step を作ります。
tssrun の 1 つの PMI step を複数の MPI 実行で再利用すると、2 case 目が失敗する場合があります。
通常の `sweep submit` では上の launcher_template が case ごとに allocation を作ります。

## 最短手順: level 2（MPIEMSES3D + vdist）

```bash
drift init case2 --level 2 --emses-dir /path/to/emses
cd case2
# drift.toml の [vdist.solver] executable と [jobs.vdist] launcher_template を設定
drift prepare
drift status
drift submit
# 外部計算完了後
drift build
drift run             # [jobs.sim] を設定。計算ノード内では --local も可
drift analyze --input output/dust_output.h5 --output analysis/
```

既定の `[vdist] backend = "batch"` は optional extra `pip install -e '.[vdist]'`
（vdist-solver-fortran >= 1.8）を使います。`vdsolverf-batch` は別途ビルドして PATH に置くか、
`[vdist.solver] executable` に指定します。species は plasma.toml から自動解決し、
SI の `psi_grid` と thermal box を EMSES 単位に変換します。
現行の MPIEMSES3D と旧名を読む emout/vdist を組み合わせる場合、DRIFT は
`toml2inp` を使い、帯電計算用の namelist を `prepare/vdist/source/` に生成します。
元の run の HDF5 と入力はそのまま参照できます。解析 OML と vdist で同じ
太陽風粒子種を選ぶには、auto モードの各 species 表にゼロ始まりの
`species_index` と `enabled = false` を指定して対象外の種を除けます。
1.8 は range batch と emission-patch 正規化修正を含む upstream リリースです。
開発版は `16d341b` 以降のソースと、そのソースからビルドした共有ライブラリ・batch を使います。

`prepare` は EMSES field bundle を `prepare/vdist/field_bundle/` に一度書き、
(kind, species) ごとに `batch_size`（既定 4096）点へ分割します。
`prepare/jobs/vdist_{kind}_{species_index}_{NNNN}/` に `batch.nml`, `targets.npy`,
`psi.npy`, `input.json`, `job.sh` を保存します。surface は face 中心から外向き法線へ
`surface_offset`（既定 0.5 grid）ずらした位置で評価します。bundle 作成前に配列容量を表示し、
入力が不変なら再利用します。HDF5 読み込みを伴うため、KUDPC では prepare/build も計算ノードで行います。

`drift submit --only vdist` は各 batch を `launcher_template` で投入します。
`status` は batch の done/submitted/pending 件数と `.done` marker による chunk 進捗を表示します。
全 batch の `out/summary.json` と chunk が揃ったら `build` が species 電流を SI で合算し、
既存の feature kNN 補間で grid/surface LUT を生成します。batch は currents.csv を経由しません。
`build` の代わりに `prepare` を再実行しても収集できます。

KUDPC の小規模 serial/OpenMP 例（資源は実際のケースに合わせる）:

```toml
[vdist]
backend = "batch"
species = "auto"
batch_size = 4096
psi_grid = [-10.0, -5.0, 0.0, 5.0, 10.0] # volts

[vdist.solver]
executable = "/path/to/vdist-solver-fortran/build/batch-serial/bin/vdsolverf-batch"
chunk_size = 16

[jobs.vdist]
run_prefix = ""
launcher_template = "tssrun -p <queue> -t 0:40:00 --rsc p=1:t=8:c=8 bash {job_sh_q}"
```

```bash
tssrun -p <queue> -t 0:40:00 --rsc p=1:t=8:c=8 drift prepare
drift submit --only vdist
drift status
tssrun -p <queue> -t 0:40:00 --rsc p=1:t=8:c=8 drift build
# 既に計算ノードにいる小規模検証では drift submit --only vdist --local
```

`launcher_template` は scheduler への投入、`run_prefix` は確保した資源内で executable の
直前に置く command です（例 `srun`、環境によって `mpiexec.hydra -n 16`）。
MPI 版では rank 数・thread 数に一致する資源を確保し、batch job script から `srun` で実行します。
上の p=1 の例に複数 rank の mpiexec を追加しないでください。

既存 wrapper を使う場合は `[vdist] backend = "command"` を明示し、`command_template` と
`[[vdist_velocity_range.species]]` を従来通り設定します。この経路は per-target runlist/CSV と
grid/surface 各 1 個の aggregate job を維持します。

### Level 2 の autorange（tier 2）

`[vdist_velocity_range] mode="autorange"` とし、
`[vdist_velocity_range.autorange]` に forward trace 設定を置きます
（全キー・既定値は [入力仕様](inputs.md#tier-2-vdist_velocity_rangeautorange)）。
共通 bundle から species ごとの範囲を先に求め、その結果から電流 batch を作ります。

```bash
# prepare/build は計算ノードで実行。submit は設定した launcher を使う。
drift prepare                  # vdist_range_{species_index} を登録
drift submit --only vdist      # range job 完了を待つ
drift status
drift prepare                  # 完了した species の電流 batch を生成
drift submit --only vdist      # 電流 batch 完了を待つ
drift build
drift status
```

計算ノード内の小規模検証では両 submit に `--local` を付けます。
range job の `batch.nml` は `mode="velocity_range"` で、Python 不要です。
`out/velocity_range/summary.json` と全配列が揃うまで電流計算を保留します。
species ごとに完了次第 prepare でき、他種の待機で既存 batch を作り直しません。
status は range の状態・status-code 分布、grid/surface の autorange と thermal fallback の割合を表示。
build 後は octree status 3（root 拡張）の割合を species ごとに表示し、LUT metadata にも残します。
割合が高ければ range の coverage・safety_factor・trace 長や margin を確認します。

grid node は包含セル（内部境界は正方向側、最上端だけ最終セル）、surface は outward offset 後の
最近傍セルを参照します。無効 surface セルは既定半径 2 セル内の有効 box の union、
残る無効セルや raycast 光電子などの非対応 source は thermal fallback を使います。
すべての box に共通 margin を適用します。range は厳密な envelope ではありません。
`validate=true` の追加 Python+vdist stage は今回は未実装で、指定すると明示エラーになります。

## 最短手順: level 3（MPIEMSES3D + vdist + BEACH）

```bash
drift init case3 --level 3
cd case3
# drift.toml: emses_output_directory、vdist.solver executable、beach_cases command_template、jobs.* launcher_template を設定
drift prepare
drift status
drift submit
# vdist と BEACH の両方が完了後
drift build
drift run             # [jobs.sim] を設定。計算ノード内では --local も可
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
| `init [root] --level 0..3 [--emses-dir PATH] [--force]` | preset と標準 directory を生成。level 1–3 は MPIEMSES3D の root/output または runops の run を相対・絶対パスで指定できる。runops では `work/latest/` の場と同一 run の `input/plasma.toml` を追跡する。既存設定は force 指定時だけ上書き。 |
| `prepare [--only fields\|charging\|release]` | 準備できる step を実行、job を生成、完了結果を収集。 |
| `status [--json]` | 宣言、product の存在と鮮度、job 状態、次の command。読み取りのみ。 |
| `submit [--only vdist\|beach] [--local] [--dry-run]` | 未投入・失敗・出力欠損 job を投入。submitted/done は再投入しない。 |
| `build [--only charging\|release] [--allow-missing]` | product 構築・収集のみ。import/job 生成は行わない。 |
| `run [--local] [--dry-run]` | 準備済み base の drift-sim job を jobs.sim で投入。 |
| `sweep prepare\|submit\|status\|analyze` | model-only release の parameter sweep。 |

上の init 以外のコマンド（sweep は各 subcommand）は `--config` を受け付けます。`--only` は依存 step を暗黙実行せず、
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

## runops で実行する

[runops](https://github.com/Nkzono99/runops) 2.13 以上では、DRIFT の adapter
（`drift/runops_adapter.py`、entry point 名 `drift`）が run の入力、job の command、完了判定を
受け持ちます。1 run は `drift-sim input/drift.toml` の 1 回の実行で、product は作りません。

1. project の `.venv` に Python 側を入れます。`runo init "drift=drift-simulator @ git+https://github.com/Nkzono99/DRIFT@v0.2.0"`
   で `runops.toml` に書かれます。
   runops 2.14 以上では `runo init drift` だけで、simulator の索引
   （[runops-index](https://github.com/Nkzono99/runops-index)）からこの package と下の
   `resolver_mode`、`executable = "drift-sim"` が書かれます。
2. drift-sim を build し、`runops.toml` の `executable` をその path にします（drift-sim が
   `PATH` にあれば `"drift-sim"` のままで動きます）。runops 2.13 の `runo init drift` が書く
   `executable = "drift"` は Python CLI を指すので、書き換えてください。

   ```bash
   PROFILE=release scripts/fpm-env.sh install --prefix "$HOME/opt/drift"   # DRIFT の checkout で
   ```

   ```toml
   [simulators.drift]
   adapter = "drift"
   package = "drift-simulator @ git+https://github.com/Nkzono99/DRIFT@v0.2.0"
   resolver_mode = "local_executable"
   executable = "/home/<user>/opt/drift/bin/drift-sim"
   ```

3. DRIFT の workspace で product を作ります（`drift init ws --level 0`、`cd ws`、`drift prepare`）。
4. `runo case new flat -s drift` が level 0 の `drift.toml` を置きます。`fields.field_snapshot`、
   `source.release_kernels`（と `charging.charging_lut`）を workspace の product の絶対 path に
   します。level 1–3 では `drift prepare` 後の workspace の `drift.toml` を写してもかまいません。
   `[pipeline]`、`[jobs]`、`[sweep]` は drift-sim が読まないので残してよいです。product を
   case の `input/` に置けば `drift.toml` からの相対 path で参照できますが、run ごとに複製されます。
5. `case.toml` の `[job]` の rank 数（`ntasks` または `processes`）を `[parallel] nodes` の積に
   合わせ、`runo new flat --set time.max_steps=5000` と `runo submit` で実行します。

| hook | 動作 |
|---|---|
| `render_inputs` | params を `input/drift.toml` に適用し、`[output] directory` を `../work/latest`（`drift.toml` からの相対）にする。`[output] hdf5` は file 名だけ残す。drift-sim は 1 行ずつ読むため、配列を 1 行に書いた形で書き戻す。product が無いとき、path が 256 文字を超えるときは run を作らない |
| `build_command` | `<executable> input/drift.toml`。MPI rank は runops の launcher が起動する |
| `detect_status` | 全 rank が `drift_diagnostics.txt`（1 rank は `work/latest/`、複数 rank は `work/latest/rank_NNNNNN/`）を書いていれば completed。`work/` に job log などがあれば failed、空なら unknown |
| `validate_params` | schema に無い key、`[output]` の key、prepare 専用 section の key、product の元になる `[fields]`/`[charging]`/`[domain]`/`[photoemission]` の key（`charging.mode` と product の path を除く）を run ごとに変えると警告する |
| `check_inputs` | executable が Python CLI の `drift` のとき、`[parallel] nodes` の積が job の rank 数と違うときに `runo submit` を止める |
| `keep_patterns` | `runo tidy --purge-work` で `drift_diagnostics.txt` と job log を残す |
| `case_template` | level 0 の runtime 設定（`[pipeline]`、`[jobs]` なし） |
| `agent_context_dir` | project に skill `drift-runops` を置く |

drift-sim は再開できないので `extend_inputs` は無く、`runo new --from RUN --continue` は拒否されます。
出力は `work/latest/dust_output.h5` で、`drift analyze --input work/latest/dust_output.h5 --output analysis/`
で解析します。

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

vdist bundle 作成で `data.inp` がない旨のエラーになる場合、古い emout が呼ぶ
`toml2inp` と plasma.toml の互換性を確認してください。この環境の emout 2.16 の converter は
`[[species]] label` を受け付けません。合成 batch 検証は省略可能な label を使わず、
EMSES の診断間隔 ifdiag と熱速度・qm を含めています。元データに必要な field HDF5 がない場合は、
対応する use_electric_field / use_magnetic_field の設定も確認します。
