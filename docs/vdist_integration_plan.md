# vdist-solver-fortran 連携と prepare 整理の設計計画（暫定）

> 状態: 設計計画ドラフト（2026-10-14 改訂）。実装前の計画であり、ここに書いた API 名・設定キーは
> 実装時に `SPEC.md` / `docs/inputs.md` と突き合わせて確定する。
> 対象: DRIFT `450c104` 時点、vdist-solver-fortran `v1.7.1` 時点。

## 0. 要約

DRIFT の charging LUT 生成は、`jobs.csv -> runlist.csv -> input.json -> (外部 wrapper) ->
currents.csv -> charging_lut.h5` の骨格まで実装済みだが、次が欠けている。

| # | ギャップ | 現状 | 影響 |
|---|---|---|---|
| G1 | VDF から `j(psi)` を作る計算本体 | `command_template` の例に `run_vdist_current.py` とあるだけで実体がない | vdist を呼んで LUT を作る経路が end-to-end で動かない |
| G2 | 速度範囲の自動推定 | `[vdist_velocity_range]` は `speed_quantile` を手入力する等方 speed 上限のみ。vdist 側の `estimate_velocity_range_map` と未接続 | 範囲の取りこぼし・過大 box による計算量増。species ごとの手入力が必要 |
| G3 | 大規模実行 | `run_vdist_runlist` は job ごとに subprocess を直列実行。vdist の MPI 層は Python/mpi4py ベースで `get_probabilities` のみ | target 数 1e4 x species では field 読み込みの重複と scheduler job 数が破綻する |
| G4 | prepare workflow の複雑さ | `prepare` / `scaffold` / `pre-sim` / `build-*` / `collect-*` / `import-*` が並び、EMSES・vdist・BEACH の三つの外部計算の状態を利用者が追う必要がある | 使い方の学習コストと手順ミス |
| G5 | 段階的な研究の進め方が workflow に表れていない | model-only release kernel の経路は実装済みだが、BEACH 経路と同じ重さの手順として扱われている | 「まず数値モデルで放出後の運動を見る」段階が最短経路になっていない |

方針。

1. **電流積分（VDF -> `j(psi)`）は vdist-solver-fortran の Fortran コアに置く。**
   ctypes 経由の Python API（解析用）と、MPI 対応 Fortran 実行ファイル
   `vdsolverf-batch`（大規模 LUT 生成用）の両方から同じ関数を呼ぶ。
2. **Python は prepare と collect で一度ずつ**しか噛ませない。計算ノードに Python と
   mpi4py は不要にする。場の整形（EMSES 読み込み・relocation）は Python が一度だけ行い、
   `field bundle` として書き出す。
3. **`psi_grid` は VDF 評価の後処理**として扱う。target x species あたり VDF 評価は 1 回。
4. 速度範囲は **3 階層**（手入力 / `plasma.toml` 由来の熱速度解析推定 / vdist autorange）。
5. prepare は **「場・帯電・放出の 3 つの source 宣言」から DAG を導く状態駆動の
   単一コマンド**に寄せ、低レベル subcommand は `drift tool` 名前空間へ降格する。
6. **fidelity level** を定義し、model-only release kernel + 解析 OML LUT の段階
   （外部計算なし、または EMSES のみ）を最短経路として先に整える。BEACH 込みは最終段階。

## 1. 現状整理

### 1.1 DRIFT 側（実装済み）

| 要素 | 場所 | 備考 |
|---|---|---|
| target 抽出・特徴量 stratified 代表点 | `drift/prepare/vdist/jobs.py`, `selection.py` | grid / surface、EMSES 単位変換付き |
| 速度範囲 hint | `drift/prepare/vdist/velocity_range.py` | `energy_bound_quantile_margin`。`speed_quantile` は手入力 |
| runlist / job dir / `input.json` | `drift/prepare/vdist/runlist.py` | `schema = drift.vdist_job`, `version = 0.1.0-dev`。species 展開 |
| 実行 | `drift/prepare/vdist/run_runlist.py`, `runner.py` | subprocess 直列 |
| 集約・LUT 化 | `collect_currents.py`, `import_currents.py`, `lut_interpolation.py` | `psi,j` を species 符号で `j_e/j_i` に合算。代表点 -> dense LUT の feature kNN 補間 |
| model-only release kernel | `drift/prepare/release/`, `release_kernel.toml [launch.*]` | Maxwell / lognormal / exponential / histogram speed、angle model、日照 selector、Fortran runtime sampling |
| BEACH 経路 | `drift/prepare/beach/`, `drift/release/beach.py` | 代表 case plan、assignment、charge history の後処理 |

### 1.2 vdist-solver-fortran 側（v1.7.1）

| API | 並列 | 備考 |
|---|---|---|
| `get_probabilities(particles)` | OpenMP 粒子並列、MPI 粒子並列 (`vdsolverf.emses.mpi`, mpi4py) | 返り値は **密度 1 に正規化した Maxwellian PDF 値**。密度は呼び出し側で掛ける |
| `get_probabilities_octree(position[], velocity_bounds[])` | OpenMP 空間点並列。MPI 版なし | root box の端に signal があれば自動拡張。`leaf_bounds` は中間 box も含む |
| `estimate_velocity_range_map(ispec)` | OpenMP source patch 並列 | 全 EMSES セルの `vx/vy/vz` min/max。open boundary と emission surface が source。raycast 光電子・二次電子は対象外。`npz` 保存可 |

場の整形はすべて Python 側（`create_relocated_ebvalues`: EMSES HDF5 読み込み、E 場 relocation、
species 別 accumulated potential、背景 B 加算）で、Fortran は `ebvalues(nz+1, ny+1, nx+1, 9)`
配列と trimmed namelist を受け取るだけ。`fpm.toml` に HDF5 依存はなく `app/` は空。
毎回の呼び出しで EMSES HDF5 を読み直す。

## 2. G1: 電流積分と実行形態

### 2.1 分担

| 段階 | 担当 | 内容 |
|---|---|---|
| prepare | Python 一回 (`drift prepare`) | species ごとの `ebvalues` と trimmed namelist を `prepare/vdist/field_bundle/` に書く。target 一覧、`psi_grid`、速度 box、octree 設定を batch 入力ファイルにまとめる |
| 実行 | Fortran `vdsolverf-batch` | bundle と batch 入力を読み、MPI rank で target を分担、rank 内は既存 OpenMP octree。速度空間 sweep の中で `psi_grid` 全点の電流 moment を同時に積算し、サンプル配列を外に出さない |
| collect | Python 一回 (`drift build`) | 出力を既存の `collect` と `import` で `charging_lut.h5` にする |
| 解析 | Python API | 同じ Fortran コア関数を ctypes で呼ぶ。対話的な VDF 可視化や単点の電流曲線 |

利点: 計算ノードに Python/mpi4py が不要、場の読み込みが rank あたり一回、電流積分の
実装が一つ（解析で見る値と LUT の値が同じコードから出る）、DRIFT 側の出力契約は不変。

### 2.2 電流モデル（OML）

species `s`（電荷 `q_s`、質量 `m_s`、遠方密度 `n_s`）について、target 位置 `x` の
正規化 VDF `p_s(v)`（vdist の返り値）から

```text
f_s(v)      = n_s p_s(v)
sigma(v)    = 1 - 2 q_s psi / (m_s |v|^2)      (m_s |v|^2 / 2 > q_s psi のとき、それ以外は 0)
j_s(psi; x) = q_s ∫ f_s(v) |v| sigma(v) d^3v
```

とする。`I_s = pi a^2 j_s` は SPEC 5.2 の定義と一致する。`n_s` は `plasma.toml` から
Python prepare が決め、batch 入力に数値として渡す。Maxwellian の場合の解析解
（斥力側 `j0 exp(-q psi / kT)`、引力側 `j0 (1 + q psi / kT)` 相当）を単体テストの基準にする。

適用条件（`docs/physics.md` に明記する）:

- `a ≪ λ_D,local`。捕集半径 `r_c = a sqrt(1 + 2|q psi|/(m v^2))` の範囲で背景電位差が
  `psi` より小さいこと。μm 以下のダストでは実用上満たされる。
- backtrace VDF は境界源につながらない捕捉粒子を含まない。
- ダストからプラズマへの逆作用なし（テスト粒子）。
- 表面から数 `a` 以内は BEACH の領域で、DRIFT の LUT は放出後の自由飛翔に適用する。

### 2.3 Fortran コアに追加する関数

```text
evaluate_dust_currents(
  bundle, ispec, n_targets, position(3, n), velocity_box(6, n),
  n_psi, psi_grid(n_psi), octree params, n_threads,
  -> j(n_psi, n), solver_status(n), statistical_error(n_psi, n), n_samples(n))
```

- 内部は既存の octree sweep を使い、sample ごとに `p(v) |v| sigma(v, psi_k)` を
  terminal box の体積重みで `psi_k` 全点に積算する。terminal box（子を持たない box）の
  判定はコア側で行う。
- `statistical_error` は `sum_box (pmax - pmin) * volume * max(|v| sigma)` を上限として返す。
- `solver_status` は octree status（1: signal なし、2/4: 容量超過、3: 拡張、5: 不正 bounds）
  の target 内最大値。
- `method = grid` 相当（規則格子 + 台形則）も同じ interface で持ち、検証用にする。
- surface target は face center が境界面上にあるので、法線方向へ `surface_offset`
  （既定 0.5 grid）だけ離した点で評価する。offset は Python prepare が行い、batch 入力に
  記録する。
- ctypes 公開は `vdsolverf.emses.get_dust_currents(...)` とし、`sync-wrapper-interface`
  skill の対象に入れる。

### 2.4 field bundle

| ファイル | 内容 | 形式 |
|---|---|---|
| `plasma-vdsolverf.inp` | 既存 `TempolaryInput` が書く trimmed namelist | namelist |
| `ebvalues_ispec{N}.npy` | species ごとの `ebvalues(nz+1, ny+1, nx+1, 9)` | npy（HDF5 依存を避ける。Fortran 側は npy v1 header の最小 reader を持つ） |
| `bundle.json` | `directory`, `istep`, `nx/ny/nz`, species 一覧, `use_*_field`, 生成時刻 | JSON |

writer は `vdsolverf.io.write_field_bundle`、reader は Fortran `m_field_bundle` と
Python `vdsolverf.io.read_field_bundle` の両方を持ち、往復テストで整合を保つ。

### 2.5 batch 入力と出力

batch 入力（`prepare/vdist/{grid,surface}/batches/batch_NNNN.json`）:

```json
{
  "schema": "drift.vdist_batch", "version": "0.1.0-dev",
  "bundle": "../../field_bundle",
  "psi_grid": [...],
  "solver": {"method": "octree", "dt": ..., "max_step": ..., "scout_bins": [...], ...},
  "species": [{"ispec": 0, "charge": ..., "mass": ..., "density": ..., "name": "electron"}],
  "targets": [{"job_id": 12, "target_kind": "grid", "target_id": 345,
               "position": [x, y, z], "box": {"0": [vxmin, ..., vzmax], "1": [...]},
               "output_csv": "work/job_000012/currents.csv"}]
}
```

出力は従来どおり target x species ごとの `work/job_*/currents.csv`
（`psi,j,solver_status,statistical_error,n_samples`）。`collect` / `import` は無変更。
`--resume` で `currents.csv` が揃っている target は skip する。

### 2.6 `[vdist.solver]` 設定

`drift.toml` に `[vdist.solver]` を新設し、batch 入力の `solver` へ転記する。

| key | 既定 | 意味 |
|---|---|---|
| `emses_output_directory` | `[fields] emses_output_directory` | bundle 生成に使う EMSES 出力 dir |
| `istep` | import 時の `--timestep` | `import-mpiemses` が manifest に残す |
| `dt`, `max_step`, `use_adaptive_dt` | `data.inp.dt`, `30000`, `false` | backtrace 設定 |
| `method` | `"octree"` | `octree` / `grid` |
| `scout_bins`, `max_depth`, `max_samples_per_cell`, `max_leaves_per_cell`, `refine_threshold_rel`, `edge_threshold_rel`, `expand_factor`, `max_expansions` | vdist 既定 | octree |
| `velocity_bins` | `[16, 16, 16]` | `grid` 用 |
| `surface_offset` | `0.5` | grid 単位 |
| `use_electric_field`, `use_magnetic_field` | `true` | vdist の flag |

`src/main/config/drift_config.f90` の既知キー一覧と `schemas/drift_config.schema.json` を
同時に更新する（忘れると `drift-sim` が設定を拒否する）。

### 2.7 species の自動導出

`plasma.toml` の `[intp] qm`, `[plasma] wp`, `[meta.physical.species]` から
`q_s`, `m_s`, `n_s`, `vth_s`, `v_drift_s` を導出する `drift/prepare/vdist/species.py` を
新設し、`drift/charging/photoemission_config.py` の `_resolve_species_groups` を共用する。
`[vdist] species = "auto"` を既定にし、`[[vdist_velocity_range.species]]` の手入力は
override 用に残す。`nflag_emit = 2` の boundary photoelectron は負電荷 species として
`j_e` に合算する（既存方針）。

## 3. G2: 速度範囲の自動推定

### 3.1 階層

| tier | `[vdist_velocity_range] mode` | 入力 | 出力 | 位置づけ |
|---|---|---|---|---|
| 0 | `"manual"` | `speed_quantile` 手入力 | 等方 speed 上限（既存） | 互換維持 |
| 1 | `"thermal"`（新既定） | `plasma.toml` の `vth`, `vdri`, `vdthz/vdthxy`, `qm` | `speed_quantile = |v_drift| + coverage_sigma * vth` を既存のエネルギー保存式で target phi へ伝搬 | 追加依存なし。autorange 非対応 species の fallback |
| 2 | `"autorange"` | 共通 bundle から vdist range batch の `.npy` + `summary.json` | セルごとの異方 box | source envelope を実際に trace する本命（Phase 5 実装済み） |

batch 入力の `box` には tier に関わらず 6 成分 box を書き、`range_source`
（`manual` / `thermal` / `autorange` / `autorange_fallback`）を併記する。
octree の root box 自動拡張が最後の安全網になる。

### 3.2 tier 2 の流れ

```text
drift prepare                            # [vdist_velocity_range] mode = "autorange" なら
  -> prepare/jobs/vdist_range_{N}/batch.nml を external job として登録
     (write_range_batch、vdsolverf-batch mode="velocity_range"、Python 不要)
drift submit --only vdist                 # range 完了を待つ
  -> out/velocity_range/{vx_min,...,status}.npy と summary.json
drift prepare（再実行）                   # read_range_batch_results から電流 batch を生成
  grid target   : node を含む [lo,hi) セル。内部 node は正方向側、最上端は最終セル
  surface target: offset 後の最近傍セル。status != OK なら半径 r 以内の有効セルの union
  無効/非対応源 : tier 1 へ fallback し range_source = autorange_fallback
  SI 変換後、いずれも margin_fraction / margin_speed で半幅を拡張
drift submit --only vdist                 # 電流 batch 完了を待つ
drift build
```

`[vdist_velocity_range.autorange]` に `dt`, `max_step`, `use_adaptive_dt`, `coverage_sigma`,
`coverage_mode`, `eps_rel`, `safety_factor`, `source_samples_per_cell`, `minimum_count`,
`accumulator_cache_size`, `fallback_radius`（既定 2）, `validate` を置く。
coverage_sigma または relative_density + eps_rel を選ぶ。status 0 かつ有限・正幅のみ採用し、
surface union は Chebyshev 半径、周期 wrap なし。raycast 等の非対応 source は thermal 固定。
`validate=true` は Python+vdist の追加 compute stage が必要なため今回は実装せず、明示エラー。
range は bundle/source/trace 設定、電流 batch は range 結果の fingerprint に依存する。
最低 vdist は 1.8（次リリース。開発版 `16d341b` 以降とその native build）。

### 3.3 診断

- `drift status` に種別 range job 状態、summary の status 分布、grid/surface の autorange/fallback 比を出す。
- `build` 後に種別の octree `status = 3`（root 拡張あり）の代表 target 率を出し、
  LUT metadata `vdist_root_expansion` に件数・割合を保存する。種間最大 status からは計算しない。
  容量制限 status 2/4 が優先されるため、すべての root 拡張を数える指標ではない。
  coverage、trace 長、`safety_factor` や margin を調整する判断材料にする。

## 4. G3: 大規模実行

### 4.1 並列 3 層

| 層 | 担当 | 設定 |
|---|---|---|
| A: Slurm job 分割 | `drift prepare` が target を `batch_size` ごとに切り、`prepare/jobs/vdist_*/job.sh` を書く | `[vdist] batch_size`, `[jobs.vdist] launcher_template` |
| B: MPI rank（target 並列） | `vdsolverf-batch` 内の MPI。rank 0 が chunk を配る dynamic dispatch（octree の target あたりコストは数十倍ばらつくため最初から dynamic にする） | `ntasks`, `chunk_size` |
| C: OpenMP | 既存 octree の空間点並列 | `cpus_per_task` |

`vdsolverf-batch` は MPI なしでも OpenMP 単体で動くようにビルドし（`-DVDSOLVERF_MPI`
相当の preprocessor 切り替え）、テストはシリアル版で回す。

### 4.2 KUDPC での形

```bash
# [jobs.vdist] launcher_template の例。{ntasks} 等は prepare が埋める
tssrun -p gr10451a --rsc p={ntasks}:t={cpus_per_task}:c={cpus_per_task}:m=8G \
  srun vdsolverf-batch --input {input_json_q} --resume
```

`/tmp` はログインノードローカルなので、一時ファイルは `prepare/vdist/work` に向ける。
ビルドは `mpiifx` または `gfortran` + MPI で、KUDPC plugin の手順に従う。

### 4.3 vdist-solver-fortran 側の作業一覧

優先順。

1. `evaluate_dust_currents` コア関数と terminal box 判定（2.3）。
2. field bundle の writer / reader（2.4）。
3. `app/vdsolverf_batch.f90`: batch 入力の JSON reader（依存を増やさないため最小 parser、
   または prepare 側で namelist に変換して渡す。後者の方が Fortran 側は楽）、MPI dispatch、
   `--resume`、`--estimate-range` モード。
4. ctypes 公開 `get_dust_currents` と `sync-wrapper-interface` 更新。
5. `estimate_velocity_range_map` の大規模格子は現状の OpenMP + bounded cache で足りる想定
   （dense range 配列 x 8 で 512^3 なら約 10 GB）。sub-domain 分割版は後回し。

## 5. G4: prepare workflow の整理

### 5.1 source 宣言から DAG を導く

利用者が決めることは実質 3 つしかない。`drift.toml` にそれを宣言させ、prepare の DAG は
宣言から導く。

```toml
[pipeline]
level = 1                # 0-3。init が書く preset 名。下の 3 つが実体
fields = "mpiemses"      # uniform | mpiemses | file
charging = "oml_maxwell" # fixed | oml_maxwell | vdist | file
release = "model"        # model | beach | file
```

`[release]` は `release_kernel.toml` の section 名と衝突し Fortran parser が拒否するため、
宣言は `[pipeline]` にまとめる。Fortran runner は prepare 専用 section
（`pipeline`, `oml`, `vdist*`, `beach_cases`, `jobs*`）を section 単位で読み飛ばし、
key 単位の既知リスト管理をやめる。prepare 専用 section の検証は Python が一元的に行う。

設定の入口は `drift.toml` 一本にする（2026-10-15 決定）。`drift prepare` などの CLI は
`--config` と `--only` 程度に絞り、現在の 20 個近い override 引数は廃止する。

| 宣言 | 必要な外部計算 | prepare が作るもの |
|---|---|---|
| `fields = uniform` | なし | なし（`[fields] electric/magnetic` を使う） |
| `fields = mpiemses` | EMSES（済んでいる前提） | `field_snapshot.h5`, `plasma.toml` |
| `charging = fixed` | なし | なし |
| `charging = oml_maxwell`（新設） | なし | `field_snapshot.h5` の局所 `phi`, `n` と `plasma.toml` の温度から Maxwell OML で `charging_lut.h5` を解析的に作る |
| `charging = vdist` | vdist batch | field bundle, batch 入力, `job.sh`, `charging_lut.h5` |
| `release = model` | なし | `release_kernel.toml` から `release_kernels.h5` |
| `release = beach` | BEACH 代表 case | case plan, assignment, `job.sh`, `release_kernels.h5` |
| `* = file` | なし | `inputs/` の持ち込み product を検証して使う |

`oml_maxwell` は vdist なしで帯電を入れられる中間段階で、fidelity level 1（5.4）を
成立させるために新設する。

### 5.2 コマンドを 5 つに絞る

| コマンド | 役割 | 置き換える既存コマンド |
|---|---|---|
| `drift init` | root と `drift.toml`、`release_kernel.toml` を作る。`--level` で preset（5.4） | `init` |
| `drift prepare` | 状態駆動・冪等。宣言と既存 product を見て、作れるものは作り、外部計算が要るものは `prepare/jobs/<name>/` に job を書く。終了時に次の行動を 1 行で出す | `import-mpiemses`, `scaffold`, `pre-sim`, `prepare`, `build-vdist-*`, `build-beach-*` |
| `drift status` | 一画面。宣言、各 product の有無と鮮度、外部 job の完了数、欠損、次に打つコマンド | `inspect-prepare` |
| `drift submit [--only vdist\|beach]` | `prepare/jobs/*/job.sh` を `[jobs.*] launcher_template` で投入。`--local` でその場実行 | `run-vdist-runlist`, 手動 `job.sh` |
| `drift build` | 外部 job の出力を集約して product 化（`charging_lut.h5`, `release_kernels.h5`） | `build-kernels`, `build-charging-kernels`, `build-release-kernels`, `collect-*`, `import-*` |

`analyze`, `plot-surface`, `validate` はそのまま。`inspect-*` と低レベル subcommand は
`drift tool <name>` に移し、help の一覧から隠す（互換 alias は 1 リリース残す）。

`drift prepare` を 2 回打てば十分、という形にする。1 回目で job が書かれ、`submit` して、
2 回目（または `build`）で product ができる。鮮度判定は manifest に入力ファイルの
mtime と hash を残して make 風に行う。

### 5.3 外部 job の統一

vdist と BEACH で別々になっている job の置き方を `prepare/jobs/<kind>_<NNNN>/`
（`input.*`, `job.sh`, `status.json`, `log/`）に揃える。`status` と `submit` は kind を
問わず同じ構造を読む。`[jobs.vdist]`, `[jobs.beach]` に `launcher_template` と資源量を置く。

### 5.4 fidelity level と preset

研究の進め方そのものを level として定義し、`drift init --level N` で preset を出す。

| level | fields | charging | release | 外部計算 | 用途 |
|---|---|---|---|---|---|
| 0 | uniform | fixed | model | なし | 積分器・力・衝突の検証、放出モデルの感度 |
| 1 | mpiemses | oml_maxwell | model | EMSES のみ | 実地形・実電場での放出後運動。帯電は解析 OML |
| 2 | mpiemses | vdist | model | EMSES + vdist | 鞘内の非 Maxwell 帯電を入れる |
| 3 | mpiemses | vdist | beach | EMSES + vdist + BEACH | 放出条件まで物理的に閉じる本格計算 |

level 間で `drift.toml` の差分は `[pipeline]` の 3 行だけになるようにし、level 1 の結果に
level 2 の LUT を差し替えて比較できることを設計上の要件にする。

## 6. G5: model-only release kernel を先に走らせる経路

### 6.1 位置づけ

BEACH を回す前に、放出カーネルを数値モデル（Maxwell / lognormal / exponential / histogram
speed、cosine-power / cone angle、日照 selector）で与え、放出後の運動・堆積・帯電の
感度を見る段階を level 0 / 1 / 2 として先に完成させる。BEACH 経路（level 3）は
その後に同じ product 形式で差し替える。

### 6.2 実装済みと不足

| 項目 | 状況 | 計画 |
|---|---|---|
| launch model（speed / angle / selector）と Fortran runtime sampling | 実装済み | そのまま |
| 初期電荷 `q0` | `[launch] charge` / `charge_distribution`、BEACH があれば `Q_crit_mean` | model-only 用に `charge_model = "surface_equilibrium"` を追加し、surface LUT または `oml_maxwell` の `psi_eq` から `Q0 = 4 pi eps0 a psi_eq(face)` を作る。離脱直後の帯電状態の仮定として自然 |
| release rate | `[source] flux` の全体 scale のみ | model-only では face ごとの rate を `illumination` / `solar_incidence_angle` / `surface_charge_density` の関数として与える `rate_model` を追加（`uniform`, `cos_incidence`, `table`） |
| parameter sweep | 実装済み（Phase 7 の model-only 部分） | drift.toml の `[sweep]` から grid/zip を `sweeps/<name>/case_NNNN/` へ展開。`drift sweep prepare/submit/status/analyze` で共有 product の鮮度確認、case 実行、CSV/図の横断集計 |
| 検証の錨 | `docs/VALIDATION.md` に一部 | level 0 で一様重力・一様電場の弾道解析解、level 1 で単一粒子の軌道を Python 参照積分と比較 |
| 文書 | `usage.md` に散在 | level ごとの「最短手順」を `usage.md` 冒頭に置き、BEACH は最後の章にする |

### 6.3 最短手順（level 1 の目標形）

```bash
drift init case --level 1
cd case
# drift.toml の [fields] emses_output_directory を書く
drift prepare          # field_snapshot.h5, oml_maxwell charging_lut.h5, release_kernels.h5
drift run              # [jobs.sim] で executable / launcher / run_prefix を設定
drift analyze --input output/dust_output.h5 --output analysis/
```

level 2 は `[pipeline] charging = "vdist"` に変えて `prepare` / `submit` / `build` を挟む
だけ、level 3 はさらに `[pipeline] release = "beach"` にするだけ、という形を目標にする。

## 7. 帯電モデル（過渡・定常）の扱い

`charging_lut.h5` の `j_s(psi; x)` は定常・過渡の両モデルの共通入力になる。

- 荷電時間は太陽風中 (n 5e6 m^-3, 10 eV) の 1 μm 粒子で 100 s 程度、表面光電子鞘
  (n 1e8 から 1e9 m^-3) でも秒程度で、弾道飛行 (1 s 程度) と同程度以上。
  瞬時定常は `tau_Q ≪ 飛行時間` の極限でしか正当化できず、過渡モデルを本線にする。
- 過渡モデルは線形緩和 `Q -> Q_eq, tau_Q` ではなく
  `dQ/dt = pi a^2 sum_s j_s(psi(Q), x) + I_ph(psi)` を LUT の psi 補間で直接積分する。
  `tau_Q ≪ dt` で stiff になるので psi について陰的 Newton 一段、または局所 `dI/dpsi` の
  指数積分にし、`tau_Q ≪ dt` の格子点では定常解へ落とす。定常モデルは同じコードの極限。
- 小粒径では離散性が効く（psi 3 V で a 0.1 μm なら電子 200 個程度）。到着率を
  Poisson 過程とみなす確率的帯電を optional の第三モードとして残す。
- これらは `docs/physics.md` の帯電モデル節と SPEC の `[charging] mode` に反映する。

## 8. 検証計画

| 項目 | 方法 | 合格基準 |
|---|---|---|
| OML 積分（Fortran コア） | 一様 Maxwellian の synthetic bundle で `j(psi)` を解析解と比較 | 相対誤差 1e-2 以下（octree depth 既定） |
| bundle 往復 | Python writer -> Fortran reader -> Python reader | bit 一致 |
| `vdsolverf-batch` end-to-end | vdist の `test_native_regressions.py` の `synthetic_input` 相当の最小 case で serial 実行 | `currents.csv` の列契約、`solver_status` の伝搬、`--resume` |
| MPI dispatch | 同 case を p=1 と p=4 で実行 | 出力一致 |
| 速度範囲 tier 1 vs 2 | 同じ case で両 tier の box を比較 | octree `status = 3` 率 < 5 % |
| LUT の物理検証 | 一様プラズマ MPIEMSES3D 小 case。表面から離れた点で Maxwell OML 標準解と、表面直上で EMSES 表面電位の符号・桁と比較 | `psi_eq` の相対誤差 5 % 以内 |
| `oml_maxwell` vs `vdist` | level 1 と level 2 の `psi_eq` を鞘の外で比較 | 鞘外で一致、鞘内で差が説明できる |
| スケーリング | `vdsolverf-batch` を p=1, 4, 16 で実行 | 1 rank あたり効率 70 % 以上 |
| workflow | level 0 から 3 を `drift validate --case workflow_level{N}` で synthetic 実行 | 各 level が `[pipeline]` 3 行の差分だけで通る |

## 9. フェーズ

| phase | 内容 | 主な変更 | 完了条件 |
|---|---|---|---|
| 0 | 設定の枠。`[pipeline]` 宣言、Fortran の prepare 専用 section 読み飛ばし、`[vdist.solver]`, `[jobs.*]`, `[vdist_velocity_range] mode/species`。Fortran 既知キーと JSON schema | `drift/config.py`, `drift/prepare/vdist/settings.py`, `src/main/config/drift_config.f90`, `schemas/`, `configs/` | 既存 test が壊れず、新キーが受理される |
| 1 | level 0 / 1 の最短経路。`oml_maxwell` LUT builder、`charge_model = surface_equilibrium`、`rate_model`、`drift init --level`、`usage.md` 冒頭の level 別手順 | `drift/charging/oml_maxwell.py`（新）, `drift/prepare/release/`, `drift/cli/init.py`, `docs/usage.md` | EMSES 出力だけから `drift-sim` まで通る |
| 2 | prepare 整理。状態駆動 `prepare`、`status`、`submit`、`build`、`prepare/jobs/` 統一、`drift tool` 降格、manifest の鮮度判定 | `drift/prepare/workflow.py` 再構成, `drift/cli/`, `docs/usage.md`, `docs/pipeline.md` | level 1 と level 3（BEACH 部分は mock）が新コマンドで通る |
| 3 | vdist コア。`evaluate_dust_currents`, terminal box, bundle writer/reader, ctypes 公開 | vdist-solver-fortran `src/emses/`, `vdsolverf/io/`, `vdsolverf/emses/wrapper.py` | OML 単体テストと bundle 往復テスト |
| 4 | `vdsolverf-batch`（serial -> MPI）、`--resume`、`--estimate-range`、DRIFT 側 batch 入力生成と tier 1 速度範囲、species 自動導出 | vdist `app/`, DRIFT `drift/prepare/vdist/batches.py`, `species.py`, `velocity_range.py` | level 2 が end-to-end で通り、8192 target 規模を 1 job で完走 |
| 5 | tier 2 autorange 接続、surface fallback、診断を実装。二段階 prepare/submit/build を synthetic 検証。追加 Python validation stage と実 case の tier 1 比較は残課題 | DRIFT `drift/prepare/vdist/autorange.py`, `status` | synthetic 回帰。実 case の物理精度・root 拡張率の合格基準は引き続き評価 |
| 6 | 過渡帯電モデル（LUT 直接積分、stiff 対応、optional 確率的帯電） | `src/physics/charging/`, `docs/physics.md`, SPEC | 一様プラズマで `tau_Q` と解析解一致 |
| 7 | model-only parameter sweep と base の `drift run` 実装済み。level-0 compute-node smoke と単体検証。実 case の物理検証・BEACH 全体検証は継続 | `drift sweep`, `[jobs.sim]`, `docs/*` | 検証表 8 の実 case / BEACH 項目は未完 |

依存関係: 1 と 3 は独立で並行可能。2 は 1 の後。4 は 2 と 3 の後。5 は 4 の後。
6 は 1 の後いつでも。7 は最後。

## 10. 未決事項・リスク

- **密度正規化**: `n_s` を `wp` から逆算するか `[meta.physical.species]` の density を使うか。
  Phase 4 の species 自動導出で確定する。
- **batch 入力の Fortran 側 parser**: JSON を Fortran で読むか、prepare が namelist +
  バイナリ表に変換して渡すか。後者を推奨（依存を増やさない）。
- **surface target の offset**: 0.5 grid が妥当かは case 依存。grid LUT と surface LUT の
  `psi_eq` 連続性で調整する。
- **autorange の適用外 species**: raycast 光電子・二次電子は tier 1 fallback 固定。
- **空間補間**: 代表点の `j(psi)` を特徴量 kNN で広げると、電子反射領域と光電子支配領域の
  境界で非物理的な混合が起き得る。鞘境界付近は代表点密度を上げるか `psi_eq` の連続性を
  `status` で監視する。
- **互換性**: 既存 subcommand は `drift tool` alias として 1 リリース残す。
  `prepare_manifest.json` の形式変更は version を上げる。
- **メモリ**: octree の sample 配列はコア内で積算して捨てる。`max_samples_per_cell * chunk_size`
  の上限で `chunk_size` を決める。

- **dense charging LUT のスケーリング（Phase 6 の残課題）**: `[node, psi]` 電流配列は
  row-block local read と OhHelp secondary refresh で rank ごとの複製を避けるが、
  常駐量は `nodes_local * npsi * 8 bytes * 配列数`、総量は全 node 数に比例する。
  very large grid ではディスク量・総メモリともスケールしない。代表点/疎表現、
  圧縮、chunk cache 等の代替表現と reader の設計を今後検討する。
