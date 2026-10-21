# 実装状況

最終更新: 2026-10-16

## 結論

SPEC v0.1 MVP として必要な本線は実装済みです。

- Python: prepare、MPIEMSES3D/BEACH/vdist 連携、設定モデル由来 release kernel、canonical HDF5 入出力、解析、可視化。
- Fortran: 粒子注入、帯電、力評価、表面衝突、時間発展、HDF5 output と text diagnostics を行う simulation runner。
- HDF5: Fortran は `field_snapshot.h5`, `charging_lut.h5`, `release_kernels.h5` を直接読み、combined `dust_output.h5` を直接書けます。
- dust simulation の本線は MPI/OhHelp configured runner の `drift-sim drift.toml` です。
  Python CLI は prepare と解析を担当します。

## ワークフロー別の到達点

| プロセス | 状況 | 備考 |
| --- | --- | --- |
| MPIEMSES3D output -> `field_snapshot.h5` | 実装済み | `drift tool import-mpiemses`。単一 snapshot を SI 単位の canonical product へ変換する。 |
| vdist -> `charging_lut.h5` | 実装済み | 既定 batch backend: field bundle、species 別分割、vdsolverf-batch job、SI 電流集約、dense LUT。command backend の runlist/CSV も維持。 |
| BEACH representative case plan/work | 実装済み | 代表 surface face の plan、非代表 face の assignment、case work directory 生成まで。BEACH 本体の実行は外部。 |
| BEACH history -> `release_kernels.h5` | 実装済み | `drift tool build-release-kernels --beach ...`。付着・離脱 diagnostics と任意の surface charging gate に対応。 |
| 設定モデル -> `release_kernels.h5` | 実装済み | `drift tool build-release-kernels` を `--beach` なしで実行。Maxwell/lognormal/exponential/histogram speed、angle model、日照 selector に対応。 |
| `field_snapshot.h5` + `charging_lut.h5` + `release_kernels.h5` -> `drift-sim` | 実装済み | Fortran runner が HDF5 を直接読み、MPI/OhHelp で forward 粒子計算を行う。 |
| `dust_output.h5` analysis/plot | 実装済み | `Drift(path)`, `drift analyze`, `drift tool inspect-output`, `drift plot-surface`。 |
| `[pipeline]` source 宣言 | 実装済み | source 宣言から DAG を導出。release_config と jobs.* の検証、state.json による鮮度管理。 |
| Maxwell–OML grid/surface LUT | 実装済み | `drift tool build-oml-charging-lut`、SI species 自動導出/override、基準電位 energy filter、dust raycast photoemission。tau_Q は未計算。 |
| surface equilibrium 初期電荷 | 実装済み | optional surface_potential dataset と抽出半径を用いた Python/Fortran の Q0 計算。 |
| model-only 日照依存 release rate | 実装済み | uniform / cos_incidence / illuminated。flux の面積・時間当たりの規約を保持。 |
| prepare-only section の Fortran 読み飛ばし | 実装済み | dotted table、array of tables を含む。runtime の未知キーは拒否。 |
| 状態駆動 prepare / status / submit / build | 実装済み | level 0–3 preset、冪等な内部処理、vdist/BEACH job 共通化、launcher 投入と収集。 |
| model-only parameter sweep | 実装済み | `drift sweep prepare/submit/status/analyze`、grid/zip、共有 product の鮮度確認、case 再利用、CSV/図の横断集計。 |
| base simulation 投入 | 実装済み | `drift run` と `[jobs.sim]`。status が実行・待機・解析を案内。 |
| CLI の整理 | 実装済み | 通常 command と drift tool。旧名は警告付き非表示 alias。 |
| production campaign orchestration | 設計中 | 大規模 batch 分割、scheduler polling/dependency、restart/checkpoint は対象外。 |

## 実装済み

| 領域 | 状況 | 主な入口 |
| --- | --- | --- |
| canonical HDF5 schema validation | 実装済み | `drift.io.hdf5_schema`, `drift validate --case hdf5_schema` |
| MPIEMSES3D import | 実装済み | `drift tool import-mpiemses`, `drift.io.mpiemses` |
| `plasma.toml` finbound/surface/periodic import | 実装済み | `drift.io.mpiemses_geometry` が SI 変換前の finbound primitives と派生 surface mesh を構築し、`drift.io.mpiemses` が SI 座標へ変換して `field_snapshot.h5` へ格納 |
| DRIFT root setup | 実装済み | `drift init <drift-root>` |
| vdist grid current-phi LUT scaffold/build | 実装済み | `drift tool scaffold --vdist-targets grid`, `drift tool build-charging-kernels --vdist-targets grid`。`max_grid_targets` による代表点 vdist と feature-kNN dense 補間に対応 |
| vdist surface current-phi LUT scaffold/build | 実装済み | `drift tool scaffold --vdist-targets surface`, `drift tool build-charging-kernels --vdist-targets surface`。`[vdist] max_surface_targets` で代表 surface face だけを解き、dense surface LUT へ kNN 補間できる。 |
| grid/surface split vdist scaffold/build | 実装済み | `drift tool scaffold`, `drift tool build-kernels`。grid/surface とも代表点 vdist + dense LUT 補間に対応。 |
| BEACH representative case work scaffold | 実装済み | `drift tool scaffold`, `drift tool build-beach-case-work` |
| vdist velocity range hint / species jobs | 実装済み | `[vdist_velocity_range]` から energy bound + quantile margin を target JSON に追加。`[vdist] species_mode = auto/per_species` で species ごとの job に展開し、`psi,j` を `j_e/j_i` へ合算 |
| photoelectron current in charging LUT | 実装済み | vdist output の `j_photo` / `j_total` を import し、`psi_eq` と `equilibrium_status` を生成。`solver_status` も per `node, psi` diagnostic として保存 |
| 平衡電位の存在判定 | 実装済み | `equilibrium_status` を root / above_grid / multiple / below_grid / no_current に分類。dense LUT は補間後の `j_total` から根を再計算。`drift status` と inspect が件数と対処を表示し、runner は `equilibrium` / `relaxation` で根の無い node を使った更新を `charging_no_equilibrium_lookups` に数える。vdist batch の `psi_grid` 既定は species 温度からの自動格子。 |
| BEACH charge-history postprocess | 実装済み | `drift tool build-release-kernels --beach` |
| 設定モデル release kernel | 実装済み | `drift tool build-release-kernels` を `--beach` なしで実行。`release_kernel.toml` の analytic / histogram speed・angle model と local selector から `/launch_models` を書く。 |
| BEACH release kernel charging gate | 実装済み | `drift tool build-release-kernels --charging-lut ...` で明示した LUT を使う |
| Fortran runner | 実装済み | `drift-sim`。configured runner は MPI/OhHelp-only で、`fields.field_snapshot` と `parallel.nodes` product = MPI world size が必須。 |
| Fortran HDF5 field input | 実装済み | `field_snapshot.h5`, component offset 付き trilinear `Ex/Ey/Ez`, uniform `B`。MPI/spatial 実行では axes/offset metadata と local hyperslab `Ex/Ey/Ez` read を使う。reader は `drift_hdf5_field_snapshot` に分離済み。 |
| Fortran HDF5 release input | 実装済み | `release_kernels.h5` の source/size rate CDF、representative assignment CDF、optional `/launch_models` から runtime direct sampling。analytic speed/angle model と local selector 済み `launch_model_id` に対応 |
| Fortran HDF5 charging input | 実装済み | `charging_lut.h5`, fixed/equilibrium/relaxation/photoemission |
| Fortran HDF5 finbound input | 実装済み | `field_snapshot.h5` の `/geometry/finbound`, `finbound%check_collision` |
| Fortran HDF5 surface input | 実装済み | `field_snapshot.h5` の surface mesh を image/near-surface/raycast 補助に使用。release sampling と impact/sticking accumulation は mesh 非依存 |
| Fortran force options | 実装済み | Lorentz E/B, gravity, polarization, image, ion drag, near-surface |
| Fortran particle storage | 実装済み / OhHelp 最適化中 | configured runner は source injection から active 粒子の advance/transbound まで native `pbuf/pbase` で行い、`t_DustParticle(:)` は inactive/output 用 view として復元する。native `pbuf/maxlocalp` は固定通信容量なので、超過時は明示停止する。`run_uniform_steps` は単体テスト用の一様場 helper として残す。 |
| Fortran parallel controls | 実装済み / 最適化中 | OpenMP particle loop は thread-local accumulation + merge。MPI は OhHelp primary/secondary 空間分割と `ohhelp_transbound` に一本化。field 入力は HDF5 hyperslab local read、charging 入力は HDF5 row-block local read。`ohhelp_transbound` が secondary refresh を要求した場合は、field/charging の secondary buffer を OhHelp broadcast 経路で更新する。advance region 別の粒子あたり実行時間を MPI rank 間で集約し、EMA 平滑化した region weights を OhHelp に戻す。 |
| Output analysis | 実装済み | `Drift(path)`, `drift analyze`, `drift tool inspect-output` |
| Surface visualization | 実装済み | `drift plot-surface` |

## 現時点で未実装または将来拡張

| 領域 | 状況 | 方針 |
| --- | --- | --- |
| Fortran native HDF5 input/output | 部分実装 | `src/io/hdf5/drift_hdf5_io.F90`。`field_snapshot.h5` reader は `drift_hdf5_field_snapshot`、surface/finbound reader は `drift_hdf5_geometry`、table reader は `drift_hdf5_tables`、flux output は `drift_hdf5_flux_output` に分離。`field_snapshot.h5` grid/surface、`charging_lut.h5`、source geometry 付き `release_kernels.h5`、combined `dust_output.h5`。final active particle snapshot は `/particles`、grid density/flux/accumulation は `/records` に出す。spatial mode の streaming `/records` と final output は MPI-HDF5 を必須とし、rank-local slab を shared file の global grid hyperslab へ逐次 flush / aggregate する。 |
| time-dependent / multi-snapshot field | 未実装 | SPEC 上の将来拡張。現状は単一 snapshot。 |
| DRIFTLINK HPC pipeline orchestration | 設計中 | `docs/pipeline.md` の case directory / product DAG 案を叩き台にする。 |
| BEACH representative case plan | 実装済み | `[beach_cases] representative_count` から `beach_case_plan.csv` と `release_kernel_assignment.csv` を prepare で生成。`surface_velocity_distribution.h5` があれば回転不変な full velocity distribution 距離も使用。 |
| Release source coarse geometry | 実装済み | `[source_geometry] method = "area_stratified"` と `max_sources` で dense surface face を release source に粗視化。finbound primitive 直接 sampler と adaptive refinement は次段階。 |
| OhHelp spatial domain decomposition | 実装済み / 入力最適化中 | `docs/parallelization.md`。GitHub dependency の `ohhelp2` / `ohhelp_v2`、DRIFT-owned particle payload adapter、release source compact、`ohhelp_initialize_context` / `ohhelp_transbound` wrapper、`pbuf/pbase` source injection / active particle advance、`sdid(1:2)` の primary/secondary region state、`pbase` 由来の region particle range、field HDF5 hyperslab read、charging HDF5 batched row-block read、`fsizes` lower-bound dense storage 上の secondary field/charging `ohhelp_bcast_field` refresh、secondary flux reduce、shared spatial `/records` / final output hyperslab と `/particles` aggregation は接続済み。`t_DustParticle` と `oh_particle` の SI/grid-normalized 変換は `drift_internal_units` + `drift_ohhelp_particle_codec` に分離済み。MPI launcher 上の 2-rank charging/runtime validation、secondary particle range diagnostics、4.2 GB 実 import field の 4-rank OhHelp/coarse-output smoke を通している。region timing diagnostics、`scripts/compare-ohhelp-performance.sh` による旧/新比較、`scripts/benchmark-mpi-scaling.sh` による MPI scaling smoke を追加済み。残課題は長時間粒子実行での load-balance profile。 |
| Internal normalized unit layer | 部分実装 | `drift_internal_units` に grid/step unit の座標・変位・速度・加速度変換を追加済み。OhHelp active 粒子は `pbuf` の grid/step-normalized state を主記憶にし、SI の `t_DustParticle` view は物理 kernel / I/O 境界へ閉じ込める。現状 runner の force update と I/O product は SI のまま。次段階では MPIEMSES3D の `rescale.F90` / `m_unit_conversion.F90` と同様に、I/O 境界だけ SI、runner 内部は grid/step/S-unit 正規化へ寄せる。 |
| non-sticking collision, rebound, fragmentation | 未実装 | `collision.mode` は `stick` のみ。その他は指定時にエラー。 |
| `impacted` runtime status | 予約 | 現在の stick-only solver は surface attachment を `stuck` と出す。 |
| shared MPI HDF5 aggregation | 実装済み | spatial mode の streaming records と final aggregate は shared MPI-HDF5 file へ rank-local hyperslab で書く。 |
| restart/checkpoint | 未実装 | 出力 product は解析・後処理用。 |

## モジュール分割

`src/main/driver/drift_simulator.f90` は公開 façade です。内部実装は次へ分離済みです。

| モジュール | 役割 |
| --- | --- |
| `drift_simulation_types` | runner 内部型 |
| `drift_parallel_runtime` | rank/world size と rank 別 output directory |
| `drift_particle_advance_options` | `t_DriftConfig` から粒子更新用 option bundle を構築 |
| `drift_ohhelp` | OhHelp 型、定数、context initialize / transbound / field broadcast / flux reduce の DRIFT-local boundary |
| `drift_internal_units` | SI state と grid/step-normalized state の座標・変位・速度・加速度変換 |
| `drift_ohhelp_particle_codec` | `t_DustParticle` と DRIFT-owned `oh_particle` payload の変換。OhHelp の grid-normalized 座標/速度と DRIFT の SI state の差を `drift_internal_units` 経由で閉じ込める |
| `drift_ohhelp_particle_advance` | `oh_particle` を主記憶にしたまま 1 粒子 advance を行い、物理 kernel 境界だけ SI の `t_DustParticle` view を作る adapter |
| `drift_ohhelp_spatial` | native `pbuf/pbase` の compact/restore と spatial owner adapter |
| `drift_ohhelp_regions` | OhHelp `sdid(1:2)` / `sdoms` から primary/secondary の field/charging/flux/collision region state と `pbase` 由来の particle range を作り、field hyperslab refresh、flux reduce/scatter を担う helper |
| `drift_domain_decomposition` | 静的 Cartesian process grid の local/ghost cell range と owner rank |
| `drift_hdf5_io` | canonical HDF5 product の直接読み書き façade |
| `drift_hdf5_field_snapshot` | `field_snapshot.h5` の metadata/full/spatial hyperslab reader |
| `drift_hdf5_geometry` | `field_snapshot.h5` の surface mesh と finbound primitives reader |
| `drift_hdf5_tables` | `charging_lut.h5` と `release_kernels.h5` の table reader。MPI/spatial 用 charging row-block local read も担当 |
| `drift_finbound_collision` | `field_snapshot.h5` 由来 primitive の `finbound%check_collision` |
| `drift_simulation_source` | 粒子注入、粒径 sampling、質量計算 |
| `drift_simulation_particles` | active 粒子ループと粒子 1 個の module-level 更新器。OhHelp `pbuf` active storage でも同じ更新器を使う |
| `drift_simulation_fields` | component offset 付き格子電場補間と charging LUT の空間 trilinear lookup |
| `drift_simulation_forces` | Lorentz、重力、polarization、image、ion drag、near-surface、photoemission |
| `drift_simulation_geometry` | surface/domain 幾何、周期境界、交差判定 |
| `drift_simulation_accumulators` | flux、生成量、衝突量、統計量 |
| `drift_simulation_output` | human-readable text diagnostics |

## 検証済みコマンド

Windows PowerShell では `.venv\Scripts\python.exe` を使っています。現在の `.venv`
は Python 3.13.3 です。Python 3.11 以上なら動く想定です。

```powershell
.venv\Scripts\python.exe -m unittest tests.test_mvp
.venv\Scripts\python.exe -m drift.cli validate --case all
```

Docker `gcc:12` では Fortran toolchain と fpm を入れて確認済みです。

```powershell
docker run --rm -v "${PWD}:/work" -w /work gcc:12 bash -lc `
  "apt-get update >/dev/null && apt-get install -y python3-pip >/dev/null && python3 -m pip install --break-system-packages fpm >/dev/null && make test"
```

`include/` に古い `.mod` が残っていると fpm が stale module を拾うことがあります。
その場合は `build/` と `include/` を削除してから再実行してください。

## 検証ケース

`drift validate --case all` は次を確認します。

- release sampling
- charging equilibrium
- source scaling
- BEACH release kernel
- prepare pipeline
- canonical HDF5 schema
- workflow（level 0–3 synthetic、fake vdist/BEACH を含み 60 秒未満）

軌道積分、force、collision、Fortran HDF5 flux/accumulation と diagnostics は
`fpm test` の Fortran 回帰で確認します。


## prepare Phase 2（2026-10-15）

通常の入口を init / prepare / status / submit / build に整理済み。
init は単一 base template と level 別 fragment から runtime product path を設定する。
prepare は必要な内部処理・job 生成・収集を進め、status は product 鮮度、外部 job 状態と
単一の次コマンドを表示する。値ごとの CLI override、product の手動コピー、manifest の
手読みを通常手順から除いた。旧 tool は互換 manifest を保持する。

Python の workflow 検証は小規模 synthetic データで全 level の product schema、2 回目の
no-op、stale input、dry-run と fake launcher を確認する。実 solver/scheduler 接続と
Fortran の物理検証は別に行う。

## Phase 4: vdist batch charging

- optional `vdist` extra（vdist-solver-fortran >= 1.8）、lazy import。
- OML と共有する SI species 解決と dust-origin photoemission。boundary unit-density、
  explicit emission patch の PDF 内密度、raycast half-Maxwellian の正規化を区別。
- thermal tier 1 / manual tier 0 の速度 cube、surface outward offset、入力 fingerprint による
  field bundle 再利用、kind/species/batch_size ごとの external job。
- summary と全 chunk を検証して q n V_unit F を SI で合算し、既存 feature kNN から grid/surface LUT。
- status の batch/chunk 進捗、submit --only vdist の各 batch 投入、run_prefix と launcher_template。
- `tests/test_vdist_batch.py`: solver 不要の数式/状態テスト、vdsolverf import 時の bundle/batch テスト、
  serial binary があれば in-process API と比較する level-2 submit/build。
  `validate --case workflow` も依存と binary が揃った場合にこの variant を実行する。
- raycast の shifted/anisotropic density 換算は暫定。
  同一 species の raycast + explicit patches 混在は正規化が異なるため拒否する。

## Phase 5: tier 2 autorange

- vdist 1.8（2026-10-19 リリース）の range batch に接続。
  enabled species ごとに Python 不要の `vdist_range_*` job を生成し、結果完成まで電流 batch を保留。
- node/cell 規約を固定し、surface offset 後の最近傍・半径 2 セルの有効 box union・
  非対応 source の labelled thermal fallback・SI margin を実装。
- range は bundle/source/trace 設定、電流 batch は range 結果を fingerprint。
  一種の完了・変更で他種の電流 batch を無用に再生成しない。
- status に種別 range 状態・summary status 分布・autorange/fallback target 率。
  build 後の octree status 3 率を種別に表示し、LUT の `vdist_root_expansion` JSON attribute に保存。
- upstream patch 正規化修正を確認。密度係数 `rho_unit/abs(q)` を保持し、
  `path` normal / `peth` tangential の Gaussian と curf/curfs の電流規約を文書化。
- `tests/test_vdist_autorange.py` の fabricated/native map、dependency gate、鮮度、status、LUT 診断。
  vdsolverf と serial binary があれば level-2 の二段階 submit/build を実行し、
  `validate --case workflow` も autorange variant を含む。
- `validate=true` は未実装として明示エラー。Python+vdist を必要とする追加 stage は残課題。
  本実装の synthetic 検証は物理 case の tier-1 比較や root 拡張率 <5% を保証しない。

## Phase 7: model-only parameter sweep（2026-10-16）

- drift.toml の `[sweep]` から grid/zip を展開し、field/charging を共有した case を生成する。
  fingerprint と永続 case 番号により、リストの追加・並べ替えでは既存 case を再利用する。
- `[jobs.sim]` を `drift run` と sweep で共用し、終了記録・出力欠損・失敗を判定する。
  local job は外側の PMI descriptor を引き継ぐ。空の output.hdf5 は Fortran の既定に合わせる。
- `Drift` の既存 diagnostics / flux / grid accumulation から summary.csv と数値 parameter の図を生成する。
- Python unittest 178 件（2 skip）、全 7 validation case、非 MPI Fortran 回帰、MPI build を確認。
  SysB <queue> の 1-rank batch allocation で level-0 の Maxwell speed × cosine-power angle の
  2×1 sweep を submit --local → analyze まで実行し、2 case の完了、図 2 枚、prepare の no-op を確認した。
- KUDPC では batch shell から case ごとに `srun --mpi=pmi2` を起動する。
  単一 tssrun PMI step の再利用では 2 case 目が失敗したため、この検証は batch に切り替えた。
  実地形・BEACH の物理検証と大規模 campaign は Phase 7 全体の残課題。
