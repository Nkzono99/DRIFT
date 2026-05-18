# 実装状況

最終更新: 2026-05-18

## 結論

SPEC v0.1 MVP として必要な本線は実装済みです。

- Python: prepare、MPIEMSES3D/BEACH/vdist 連携、canonical HDF5 入出力、解析、可視化、Fortran bridge 管理。
- Fortran: 粒子注入、帯電、力評価、表面衝突、時間発展、raw CSV/text 出力を行う simulation runner。
- HDF5: Fortran はまだ直接読み書きせず、Python が canonical HDF5 と Fortran CSV bridge を相互変換します。
- Python `drift run`: 小規模検証・MVP 確認用の経路として維持しています。

## 実装済み

| 領域 | 状況 | 主な入口 |
| --- | --- | --- |
| canonical HDF5 schema validation | 実装済み | `drift.io.hdf5_schema`, `drift validate --case hdf5_schema` |
| MPIEMSES3D import | 実装済み | `drift import-mpiemses`, `drift.io.mpiemses` |
| `plasma.toml` finbound/surface/periodic import | 実装済み | EMSES grid coordinate の `finbound_table.csv` と派生 surface mesh |
| vdist grid current-phi LUT prepare | 実装済み | `drift prepare --vdist-targets grid` |
| vdist surface current-phi LUT prepare | 実装済み | `drift prepare --vdist-targets surface` |
| grid/surface split vdist prepare | 実装済み | `drift prepare --vdist-targets both` |
| vdist velocity range hint | 実装済み | `[vdist_velocity_range]` から energy bound + quantile margin を target JSON に追加 |
| BEACH charge-history postprocess | 実装済み | `drift build-release-kernel --beach` |
| BEACH release kernel charging gate | 実装済み | `surface_charging_lut.h5` または `charging_lut.h5` |
| Python trajectory MVP | 実装済み | `drift run` |
| Python force options | 実装済み | Lorentz E/B, gravity, polarization, image, ion drag, near-surface |
| Python surface collision | 実装済み | finbound-derived mesh, segment-triangle, stick, `surface_detection_substep` |
| Fortran runner | 実装済み | `drift_run`, `drift run-fortran` |
| Fortran field bridge | 実装済み | `field_table.csv`, trilinear `Ex/Ey/Ez`, uniform `B` |
| Fortran launch bridge | 実装済み | `launch_table.csv` from `release_kernel.h5` |
| Fortran charging bridge | 実装済み | `charging_table.csv`, fixed/equilibrium/relaxation/photoemission |
| Fortran finbound collision bridge | 実装済み | `finbound_table.csv`, `finbound%check_collision` |
| Fortran surface bridge | 実装済み | `surface_table.csv`, accumulation/source-to-sink/near-surface |
| Fortran force options | 実装済み | Lorentz E/B, gravity, polarization, image, ion drag, near-surface |
| Fortran parallel controls | 実装済み | OpenMP particle loop, rank/world-size based output split |
| Fortran output conversion | 実装済み | `drift convert-fortran-output` |
| Fortran pipeline bridge | 実装済み | `drift run-fortran-pipeline` |
| Output analysis | 実装済み | `Drift(path)`, `drift analyze`, `drift inspect-output` |
| Surface visualization | 実装済み | `drift plot-surface` |

## 現時点で未実装または将来拡張

| 領域 | 状況 | 方針 |
| --- | --- | --- |
| Fortran native HDF5 input/output | 未実装 | 当面は Python CSV bridge を正式経路にする。 |
| time-dependent / multi-snapshot field | 未実装 | SPEC 上の将来拡張。現状は単一 snapshot。 |
| DRIFTLINK HPC pipeline orchestration | 設計中 | `docs/pipeline.md` の case directory / product DAG 案を叩き台にする。 |
| BEACH representative case plan | 実装済み | `[beach_cases] representative_count` から `beach_case_plan.csv` と `release_kernel_assignment.csv` を prepare で生成。`surface_velocity_distribution.h5` があれば回転不変な full velocity distribution 距離も使用。 |
| non-sticking collision, rebound, fragmentation | 未実装 | `collision.mode` は `stick` のみ。その他は指定時にエラー。 |
| `impacted` runtime status | 予約 | 現在の stick-only solver は surface attachment を `stuck` と出す。 |
| native MPI communicator integration | 未実装 | 現状は rank/world 環境変数または config による粒子分割。 |
| restart/checkpoint | 未実装 | 出力 product は解析・後処理用。 |

## モジュール分割

`src/core/drift_simulator.f90` は公開 façade です。内部実装は次へ分離済みです。

| モジュール | 役割 |
| --- | --- |
| `drift_simulation_types` | runner 内部型 |
| `drift_parallel_runtime` | rank/world size と rank 別 output directory |
| `drift_runtime_tables` | Python prepare が生成する CSV bridge の読み込み |
| `drift_finbound_collision` | `finbound_table.csv` の読み込みと `finbound%check_collision` |
| `drift_simulation_source` | 粒子注入、粒径 sampling、質量計算 |
| `drift_simulation_particles` | active 粒子ループ |
| `drift_simulation_fields` | 格子電場補間と charging table lookup |
| `drift_simulation_forces` | Lorentz、重力、polarization、image、ion drag、near-surface、photoemission |
| `drift_simulation_geometry` | surface/domain 幾何、周期境界、交差判定 |
| `drift_simulation_accumulators` | flux、生成量、衝突量、統計量 |
| `drift_simulation_output` | CSV/text raw 出力 |

## 検証済みコマンド

Windows PowerShell では `.venv\Scripts\python.exe` を使っています。現在の `.venv`
は Python 3.13.3 です。Python 3.11 以上なら動く想定です。

```powershell
.venv\Scripts\python.exe -m unittest tests.test_mvp
.venv\Scripts\python.exe -m drift.cli validate --case all
.venv\Scripts\python.exe -c "from drift import Particle, advance_uniform; print('ok')"
```

Docker `gcc:12` では Fortran toolchain と fpm を入れて確認済みです。

```powershell
docker run --rm -v "${PWD}:/work" -w /work gcc:12 bash -lc `
  "apt-get update >/dev/null && apt-get install -y python3-pip >/dev/null && python3 -m pip install --break-system-packages fpm >/dev/null && make test"

docker run --rm -v "${PWD}:/work" -w /work gcc:12 bash -lc `
  "apt-get update >/dev/null && apt-get install -y python3-pip >/dev/null && python3 -m pip install --break-system-packages fpm >/dev/null && make"
```

`make` は Linux 用 `drift/libdrift.so` を更新します。Windows Python が読む
`drift/libdrift.dll` は Docker では再ビルドされません。Windows DLL を更新するには
Windows/MinGW の Fortran toolchain か、別途 cross build 設定が必要です。

`include/` に古い `.mod` が残っていると fpm が stale module を拾うことがあります。
その場合は `build/` と `include/` を削除してから再実行してください。

## 検証ケース

`drift validate --case all` は次を確認します。

- ballistic gravity
- uniform electric field
- uniform magnetic field
- release sampling
- surface collision and `surface_detection_substep`
- charging equilibrium / relaxation
- polarization / image / ion drag / near-surface force
- source scaling
- flux conservation
- deterministic accumulation/source-to-sink distribution
- BEACH release kernel
- prepare pipeline
- Fortran pipeline bridge
- canonical HDF5 schema
