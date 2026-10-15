# Pipeline Usability Review

2026-05-21 時点の `drift init -> import-mpiemses -> scaffold/pre-sim -> build-kernels -> drift-sim`
について、実装を進めながら見えた使い勝手の摩擦点をまとめます。

## 良い点

- `drift init` と `drift import-mpiemses` は進捗 log を出し、`drift.toml` の
  `plasma_toml` / `emses_output_directory` / `field_snapshot` を自動更新できる。
- `field_snapshot.h5`, `charging_lut.h5`, `release_kernels.h5`, `dust_output.h5` に
  canonical product を寄せたため、Python/Fortran の内部境界では CSV bridge や
  互換 fallback を考えずに済む。外部 vdist wrapper との受け渡しだけは
  `jobs.csv` / `runlist.csv` / `currents.csv` を使う。
- dense surface mesh は release source から切り離され、grid accumulation + finbound
  collision が本線になっている。
- vdist grid LUT は全 grid 直接計算ではなく、代表 grid 点 vdist + feature kNN 補間を
 使える。

## 主な摩擦点

1. prepare/scaffold/pre-sim の入口の混乱。**Phase 2 で解決済み。**
   通常は source 宣言と `init / prepare / status / submit / build` を使い、低レベル処理は
   `drift tool` に集約した。値ごとの override は通常 CLI から除去し、drift.toml を設定入口にした。
2. manifest の手読み、鮮度判定と外部結果の追跡。**Phase 2 で解決済み。**
   `prepare/state.json` と入力 fingerprint を使い、status に product 鮮度、kind 別 job 状態と
   次の単一コマンドを表示する。prepare 再実行で不要な計算を避ける。
3. launcher と runtime product path の手作業。**Phase 2 で基本経路を実装済み。**
   `jobs.*.launcher_template` に投入方法を宣言し、status.json に時刻・command・scheduler output・
   job id と実行終了状態を記録する。`submit --dry-run/--local` に対応する。
   init が products/ の runtime path を設定し、prepare が不整合を修正行付きで検出する。
   scheduler polling、cancel、dependency、大規模 batch 分割は今後の対象。
4. MPI runtime test の実行方法が直感的でない。
   - `ENABLE_MPI_RUNTIME=1 fpm test` は build できても、fpm が MPI launcher なしで test を
     直接起動すると `MPI_Init` が PMI metadata を取れず落ちることがある。
   - skill には記録済み。将来的には `make mpi-test` など、runner 付きの明示 target を追加する。
5. `[output] grid_shape` / output grid coarse-graining がまだ workflow の第一級設定になっていない。
   - EMSES grid をそのまま dust output grid にすると HDF5 record size と memory が大きい。
   - `drift import-mpiemses` または `drift init` で dust output grid を別設定できるようにする。
6. OhHelp 空間分割後の charging input local read 化。対応済み。
   - field は metadata-only read + HDF5 hyperslab local read に移行済み。
   - charging LUT は HDF5 batched row-block local read に移行済み。
   - runtime 本線の secondary field/charging refresh は `fsizes` lower-bound dense storage と
     `ohhelp_bcast_field` 経路に移行済み。
   - 残る最適化は production scale での HDF5 call 数と cache/memory profile の確認。

## 次に直す順

1. MPI runtime の runner 付き build/test 導線を引き続き改善する。
2. `[output] grid_shape` と coarse-graining の選択を研究規模に合わせて案内する。
3. production 規模での batch 分割、scheduler polling/dependency、BEACH adaptive refinement を進める。

## Phase 2 の検証

level 0–3 の synthetic workflow、2 回目 prepare の no-op、input touch と無関係な config 変更、
fake launcher と dry-run、互換 alias/tool dispatch を Python 回帰で確認する。
`drift validate --case workflow` は実 solver を使わず、小規模なので all にも含める。
BEACH と vdist を同時に準備するため、代表点選定は利用可能な field/geometry と明示的な
velocity distribution に固定し、後から完成する surface currents で暗黙に選び直さない。
