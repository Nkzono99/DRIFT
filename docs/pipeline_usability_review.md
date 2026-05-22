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

1. `drift prepare`, `drift scaffold`, `drift pre-sim` の境界がやや曖昧。
   - `scaffold` は外部 job 雛形作成、`pre-sim` はローカル実行補助、`prepare` は DAG 実行に
     見えるが、ユーザー視点ではどれを選ぶべきか迷いやすい。
   - 次の改善では、通常 workflow を `drift prepare --stage scaffold|collect|build|all`
     のような stage 指定へ寄せるか、`scaffold` を明確に dry-run/generate-only として
     文書・help を揃える。
2. external job の状態確認が manifest JSON 依存で、人間が読むには情報が散らばる。
   - `inspect-prepare` はあるが、未完了 job 数、欠損 output、次に実行する command を
     一画面で出す summary が必要。
   - `prepare/vdist/job.sh` と各 `work/job_*/job.sh` の関係も summary へ出す。
3. HPC scheduler への接続が template 文字列依存。
   - 研究室・スパコンごとの投入方法を手で書ける柔軟性はあるが、初回利用では難しい。
   - 当面は `.agents/skills/run-on-compute-node` と docs に導線を置き、後で DRIFTLINK
     または plugin 化する。
4. MPI runtime test の実行方法が直感的でない。
   - `ENABLE_MPI_RUNTIME=1 fpm test` は build できても、fpm が MPI launcher なしで test を
     直接起動すると `MPI_Init` が PMI metadata を取れず落ちることがある。
   - skill には記録済み。将来的には `make mpi-test` など、runner 付きの明示 target を追加する。
5. `[output] grid_shape` / output grid coarse-graining がまだ workflow の第一級設定になっていない。
   - EMSES grid をそのまま dust output grid にすると HDF5 record size と memory が大きい。
   - `drift import-mpiemses` または `drift init` で dust output grid を別設定できるようにする。
6. OhHelp 空間分割後の charging input local read 化。対応済み。
   - field は metadata-only read + HDF5 hyperslab local read に移行済み。
   - charging LUT は HDF5 row-block local read に移行済み。
   - runtime 本線の secondary field/charging refresh は OhHelp broadcast 経路に移行済み。
   - 残る最適化は flat arrays の scratch pack/unpack を減らし、`oh3_bcast_field` に直結する layout へ寄せること。

## 次に直す順

1. `inspect-prepare` を強化し、未完了 external job、欠損 product、次の推奨 command を表示する。
2. `make mpi-build` / `make mpi-test-*` または skill 用 command を追加し、MPI runtime の
   build/test の混乱を減らす。
3. `[output] grid_shape` / `output_spacing` を workflow の help/docs に前面化し、
   dust output grid を EMSES field grid から明示的に切り離す。
4. charging input の primary row-block read を batched hyperslab 化し、OhHelp broadcast refresh の scratch pack/unpack を減らす。
5. `scaffold` と `prepare` の help と docs を整理し、通常使う入口を一つに寄せる。
