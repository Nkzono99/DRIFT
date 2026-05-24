# 並列化方針

DRIFT の本線は、MPI による OhHelp 空間領域分割と OpenMP による rank 内粒子並列です。
MPI では MPIEMSES3D と同じ OhHelp を使い、rank ごとに primary / secondary subdomain を
持つ負荷分散経路を使います。

## 現状

- OpenMP:
  - `drift_simulation_particles` の active particle loop を並列化する。
  - flux / accumulation / diagnostics は thread-local buffer に蓄積し、loop 後に merge する。
  - shared accumulator へ直接書く helper には atomic fallback を残すが、通常 runner 経路では
    thread-local merge を使う。
- MPI:
  - `drift_parallel_runtime` が MPI runtime startup、rank/world size 検出、rank 別 output directory を扱う。
  - release sampler の source face rate を spatial owner rank だけに絞り、
    field grid、charging LUT、flux accumulator を primary / secondary の 2 region state へ slice する。
  - step 前後の active 粒子は OhHelp native `pbuf/pbase` と同期し、`ohhelp_transbound` で
    rank 間移動と primary/secondary load balance を行う。
  - active particle loop は `pbase(2)` までを primary、`pbase(2)+1:pbase(3)` を
    secondary として、それぞれの region-local field / charging / collision / flux を使う。
  - secondary の flux / accumulation は output 前に primary owner へ reduce する。
  - shared MPI-HDF5 は spatial mode の streaming `/records` を rank-local slab から shared file の global
    grid hyperslab へ集約して逐次 flush する。spatial mode の final aggregate も shared
    MPI-HDF5 file へ集約する。

field input は MPI/spatial 実行時に `/grid/x,y,z` と component offset だけを metadata として読み、
primary region の `Ex/Ey/Ez` は HDF5 hyperslab で読みます。OhHelp secondary region は
runtime 本線では filesystem から再読込せず、owner primary から `ohhelp_bcast_field` で更新します。
charging LUT も primary だけ必要 node row block を HDF5 から読み、secondary の `psi_eq/tau_Q` は
同じ broadcast refresh で満たすため、global product を rank 数分複製しません。

OhHelp の `oh_particle` には DRIFT の粒子 payload を持たせていますが、`x/y/z` と `vx/vy/vz` は
OhHelp の grid-normalized coordinate/step velocity です。OhHelp 経路では active loop の主記憶を
`pbuf/pbase` に寄せ、SI 単位の `t_DustParticle` view は入出力や非 OhHelp 経路との境界でだけ
materialize します。この変換は `drift_internal_units` の grid/step unit 係数を使い、
`drift_ohhelp_particle_codec` に閉じ込めています。

## OhHelp 移行の対象

DRIFT では `ohhelp2` を `fpm.toml` に直接依存として追加し、
`src/mpi/ohhelp/drift_ohhelp.F90` で `ohhelp_v2` context API を DRIFT-local wrapper に閉じ込めています。
初期化は `ohhelp_initialize_context` で subdomain range、neighbor map、field type、particle buffer を
context に bind し、実行中は次の wrapper を使います。

- `ohhelp_owner_rank_for_coordinate`: 位置から所有 subdomain を得る DRIFT 側 mapper。
- `ohhelp_inject_particle`: 新規粒子を owner rank へ登録する。
- `ohhelp_transbound`: rank 間を越えた粒子移動と load balance。
- `ohhelp_bcast_field`, `ohhelp_broadcast_real`, `ohhelp_reduce_real_sum`:
  secondary region の field / charging refresh と accumulation 同期。

重要な前提として、OhHelp は rank ごとに primary subdomain と、必要に応じて
secondary subdomain を持ちます。`sdid(1)` が primary、`sdid(2) >= 0` のとき
secondary が有効です。secondary は「粒子だけを受け取る buffer」ではなく、
支援先 subdomain の field lookup、charging lookup、grid accumulation、境界交換を
同じ rank で行う実行領域です。そのため DRIFT で `ohhelp_transbound` を本線に
するには、MPIEMSES3D の `fields%eb(..., ps)` と同様に、少なくとも次の product を
`ps=1:2` で保持する必要があります。

- `field_grid(ps)`: `Ex/Ey/Ez` と component offset 付き ghost。実装上は
  `field_grid(1:2)` のように primary/secondary それぞれが別の grid state を持つ。
- `charging_table(ps)`: `psi_eq/tau_Q` の同じ subdomain slice。
- `flux(ps)`: density、flux、generated/impact accumulation。secondary の蓄積は
  output 前に primary owner へ reduce する。
- `finbound/collision cache(ps)`: local slab と近傍 ghost に対応する query state。

この 2-region 化なしに particle buffer だけを `ohhelp_transbound` へ渡すと、粒子は
secondary subdomain へ分散できても、その後の力評価と蓄積が old primary slab を
参照してしまうため不正です。

DRIFT ではこの構造を `t_OhhelpRegionSet` に実装しています。field grid と charging LUT は必要領域だけの
HDF5 local read に移し、`ohhelp_transbound` 後に secondary が必要になった場合は OhHelp broadcast 経路で
primary から secondary buffer を更新します。

方針は次の通りです。

- 初期 primary region は HDF5 hyperslab read で rank-local に読む。実装済み。
- `ohhelp_transbound` 後に secondary が必要になった場合は、owner primary から helper secondary へ
  field/charging product を配る。現状は region state が `fsizes` lower-bound 付きの persistent
  dense buffer を持ち、OhHelp field descriptor と `ohhelp_bcast_field` で配る。
- `field_grid` の `Ex/Ey/Ez` と `charging_table` の `psi_eq/tau_q` は OhHelp field type として
  登録済み。`finbound` primitive は小さければ global metadata のまま持ち、
  collision cache だけ region-local に作る。
- HDF5 hyperslab reload は initial primary load、restart/fallback、OhHelp field registration が未対応の product 用に残す。

この方針を採る理由は、secondary は「owner primary の subdomain を一時的に支援する実行領域」なので、
共有 filesystem から各 helper rank が読み直すより、OhHelp communicator 上で owner primary から
secondary へ渡す方が負荷分散アルゴリズムと整合するためです。field snapshot は時間不変なので、
頻繁な field solve は不要ですが、secondary が変わるたびに必要 slice を用意する経路は必要です。

rank-local 化の対象は次です。

- `t_FieldGrid`: `Ex/Ey/Ez/phi` の local slab と ghost。component offset 付き補間は local index へ変換する。
- `t_ChargingLUT`: `psi_eq/tau_Q` の local slab と ghost。field grid と同じ ownership にする。
- `t_FluxAccumulator`: density、flux、generated/impact accumulation を local grid にする。
- `t_FinboundGeometry`: global primitive は持てるが、collision query は local slab と近傍 ghost に限定できる形にする。
- `t_LaunchTable`: `release_kernels.h5` の source/size rate CDF と representative assignment CDF を保持する。
  MPI では source face rate を owner subdomain に限定し、rank striding ではなく spatial ownership で分配する。
- HDF5 output: `/records` と final grid を local hyperslab で逐次 flush / aggregate する。

## 実装順と現状

1. OhHelp build boundary を追加する。実装済み。
   - `fpm.toml` に `ohhelp2` を固定 revision で追加する。
   - `src/mpi/ohhelp/` に薄い wrapper module を置く。
   - この段階では OpenMP test と MPI runtime build を壊さないことを確認する。
2. 静的空間分割 state を DRIFT 側に導入する。実装済み。
   - config に `[parallel].nodes = [nx, ny, nz]` を追加する。
   - `nodes` 積が MPI communicator size と一致しない場合は起動時に停止する。
   - まず load balancing なしで、global grid から local bounds と ghost bounds を決める。
3. Grid product を local allocation に変える。実装済み、layout 最適化は継続。
   - field は metadata-only global read + HDF5 hyperslab local read に移行済み。
   - charging は HDF5 row-block local read に移行済み。
   - flux accumulator は local slab を使う。
   - particle 位置は SI 座標のまま保持し、lookup 時だけ local fractional coordinate に変換する。
   - output は local hyperslab write + flush を本線にする。
   - runtime 本線の secondary field/charging refresh は OhHelp communicator broadcast へ移行済み。
4. 粒子 ownership と migration を入れる。実装済み。
   - release source は DRIFT 側 owner mapper で owner rank を決め、owner だけが粒子を生成する。
   - step 後に subdomain 外へ出た粒子を migration buffer へ移し、OhHelp-compatible owner へ送る。
   - OpenMP は rank 内の active particle loop に限定する。
5. primary/secondary 実行領域を導入する。実装済み。
   - OhHelp `sdid(1:2)`, `pbase(1:3)`, `totalp(:,1:2)` を DRIFT state に保持する。
   - active particle loop は `pbase(2)` までを `ps=1`、`pbase(2)+1:pbase(3)` を
     `ps=2` として、別々の field/charging/flux slice で進める。
   - `ohhelp_transbound` 後に secondary が有効化された場合は、その subdomain の
     field/charging/collision state を region-local に再構築する。
   - secondary の flux/accumulation は出力前に primary owner へ reduce する。
6. Dynamic load balancing を有効化する。実装済み、production scale validation は継続。
   - 粒子数 histogram と local work estimate を OhHelp に渡す。
   - subdomain 変更後に primary/secondary の local grid bounds、collision geometry cache、
     output hyperslab を更新する。

## 設計上の注意

- DRIFT は field solve をしない forward simulator なので、MPIEMSES3D の field solver 全体は不要です。
  ただし accumulation grid と charging lookup には ghost exchange が必要です。
- surface mesh を密に持つ設計へ戻さず、collision は finbound、蓄積は grid CIC を本線にします。
- release kernel は coarse / representative source を使い、dense surface face 数を particle source 数へ
  直接伝播させません。
- OpenMP 領域内で Intel Fortran が contained subroutine を outline すると不安定になる例が
  MPIEMSES3D にあります。DRIFT でも大規模 OpenMP 経路で問題が出る場合は、
  particle loop helper を module procedure へ移します。

## 実装済みの入口

- `fpm.toml` は GitHub dependency の `ohhelp2` を直接依存に持つ。
- `src/mpi/ohhelp/drift_ohhelp.F90` は `ohhelp_v2` と DRIFT-owned particle payload を
  DRIFT-local boundary として公開する。
  OhHelp communicator 上の flux reduce wrapper もここに閉じ込める。
- `src/mpi/ohhelp/drift_ohhelp_particle_codec.f90` は DRIFT 粒子と OhHelp `oh_particle` の
  payload 変換を担当する。`oh_particle%x/y/z/vx/vy/vz` は OhHelp 用の grid-normalized state、
  DRIFT 側の `t_DustParticle%position/velocity` は SI state として扱う。座標と速度の換算は
  `src/core/utils/drift_internal_units.f90` の grid/step unit API を通す。
- `src/mpi/ohhelp/drift_ohhelp_spatial.f90` は DRIFT active particles と native `pbuf/pbase` の
  compact/restore、spatial owner adapter を担当する。DRIFT full payload は vendored
  `oh_particle` に直接保持する。
- `src/mpi/ohhelp/drift_ohhelp_regions.f90` は OhHelp の `sdid(1:2)` と
  `sdoms(:, :, sdid(ps)+1)` から primary/secondary の DRIFT `t_SpatialDecomposition` を作り、
  field/charging/flux を 2 region に slice し、finbound collision geometry を region-local
  cache として複製する。OhHelp `pbase(1:3)` から primary/secondary の particle range も
  作る。`sdid/sdoms` 変更後の region state refresh と、region-local flux の owner/global
  buffer への scatter-add、OhHelp reduce を使う region flux 同期もここに閉じ込める。
- `src/mpi/domain/drift_domain_decomposition.f90` は静的 Cartesian process grid から
  rank-local cell range、ghost range、cell owner rank を計算する。OhHelp の 0-based
  half-open subdomain range を受け取るための bounds-based initializer も持つ。
- MPI decomposition は OhHelp spatial domain decomposition に一本化しています。
  `parallel.nodes` の product は MPI world size と一致している必要があります。

接続済みの部分は release source の spatial compact、primary/secondary region state、
OhHelp context wrapper `ohhelp_initialize_context` / `ohhelp_transbound`、`pbuf/pbase` 上の active particle advance、
field HDF5 hyperslab load、charging row-block load、secondary field/charging `ohhelp_bcast_field`
refresh、secondary flux reduce、shared MPI-HDF5 での spatial `/records` と final output hyperslab
集約です。

OhHelp 実行では、source injection、advance、transbound の active storage は native `pbuf/pbase` です。
`t_DustParticle(:)` は diagnostics/output の SI view として必要な境界でだけ
一時的に復元します。source injection は一時的な `t_DustParticle` view で launch table を sample し、
その場で `oh_particle` へ変換して `ohhelp_inject_particle` に渡します。注入前には DRIFT 側で更新した
`pbase/totalp/nphgram` を OhHelp C runtime の `totalParts` に同期し、注入後の
`ohhelp_transbound` は source owner rank だけでなく全 rank が同じ step で collective に呼びます。
`advance_ohhelp_particle_buffer` は
`drift_ohhelp_particle_advance` を通して `pbuf` の active 粒子を更新し、SI の `t_DustParticle`
view は粒子 1 個の物理 kernel 境界だけで作ります。stuck/escaped になった粒子は grid / boundary
accumulator へ蓄積したうえで `pbuf(:)%nid = -1` とし、次の `ohhelp_transbound` で OhHelp 側に
粒子 buffer を整理させます。inactive particle を `particles(:)` に蓄積し続ける経路は持ちません。

configured runner は MPI/OhHelp 実行に一本化しています。source injection、advance、
transbound の active storage は native OhHelp の `pbuf/pbase` で、`pbuf/maxlocalp`
は初期化時に固定されます。通信 buffer 容量は動的拡張せず、OhHelp の
global particle limit の予測 + margin から初期 `maxlocalp` を決めます。
それでも超過した場合は明示停止します。
rank-local `drift_diagnostics.txt` には `ohhelp_maxlocalp`, final `pbase/sdid`,
primary/secondary/total の peak particle count, peak capacity fraction, refresh count、
OhHelp region weight、advance region 別の粒子数/経過時間、runner phase 別の runtime seconds を
出し、短い 2-rank 回帰でも rank 間移動と secondary particle range を確認します。
region 別 advance 時間は MPI runtime 初期化後は `MPI_Wtime`、それ以外は `system_clock`
で測ります。粒子あたりの region cost は MPI rank 間で集約し、平均 1.0 に正規化したうえで
exponential moving average で平滑化して OhHelp の region weights に戻します。

field/charging secondary refresh は filesystem reload ではなく OhHelp broadcast 経路へ移しています。
`ohhelp_initialize_context` では `Ex/Ey/Ez` と `psi_eq/tau_q` 用の field descriptors を登録済みです。OhHelp 実行時の
region input は `fsizes` lower-bound 付き dense buffer を保持し、lookup もこの storage を直接使います。
既存の flat arrays は non-OhHelp 経路と HDF5/slice helper 境界に残しています。

`scripts/compare-ohhelp-performance.sh` は旧/新 revision を別 worktree に展開し、同じ MPI test target を
`tssrun` + `mpiexec` で複数回実行して wall seconds の summary TSV を残します。既定では 1 回 warmup してから
3 回計測するため、初回 compile やキャッシュ効果を比較から外しやすくしています。

`scripts/benchmark-mpi-scaling.sh` は生成した canonical HDF5 case を使い、同じ
`drift-sim` 実行を既定で 1/2/4/8/16 ranks まで走らせて `summary.tsv` を残します。既定は
単一 release source の固定問題サイズ strong-scaling smoke です。集計では外側の
`tssrun` wall time と runner 内部の `runtime_total_seconds` の両方について、最小 rank
ケース比の高速化率を出します。`DRIFT_SCALING_SOURCE_COUNT` で release source を分散した
case も生成できます。粒子が rank 間で大きく偏る profile では `[parallel] ohhelp_maxfrac` /
`DRIFT_SCALING_OHHELP_MAXFRAC` で load-balance threshold を調整し、`[parallel] ohhelp_capacity_percent` /
`DRIFT_SCALING_OHHELP_CAPACITY_PERCENT` と、必要なら `[parallel] ohhelp_min_local_particles` /
`DRIFT_SCALING_OHHELP_MIN_LOCAL` を大きめにして、source injection 直後から transbound までの
一時容量を確保します。

## 近い上限見積もり

charging input は local read 化済みで、primary read も z-slice ごとの batched row-block hyperslab
selection に寄せています。secondary reload は OhHelp broadcast 化済みです。
2026-05-22 時点で、4.2 GB の実 import `field_snapshot.h5` を 4 MPI ranks で読み、
`[output] grid_shape = [8, 4, 8]` の coarse shared HDF5 output を書く smoke は
wall 10 s、最大 RSS 約 1.7 GB で通っています。2-rank の移動粒子回帰では
`ohhelp_transbound` 後の secondary particle range と shared `/particles` final output まで確認しています。
`test_mpi_spatial_large_runner` は 4 MPI ranks、`32x16x8` grid、11000 active macro-particles、
shared `/records` と final `/particles` を確認する larger smoke です。
次の検証は長時間粒子実行での load-balance profile と `maxlocalp` margin の確認です。
prepare と本体実行を EMSES simulation の数倍程度へ収めるには、次を先に満たす必要があります。

- dense surface mesh 依存を release / accumulation / collision から外す。
- 個別粒子 trajectory は出さず、grid record を逐次 flush する。
- grid record は `[output] grid_shape` などで粗視化できるようにする。
- steady source は `macro_particles_per_step` と source step 範囲で上限を持たせる。
- 本体実行では空間分割後に local grid output を直接 HDF5 hyperslab へ書く。
