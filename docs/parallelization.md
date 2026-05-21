# 並列化方針

DRIFT の本線は、MPI による空間領域分割と OpenMP による rank 内粒子並列です。
現状は MPI rank ごとに macro-particle の launch range を分ける暫定実装ですが、
大規模計算では grid accumulation、field lookup、surface collision、HDF5 output を
rank-local に抑えるため、MPIEMSES3D と同じく OhHelp を使った領域分割へ移行します。

## 現状

- OpenMP:
  - `drift_simulation_particles` の active particle loop を並列化する。
  - flux / accumulation / diagnostics は thread-local buffer に蓄積し、loop 後に merge する。
  - shared accumulator へ直接書く helper には atomic fallback を残すが、通常 runner 経路では
    thread-local merge を使う。
- MPI:
  - `drift_parallel_runtime` が MPI runtime startup、rank/world size 検出、rank 別 output directory を扱う。
  - `mpi_particle_split = true` では launch table と macro-particle count を rank で分割する。
  - `parallel.decomposition = "spatial_ohhelp"` では launch table を spatial owner rank へ compact し、
    field grid、charging LUT、flux accumulator を rank-local slab + ghost へ slice する。
  - step 後の active 粒子は OhHelp 互換の grid 座標/owner 判定を通し、DRIFT full payload を
    `MPI_Alltoallv` で交換する。これは static owner 分割の経路であり、OhHelp の
    primary/secondary load balance はまだ有効化しない。
  - shared MPI-HDF5 は粒子 trajectory hyperslab と final aggregate に対応している。
    spatial mode の streaming `/records` も rank-local slab を shared file の global
    grid hyperslab へ集約して逐次 flush する。spatial mode の final aggregate はまだ
    rank-local HDF5 へ fallback する。

この暫定方式は実装が単純ですが、grid product の memory が rank 数に比例して増えます。
2000 core 規模では粒子計算より、full grid の複製と allreduce/final gather が先に律速します。

## OhHelp 移行の対象

MPIEMSES3D では `ohhelp-for-fpm` を `fpm.toml` に直接依存として追加し、
`src/mpi/ohhelp/m_ohhelp.F90` で `ohhelp3` を re-export しています。初期化は
`oh3_init` に subdomain range、neighbor map、field type、particle buffer を渡し、
実行中は次の API を使います。

- `oh3_map_particle_to_subdomain`: 位置から所有 subdomain を得る。
- `oh2_inject_particle`: 新規粒子を owner rank へ登録する。
- `oh3_transbound`: rank 間を越えた粒子移動と load balance。
- `oh3_reduce_field`, `oh3_allreduce_field`, `oh3_exchange_borders`, `oh3_bcast_field`:
  ghost cell と rank 境界の field / accumulation 同期。

重要な前提として、OhHelp は rank ごとに primary subdomain と、必要に応じて
secondary subdomain を持ちます。`sdid(1)` が primary、`sdid(2) >= 0` のとき
secondary が有効です。secondary は「粒子だけを受け取る buffer」ではなく、
支援先 subdomain の field lookup、charging lookup、grid accumulation、境界交換を
同じ rank で行う実行領域です。そのため DRIFT で native `oh3_transbound` を本線に
するには、MPIEMSES3D の `fields%eb(..., ps)` と同様に、少なくとも次の product を
`ps=1:2` で保持する必要があります。

- `field_grid(ps)`: `Ex/Ey/Ez` と component offset 付き ghost。実装上は
  `field_grid(1:2)` のように primary/secondary それぞれが別の grid state を持つ。
- `charging_table(ps)`: `psi_eq/tau_Q` の同じ subdomain slice。
- `flux(ps)`: density、flux、generated/impact accumulation。secondary の蓄積は
  output 前に primary owner へ reduce する。
- `finbound/collision cache(ps)`: local slab と近傍 ghost に対応する query state。

この 2-region 化なしに particle buffer だけを `oh3_transbound` へ渡すと、粒子は
secondary subdomain へ分散できても、その後の力評価と蓄積が old primary slab を
参照してしまうため不正です。

DRIFT でそのまま使うには、次を rank-local 化する必要があります。

- `t_FieldGrid`: `Ex/Ey/Ez/phi` の local slab と ghost。component offset 付き補間は local index へ変換する。
- `t_ChargingLUT`: `psi_eq/tau_Q` の local slab と ghost。field grid と同じ ownership にする。
- `t_FluxAccumulator`: density、flux、generated/impact accumulation を local grid にする。
- `t_FinboundGeometry`: global primitive は持てるが、collision query は local slab と近傍 ghost に限定できる形にする。
- `t_LaunchTable`: release source 位置を owner subdomain へ inject し、rank striding ではなく spatial ownership で分配する。
- HDF5 output: `/records` と final grid を local hyperslab で逐次 flush する。

## 実装順

1. OhHelp build boundary を追加する。
   - `fpm.toml` に `ohhelpf` を固定 revision で追加する。
   - `src/mpi/ohhelp/` に薄い wrapper module を置く。
   - この段階では既存 particle split の挙動は変えず、OpenMP test と MPI runtime build を壊さないことを確認する。
2. 静的空間分割 state を DRIFT 側に導入する。
   - config に `[parallel].decomposition = "spatial"` と `[parallel].nodes = [nx, ny, nz]` を追加する。
   - `nodes` 積が MPI communicator size と一致しない場合は起動時に停止する。
   - まず load balancing なしで、global grid から local bounds と ghost bounds を決める。
3. Grid product を local allocation に変える。
   - field / charging / flux accumulator を local slab へ読み込む。
   - particle 位置は SI 座標のまま保持し、lookup 時だけ local fractional coordinate に変換する。
   - output は local hyperslab write + flush を本線にする。
4. 粒子 ownership と migration を入れる。
   - release source は `oh3_map_particle_to_subdomain` で owner rank を決め、owner だけが粒子を生成する。
   - step 後に subdomain 外へ出た粒子を migration buffer へ移し、OhHelp-compatible owner へ送る。
   - OpenMP は rank 内の active particle loop に限定する。
5. primary/secondary 実行領域を導入する。
   - OhHelp `sdid(1:2)`, `pbase(1:3)`, `totalp(:,1:2)` を DRIFT state に保持する。
   - active particle loop は `pbase(2)` までを `ps=1`、`pbase(2)+1:pbase(3)` を
     `ps=2` として、別々の field/charging/flux slice で進める。
   - `oh3_transbound` 後に secondary が有効化された場合は、その subdomain の
     field/charging/collision state を HDF5 hyperslab reload か OhHelp field broadcast で用意する。
   - secondary の flux/accumulation は出力前に primary owner へ reduce する。
6. Dynamic load balancing を有効化する。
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

- `fpm.toml` は vendored `lib/ohhelpf` を直接依存に持つ。
- `src/mpi/ohhelp/drift_ohhelp.F90` は OhHelp 型と定数を DRIFT-local boundary として公開する。
  OhHelp communicator 上の real-array broadcast/reduce/allreduce wrapper もここに閉じ込める。
- `src/mpi/ohhelp/drift_ohhelp_spatial.f90` は DRIFT 粒子を OhHelp の grid coordinate と
  `oh_particle%nid` へ写像し、spatial owner 判定の実経路から使う。DRIFT full payload は
  vendored `oh_particle` に直接保持する。DRIFT active particles と native `pbuf/pbase` の
  compact/restore もここで行う。
- `src/mpi/ohhelp/drift_ohhelp_regions.f90` は OhHelp の `sdid(1:2)` と
  `sdoms(:, :, sdid(ps)+1)` から primary/secondary の DRIFT `t_SpatialDecomposition` を作り、
  field/charging/flux を 2 region に slice し、finbound collision geometry を region-local
  cache として複製する。OhHelp `pbase(1:3)` から primary/secondary の particle range も
  作る。`sdid/sdoms` 変更後の region state refresh と、region-local flux の owner/global
  buffer への scatter-add、OhHelp broadcast/reduce を使う region grid/flux 同期もここに閉じ込める。
- `src/mpi/domain/drift_domain_decomposition.f90` は静的 Cartesian process grid から
  rank-local cell range、ghost range、cell owner rank を計算する。OhHelp の 0-based
  half-open subdomain range を受け取るための bounds-based initializer も持つ。
- `parallel.decomposition = "particle_split"` が現行本線で、
  `"spatial_ohhelp"` は設定として読み込む。`parallel.nodes` の product は spatial mode で
  MPI world size と一致している必要がある。

接続済みの部分は release source の spatial compact、rank-local field/charging/accumulation
allocation、step 後の static owner particle migration、rank-local final HDF5 output fallback、
shared MPI-HDF5 での spatial `/records` hyperslab 集約です。未接続の大きな部分は
OhHelp `oh3_init`/`oh3_transbound` と、それによる `pbuf/pbase` restore、region state refresh、
secondary accumulation reduce/broadcast helper を runner step に接続することです。

## 近い上限見積もり

rank-local grid 化前の full-copy 方式では、grid memory と final allreduce が rank 数に比例して重くなります。
prepare と本体実行を EMSES simulation の数倍程度へ収めるには、次を先に満たす必要があります。

- dense surface mesh 依存を release / accumulation / collision から外す。
- particle trajectory は既定で出さず、grid record を逐次 flush する。
- grid record は `output_shape` などで粗視化できるようにする。
- steady source は `macro_particles_per_step` と `active_particle_limit` で上限を持たせる。
- 本体実行では空間分割後に local grid output を直接 HDF5 hyperslab へ書く。
