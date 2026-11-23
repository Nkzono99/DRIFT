module drift_ohhelp_regions
  use drift_domain_decomposition, only: initialize_spatial_decomposition, initialize_spatial_decomposition_from_bounds, &
    t_SpatialDecomposition
  use drift_finbound_collision, only: copy_finbound_geometry, destroy_finbound_geometry, t_FinboundCollisionGeometry
  use drift_flux_accumulator_ops, only: add_flux_storage, copy_flux_storage, reduce_flux_storage, zero_flux_storage
  use drift_hdf5_io, only: read_charging_lut_table_hdf5_spatial, read_field_snapshot_hdf5_spatial
  use drift_kinds, only: dp
  use drift_ohhelp, only: ohhelp_bcast_field, ohhelp_broadcast_real, ohhelp_reduce_real_sum
  use drift_ohhelp_constants, only: OHHELP_PRIMARY, OHHELP_REGION_COUNT, OHHELP_SECONDARY
  use drift_ohhelp_runtime, only: OHHELP_FIELD_CHARGING, OHHELP_FIELD_ELECTRIC
  use drift_simulation_accumulators, only: configure_flux_equilibrium_charge, destroy_flux_accumulator
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator
  use drift_spatial_grid_slices, only: slice_charging_table_spatial, slice_field_grid_spatial, &
    slice_flux_accumulator_spatial
  implicit none
  private

  type :: t_OhhelpRegionSet
    ! Slot 1 is this rank's primary subdomain; slot 2 is the secondary
    ! subdomain this rank may help when OhHelp balances particle load.
    logical :: active(OHHELP_REGION_COUNT) = [.false., .false.]
    integer :: sdid(OHHELP_REGION_COUNT) = [-1, -1]
    type(t_SpatialDecomposition) :: decomp(OHHELP_REGION_COUNT)
    type(t_FieldGrid) :: field_grid(OHHELP_REGION_COUNT)
    type(t_ChargingTable) :: charging_table(OHHELP_REGION_COUNT)
    type(t_FluxAccumulator) :: flux(OHHELP_REGION_COUNT)
    type(t_FinboundCollisionGeometry) :: finbound_geometry(OHHELP_REGION_COUNT)
    real(dp) :: escape_boundary_count(6, OHHELP_REGION_COUNT) = 0.0_dp
    real(dp) :: escape_boundary_charge(6, OHHELP_REGION_COUNT) = 0.0_dp
    real(dp) :: impact_boundary_count(6, OHHELP_REGION_COUNT) = 0.0_dp
    real(dp) :: impact_boundary_charge(6, OHHELP_REGION_COUNT) = 0.0_dp
    real(dp) :: impact_boundary_volume(6, OHHELP_REGION_COUNT) = 0.0_dp
    real(dp) :: total_escape_weight(OHHELP_REGION_COUNT) = 0.0_dp
    real(dp) :: total_impact_weight(OHHELP_REGION_COUNT) = 0.0_dp
  end type t_OhhelpRegionSet

  public :: t_OhhelpRegionSet
  public :: configure_ohhelp_region_particle_ranges
  public :: copy_ohhelp_primary_flux_to_local
  public :: copy_ohhelp_primary_diagnostics_to_local
  public :: refresh_ohhelp_region_inputs
  public :: merge_ohhelp_region_diagnostics
  public :: reduce_ohhelp_region_flux

contains

  subroutine configure_ohhelp_region_decompositions(regions, global_shape, nodes, sdid, sdoms, ghost_width)
    type(t_OhhelpRegionSet), intent(inout) :: regions
    integer, intent(in) :: global_shape(3)
    integer, intent(in) :: nodes(3)
    integer, intent(in) :: sdid(2)
    integer, intent(in) :: sdoms(:, :, :)
    integer, intent(in), optional :: ghost_width
    integer :: ps
    integer :: subdomain_id
    integer :: lower(3)
    integer :: upper(3)

    if (size(sdoms, 1) < 2 .or. size(sdoms, 2) < 3) error stop "OhHelp sdoms must have shape (2,3,nnode)"
    regions%active = .false.
    regions%sdid = sdid

    do ps = 1, OHHELP_REGION_COUNT
      subdomain_id = sdid(ps)
      if (subdomain_id < 0) cycle
      if (subdomain_id + 1 > size(sdoms, 3)) error stop "OhHelp sdid outside sdoms"
      lower = sdoms(1, 1:3, subdomain_id + 1) + 1
      upper = sdoms(2, 1:3, subdomain_id + 1)
      call initialize_spatial_decomposition_from_bounds( &
        global_shape, nodes, subdomain_id, lower, upper, regions%decomp(ps), ghost_width=ghost_width &
      )
      regions%active(ps) = .true.
    end do
  end subroutine configure_ohhelp_region_decompositions

  subroutine configure_ohhelp_region_particle_ranges(regions, pbase, region_active, region_first, region_last)
    type(t_OhhelpRegionSet), intent(in) :: regions
    integer, intent(in) :: pbase(3)
    logical, intent(out) :: region_active(OHHELP_REGION_COUNT)
    integer, intent(out) :: region_first(OHHELP_REGION_COUNT)
    integer, intent(out) :: region_last(OHHELP_REGION_COUNT)

    region_active = regions%active
    region_first = 1
    region_last = 0

    if (pbase(2) > 0) then
      region_first(OHHELP_PRIMARY) = 1
      region_last(OHHELP_PRIMARY) = pbase(2)
    else if (.not. regions%active(OHHELP_SECONDARY) .and. pbase(3) > 0) then
      region_first(OHHELP_PRIMARY) = 1
      region_last(OHHELP_PRIMARY) = pbase(3)
    else
      region_active(OHHELP_PRIMARY) = .false.
    end if

    if (regions%active(OHHELP_SECONDARY) .and. pbase(3) > pbase(2)) then
      region_first(OHHELP_SECONDARY) = pbase(2) + 1
      region_last(OHHELP_SECONDARY) = pbase(3)
    else
      region_active(OHHELP_SECONDARY) = .false.
    end if
  end subroutine configure_ohhelp_region_particle_ranges

  subroutine refresh_ohhelp_region_inputs( &
    regions, global_shape, nodes, sdid, sdoms, field_grid, charging_table, flux, finbound_geometry, ghost_width, &
    include_ghost, field_snapshot_path, charging_lut_path, release_kernel_path, broadcast_secondary, ohhelp_fsizes, &
    ohhelp_nspec, charging_mode &
  )
    type(t_OhhelpRegionSet), intent(inout) :: regions
    integer, intent(in) :: global_shape(3)
    integer, intent(in) :: nodes(3)
    integer, intent(in) :: sdid(2)
    integer, intent(in) :: sdoms(:, :, :)
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_ChargingTable), intent(in) :: charging_table
    type(t_FluxAccumulator), intent(in) :: flux
    type(t_FinboundCollisionGeometry), intent(in), optional :: finbound_geometry
    integer, intent(in), optional :: ghost_width
    logical, intent(in), optional :: include_ghost
    character(len=*), intent(in), optional :: field_snapshot_path
    character(len=*), intent(in), optional :: charging_lut_path
    character(len=*), intent(in), optional :: release_kernel_path
    logical, intent(in), optional :: broadcast_secondary
    integer, intent(in), optional :: ohhelp_fsizes(:, :, :)
    integer, intent(in), optional :: ohhelp_nspec
    character(len=*), intent(in), optional :: charging_mode
    logical :: use_broadcast
    integer :: ps

    use_broadcast = .false.
    if (present(broadcast_secondary)) use_broadcast = broadcast_secondary
    do ps = 1, OHHELP_REGION_COUNT
      call clear_region_inputs(regions, ps)
    end do
    call configure_ohhelp_region_decompositions(regions, global_shape, nodes, sdid, sdoms, ghost_width=ghost_width)
    call slice_ohhelp_region_inputs( &
      regions, nodes, sdid, field_grid, charging_table, flux, finbound_geometry, include_ghost=include_ghost, &
      field_snapshot_path=field_snapshot_path, charging_lut_path=charging_lut_path, &
      release_kernel_path=release_kernel_path, broadcast_secondary=use_broadcast, ohhelp_fsizes=ohhelp_fsizes, &
      ohhelp_nspec=ohhelp_nspec, charging_mode=charging_mode &
    )
  end subroutine refresh_ohhelp_region_inputs

  subroutine slice_ohhelp_region_inputs( &
    regions, nodes, sdid, field_grid, charging_table, flux, finbound_geometry, include_ghost, field_snapshot_path, &
    charging_lut_path, release_kernel_path, broadcast_secondary, ohhelp_fsizes, ohhelp_nspec, charging_mode &
  )
    type(t_OhhelpRegionSet), intent(inout) :: regions
    integer, intent(in) :: nodes(3)
    integer, intent(in) :: sdid(2)
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_ChargingTable), intent(in) :: charging_table
    type(t_FluxAccumulator), intent(in) :: flux
    type(t_FinboundCollisionGeometry), intent(in), optional :: finbound_geometry
    logical, intent(in), optional :: include_ghost
    character(len=*), intent(in), optional :: field_snapshot_path
    character(len=*), intent(in), optional :: charging_lut_path
    character(len=*), intent(in), optional :: release_kernel_path
    logical, intent(in), optional :: broadcast_secondary
    integer, intent(in), optional :: ohhelp_fsizes(:, :, :)
    integer, intent(in), optional :: ohhelp_nspec
    character(len=*), intent(in), optional :: charging_mode
    logical :: with_ghost
    logical :: use_broadcast
    integer :: ps

    with_ghost = .true.
    if (present(include_ghost)) with_ghost = include_ghost
    use_broadcast = .false.
    if (present(broadcast_secondary)) use_broadcast = broadcast_secondary

    do ps = 1, OHHELP_REGION_COUNT
      if (.not. regions%active(ps)) cycle
      call load_ohhelp_region_field_input( &
        ps, regions, field_grid, with_ghost, use_broadcast, field_snapshot_path, ohhelp_fsizes &
      )
      call load_ohhelp_region_charging_input( &
        ps, regions, field_grid, charging_table, with_ghost, use_broadcast, charging_lut_path, release_kernel_path, &
        ohhelp_fsizes, ohhelp_nspec, charging_mode &
      )
      if (flux%enabled) call load_ohhelp_region_flux_input(ps, regions, nodes, sdid(ps), flux)
      if (present(finbound_geometry)) call copy_finbound_geometry(finbound_geometry, regions%finbound_geometry(ps))
    end do
    if (use_broadcast) then
      call broadcast_ohhelp_region_field_input(regions, ohhelp_fsizes)
      call broadcast_ohhelp_region_charging_input(regions, ohhelp_fsizes, ohhelp_nspec)
    end if
  end subroutine slice_ohhelp_region_inputs

  subroutine load_ohhelp_region_field_input( &
    ps, regions, field_grid, with_ghost, use_broadcast, field_snapshot_path, ohhelp_fsizes &
  )
    integer, intent(in) :: ps
    type(t_OhhelpRegionSet), intent(inout) :: regions
    type(t_FieldGrid), intent(in) :: field_grid
    logical, intent(in) :: with_ghost
    logical, intent(in) :: use_broadcast
    character(len=*), intent(in), optional :: field_snapshot_path
    integer, intent(in), optional :: ohhelp_fsizes(:, :, :)

    if (.not. field_grid%enabled) return
    if (use_broadcast .and. ps == OHHELP_SECONDARY) then
      call allocate_field_grid_for_decomp( &
        field_grid, regions%decomp(ps), regions%field_grid(ps), include_ghost=with_ghost, &
        ohhelp_fsizes=ohhelp_fsizes &
      )
      return
    end if
    if (present(field_snapshot_path)) then
      if (len_trim(field_snapshot_path) > 0) then
        call read_field_snapshot_hdf5_spatial( &
          trim(field_snapshot_path), regions%decomp(ps), regions%field_grid(ps), include_ghost=with_ghost &
        )
        if (use_broadcast .and. present(ohhelp_fsizes)) then
          call promote_field_grid_to_ohhelp_storage( &
            regions%field_grid(ps), regions%decomp(ps), ohhelp_fsizes(:, :, OHHELP_FIELD_ELECTRIC) &
          )
        end if
        return
      end if
    end if
    call slice_field_grid_spatial(field_grid, regions%decomp(ps), regions%field_grid(ps), include_ghost=with_ghost)
    if (use_broadcast .and. present(ohhelp_fsizes)) then
      call promote_field_grid_to_ohhelp_storage( &
        regions%field_grid(ps), regions%decomp(ps), ohhelp_fsizes(:, :, OHHELP_FIELD_ELECTRIC) &
      )
    end if
  end subroutine load_ohhelp_region_field_input

  subroutine load_ohhelp_region_charging_input( &
    ps, regions, field_grid, charging_table, with_ghost, use_broadcast, charging_lut_path, release_kernel_path, &
    ohhelp_fsizes, ohhelp_nspec, charging_mode &
  )
    integer, intent(in) :: ps
    type(t_OhhelpRegionSet), intent(inout) :: regions
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_ChargingTable), intent(in) :: charging_table
    logical, intent(in) :: with_ghost
    logical, intent(in) :: use_broadcast
    character(len=*), intent(in), optional :: charging_lut_path
    character(len=*), intent(in), optional :: release_kernel_path
    integer, intent(in), optional :: ohhelp_fsizes(:, :, :)
    integer, intent(in), optional :: ohhelp_nspec
    character(len=*), intent(in), optional :: charging_mode
    integer :: nspec

    if (charging_table%enabled) then
      nspec = max(1, charging_table%nsize)
      if (present(ohhelp_nspec)) nspec = max(1, ohhelp_nspec)
      if (use_broadcast .and. ps == OHHELP_SECONDARY) then
        call allocate_charging_table_for_decomp( &
          charging_table, regions%decomp(ps), regions%charging_table(ps), include_ghost=with_ghost, &
          ohhelp_fsizes=ohhelp_fsizes, ohhelp_nspec=nspec &
        )
      else
        call slice_charging_table_spatial( &
          charging_table, regions%decomp(ps), regions%charging_table(ps), include_ghost=with_ghost &
        )
        if (use_broadcast .and. present(ohhelp_fsizes)) then
          call promote_charging_table_to_ohhelp_storage( &
            regions%charging_table(ps), regions%decomp(ps), ohhelp_fsizes(:, :, OHHELP_FIELD_CHARGING), nspec &
          )
        end if
      end if
    else if (present(charging_lut_path) .and. present(release_kernel_path)) then
      if (len_trim(charging_lut_path) <= 0 .or. len_trim(release_kernel_path) <= 0) return
      if (use_broadcast .and. ps == OHHELP_SECONDARY) then
        if (regions%charging_table(OHHELP_PRIMARY)%enabled) then
          nspec = max(1, regions%charging_table(OHHELP_PRIMARY)%nsize)
          if (present(ohhelp_nspec)) nspec = max(1, ohhelp_nspec)
          call allocate_charging_table_like_primary( &
            regions%charging_table(OHHELP_PRIMARY), field_grid, regions%decomp(ps), regions%charging_table(ps), &
            include_ghost=with_ghost, ohhelp_fsizes=ohhelp_fsizes, ohhelp_nspec=nspec &
          )
        end if
      else
        call read_charging_lut_table_hdf5_spatial( &
          trim(charging_lut_path), trim(release_kernel_path), field_grid, regions%decomp(ps), &
          regions%charging_table(ps), include_ghost=with_ghost, charging_mode=charging_mode &
        )
        if (use_broadcast .and. present(ohhelp_fsizes)) then
          nspec = max(1, regions%charging_table(ps)%nsize)
          if (present(ohhelp_nspec)) nspec = max(1, ohhelp_nspec)
          call promote_charging_table_to_ohhelp_storage( &
            regions%charging_table(ps), regions%decomp(ps), ohhelp_fsizes(:, :, OHHELP_FIELD_CHARGING), nspec &
          )
        end if
      end if
    end if
  end subroutine load_ohhelp_region_charging_input

  subroutine load_ohhelp_region_flux_input(ps, regions, nodes, subdomain_id, flux)
    integer, intent(in) :: ps
    type(t_OhhelpRegionSet), intent(inout) :: regions
    integer, intent(in) :: nodes(3)
    integer, intent(in) :: subdomain_id
    type(t_FluxAccumulator), intent(in) :: flux
    type(t_SpatialDecomposition) :: flux_decomp

    if (.not. flux%enabled) return
    if (subdomain_id < 0) return
    if (all(flux%grid_shape == regions%decomp(ps)%global_shape)) then
      call slice_flux_accumulator_spatial(flux, regions%decomp(ps), regions%flux(ps), include_ghost=.false.)
    else
      call initialize_spatial_decomposition(flux%grid_shape, nodes, subdomain_id, flux_decomp, ghost_width=0)
      call slice_flux_accumulator_spatial(flux, flux_decomp, regions%flux(ps), include_ghost=.false.)
    end if
    call configure_flux_equilibrium_charge(regions%flux(ps), charging_table=regions%charging_table(ps))
  end subroutine load_ohhelp_region_flux_input

  subroutine broadcast_ohhelp_region_field_input(regions, ohhelp_fsizes)
    type(t_OhhelpRegionSet), intent(inout) :: regions
    integer, intent(in), optional :: ohhelp_fsizes(:, :, :)
    real(dp), allocatable :: primary(:)
    real(dp), allocatable :: secondary(:)
    real(dp), allocatable :: secondary_dummy(:, :, :, :)

    if (.not. regions%active(OHHELP_PRIMARY)) return
    if (.not. regions%field_grid(OHHELP_PRIMARY)%enabled) return
    if (present(ohhelp_fsizes)) then
      call promote_field_grid_to_ohhelp_storage( &
        regions%field_grid(OHHELP_PRIMARY), regions%decomp(OHHELP_PRIMARY), &
        ohhelp_fsizes(:, :, OHHELP_FIELD_ELECTRIC) &
      )
      if (regions%active(OHHELP_SECONDARY) .and. regions%field_grid(OHHELP_SECONDARY)%enabled) then
        call ensure_field_grid_ohhelp_storage( &
          regions%field_grid(OHHELP_SECONDARY), regions%decomp(OHHELP_SECONDARY), &
          ohhelp_fsizes(:, :, OHHELP_FIELD_ELECTRIC), 3 &
        )
        call ohhelp_bcast_field( &
          regions%field_grid(OHHELP_PRIMARY)%electric_ohhelp(1, 0, 0, 0), &
          regions%field_grid(OHHELP_SECONDARY)%electric_ohhelp(1, 0, 0, 0), OHHELP_FIELD_ELECTRIC &
        )
      else
        allocate (secondary_dummy(3, 0:0, 0:0, 0:0))
        call ohhelp_bcast_field( &
          regions%field_grid(OHHELP_PRIMARY)%electric_ohhelp(1, 0, 0, 0), secondary_dummy(1, 0, 0, 0), &
          OHHELP_FIELD_ELECTRIC &
        )
      end if
      return
    end if
    call pack_field_grid(regions%field_grid(OHHELP_PRIMARY), primary)
    if (regions%active(OHHELP_SECONDARY) .and. regions%field_grid(OHHELP_SECONDARY)%enabled) then
      call pack_field_grid(regions%field_grid(OHHELP_SECONDARY), secondary)
    else
      allocate (secondary(0))
    end if
    call ohhelp_broadcast_real(primary, secondary)
    if (regions%active(OHHELP_SECONDARY) .and. regions%field_grid(OHHELP_SECONDARY)%enabled) then
      call unpack_field_grid(secondary, regions%field_grid(OHHELP_SECONDARY))
    end if
  end subroutine broadcast_ohhelp_region_field_input

  subroutine broadcast_ohhelp_region_charging_input(regions, ohhelp_fsizes, ohhelp_nspec)
    type(t_OhhelpRegionSet), intent(inout) :: regions
    integer, intent(in), optional :: ohhelp_fsizes(:, :, :)
    integer, intent(in), optional :: ohhelp_nspec
    integer :: nspec
    real(dp), allocatable :: secondary_dummy(:, :, :, :)

    if (.not. regions%active(OHHELP_PRIMARY)) return
    if (.not. regions%charging_table(OHHELP_PRIMARY)%enabled) return
    call broadcast_region_currents(regions)
    if (present(ohhelp_fsizes)) then
      nspec = max(1, regions%charging_table(OHHELP_PRIMARY)%nsize)
      if (present(ohhelp_nspec)) nspec = max(1, ohhelp_nspec)
      if (regions%charging_table(OHHELP_PRIMARY)%nsize > nspec) then
        error stop "primary charging table nsize exceeds OhHelp species count"
      end if
      if (regions%active(OHHELP_SECONDARY) .and. regions%charging_table(OHHELP_SECONDARY)%enabled) then
        if (regions%charging_table(OHHELP_SECONDARY)%nsize > nspec) then
          error stop "secondary charging table nsize exceeds OhHelp species count"
        end if
      end if
      call promote_charging_table_to_ohhelp_storage( &
        regions%charging_table(OHHELP_PRIMARY), regions%decomp(OHHELP_PRIMARY), &
        ohhelp_fsizes(:, :, OHHELP_FIELD_CHARGING), nspec &
      )
      if (regions%active(OHHELP_SECONDARY) .and. regions%charging_table(OHHELP_SECONDARY)%enabled) then
        call ensure_charging_table_ohhelp_storage( &
          regions%charging_table(OHHELP_SECONDARY), regions%decomp(OHHELP_SECONDARY), &
          ohhelp_fsizes(:, :, OHHELP_FIELD_CHARGING), 2 * nspec, nspec &
        )
        call ohhelp_bcast_field( &
          regions%charging_table(OHHELP_PRIMARY)%charging_ohhelp(1, 0, 0, 0), &
          regions%charging_table(OHHELP_SECONDARY)%charging_ohhelp(1, 0, 0, 0), OHHELP_FIELD_CHARGING &
        )
      else
        allocate (secondary_dummy(2 * nspec, 0:0, 0:0, 0:0))
        call ohhelp_bcast_field( &
          regions%charging_table(OHHELP_PRIMARY)%charging_ohhelp(1, 0, 0, 0), secondary_dummy(1, 0, 0, 0), &
          OHHELP_FIELD_CHARGING &
        )
      end if
      return
    end if
    call broadcast_charging_component(regions%charging_table(OHHELP_PRIMARY)%psi_eq, &
      regions%charging_table(OHHELP_SECONDARY)%psi_eq, &
      regions%active(OHHELP_SECONDARY) .and. regions%charging_table(OHHELP_SECONDARY)%enabled)
    call broadcast_charging_component(regions%charging_table(OHHELP_PRIMARY)%tau_q, &
      regions%charging_table(OHHELP_SECONDARY)%tau_q, &
      regions%active(OHHELP_SECONDARY) .and. regions%charging_table(OHHELP_SECONDARY)%enabled)
  end subroutine broadcast_ohhelp_region_charging_input

  subroutine allocate_field_grid_for_decomp(source, decomp, target, include_ghost, ohhelp_fsizes)
    type(t_FieldGrid), intent(in) :: source
    type(t_SpatialDecomposition), intent(in) :: decomp
    type(t_FieldGrid), intent(inout) :: target
    logical, intent(in) :: include_ghost
    integer, intent(in), optional :: ohhelp_fsizes(:, :, :)
    integer :: lower(3)
    integer :: upper(3)
    integer :: extent(3)

    call reset_field_grid_storage(target)
    if (.not. source%enabled) return
    call region_extent(decomp, include_ghost, lower, upper, extent)
    if (any(source%shape /= decomp%global_shape)) error stop "field grid shape does not match spatial decomposition"
    if (any(extent <= 0)) return
    target%enabled = .true.
    target%shape = extent
    target%lower = source%lower + real(lower - 1, dp) * source%spacing
    target%spacing = source%spacing
    target%electric_x_offset = source%electric_x_offset
    target%electric_y_offset = source%electric_y_offset
    target%electric_z_offset = source%electric_z_offset
    if (present(ohhelp_fsizes)) then
      call ensure_field_grid_ohhelp_storage(target, decomp, ohhelp_fsizes(:, :, OHHELP_FIELD_ELECTRIC), 3)
      return
    end if
    allocate (target%electric_x(product(extent)), target%electric_y(product(extent)), target%electric_z(product(extent)))
    target%electric_x = 0.0_dp
    target%electric_y = 0.0_dp
    target%electric_z = 0.0_dp
  end subroutine allocate_field_grid_for_decomp

  subroutine allocate_charging_table_for_decomp(source, decomp, target, include_ghost, ohhelp_fsizes, ohhelp_nspec)
    type(t_ChargingTable), intent(in) :: source
    type(t_SpatialDecomposition), intent(in) :: decomp
    type(t_ChargingTable), intent(inout) :: target
    logical, intent(in) :: include_ghost
    integer, intent(in), optional :: ohhelp_fsizes(:, :, :)
    integer, intent(in), optional :: ohhelp_nspec
    integer :: lower(3)
    integer :: upper(3)
    integer :: extent(3)
    integer :: ncell
    integer :: nspec

    call reset_charging_table_storage(target)
    if (.not. source%enabled) return
    call region_extent(decomp, include_ghost, lower, upper, extent)
    if (any(source%shape /= decomp%global_shape)) error stop "charging table shape does not match spatial decomposition"
    if (any(extent <= 0)) return
    target%enabled = .true.
    target%shape = extent
    target%nsize = source%nsize
    target%lower = source%lower + real(lower - 1, dp) * source%spacing
    target%spacing = source%spacing
    if (allocated(source%currents)) then
      target%psi_grid = source%psi_grid
      allocate (target%currents(product(extent), size(source%currents, 2), size(source%currents, 3)))
      target%currents = 0.0_dp
    end if
    if (allocated(source%equilibrium_status)) then
      allocate (target%equilibrium_status(product(extent)))
      target%equilibrium_status = 0.0_dp
    end if
    if (present(ohhelp_fsizes)) then
      nspec = max(1, source%nsize)
      if (present(ohhelp_nspec)) nspec = max(1, ohhelp_nspec)
      if (source%nsize > nspec) error stop "charging table nsize exceeds OhHelp species count"
      call ensure_charging_table_ohhelp_storage( &
        target, decomp, ohhelp_fsizes(:, :, OHHELP_FIELD_CHARGING), 2 * nspec, nspec &
      )
      return
    end if
    ncell = product(extent)
    allocate (target%psi_eq(ncell * max(1, source%nsize)), target%tau_q(ncell * max(1, source%nsize)))
    target%psi_eq = 0.0_dp
    target%tau_q = 0.0_dp
  end subroutine allocate_charging_table_for_decomp

  subroutine allocate_charging_table_like_primary( &
    primary, field_grid, decomp, target, include_ghost, ohhelp_fsizes, ohhelp_nspec &
  )
    type(t_ChargingTable), intent(in) :: primary
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_SpatialDecomposition), intent(in) :: decomp
    type(t_ChargingTable), intent(inout) :: target
    logical, intent(in) :: include_ghost
    integer, intent(in), optional :: ohhelp_fsizes(:, :, :)
    integer, intent(in), optional :: ohhelp_nspec
    integer :: lower(3)
    integer :: upper(3)
    integer :: extent(3)
    integer :: ncell
    integer :: nspec

    call reset_charging_table_storage(target)
    if (.not. primary%enabled) return
    call region_extent(decomp, include_ghost, lower, upper, extent)
    if (any(field_grid%shape /= decomp%global_shape)) error stop "charging field grid shape does not match spatial decomposition"
    if (any(extent <= 0)) return
    target%enabled = .true.
    target%shape = extent
    target%nsize = primary%nsize
    target%lower = field_grid%lower + real(lower - 1, dp) * field_grid%spacing
    target%spacing = field_grid%spacing
    if (allocated(primary%currents)) then
      target%psi_grid = primary%psi_grid
      allocate (target%currents(product(extent), size(primary%currents, 2), size(primary%currents, 3)))
      target%currents = 0.0_dp
    end if
    if (allocated(primary%equilibrium_status)) then
      allocate (target%equilibrium_status(product(extent)))
      target%equilibrium_status = 0.0_dp
    end if
    if (present(ohhelp_fsizes)) then
      nspec = max(1, primary%nsize)
      if (present(ohhelp_nspec)) nspec = max(1, ohhelp_nspec)
      if (primary%nsize > nspec) error stop "primary charging table nsize exceeds OhHelp species count"
      call ensure_charging_table_ohhelp_storage( &
        target, decomp, ohhelp_fsizes(:, :, OHHELP_FIELD_CHARGING), 2 * nspec, nspec &
      )
      return
    end if
    ncell = product(extent)
    allocate (target%psi_eq(ncell * max(1, primary%nsize)), target%tau_q(ncell * max(1, primary%nsize)))
    target%psi_eq = 0.0_dp
    target%tau_q = 0.0_dp
  end subroutine allocate_charging_table_like_primary

  subroutine region_extent(decomp, include_ghost, lower, upper, extent)
    type(t_SpatialDecomposition), intent(in) :: decomp
    logical, intent(in) :: include_ghost
    integer, intent(out) :: lower(3)
    integer, intent(out) :: upper(3)
    integer, intent(out) :: extent(3)

    if (include_ghost) then
      lower = decomp%ghost_lower
      upper = decomp%ghost_upper
    else
      lower = decomp%lower
      upper = decomp%upper
    end if
    extent = max(0, upper - lower + 1)
  end subroutine region_extent

  subroutine allocate_ohhelp_field_buffer(fsizes, component_count, buffer)
    integer, intent(in) :: fsizes(:, :)
    integer, intent(in) :: component_count
    real(dp), allocatable, intent(out) :: buffer(:, :, :, :)

    if (size(fsizes, 1) < 2 .or. size(fsizes, 2) < 3) error stop "OhHelp field size descriptor is too small"
    if (component_count <= 0) error stop "OhHelp field component count must be positive"
    if (any(fsizes(1, 1:3) > 0) .or. any(fsizes(2, 1:3) < 0)) then
      error stop "OhHelp field buffer must include the zero grid index"
    end if
    allocate (buffer(component_count, fsizes(1, 1):fsizes(2, 1), fsizes(1, 2):fsizes(2, 2), &
      fsizes(1, 3):fsizes(2, 3)))
    buffer = 0.0_dp
  end subroutine allocate_ohhelp_field_buffer

  subroutine ensure_field_grid_ohhelp_storage(field_grid, decomp, fsizes, component_count)
    type(t_FieldGrid), intent(inout) :: field_grid
    type(t_SpatialDecomposition), intent(in) :: decomp
    integer, intent(in) :: fsizes(:, :)
    integer, intent(in) :: component_count

    if (allocated(field_grid%electric_ohhelp)) then
      if (size(field_grid%electric_ohhelp, 1) == component_count .and. &
          lbound(field_grid%electric_ohhelp, 2) == fsizes(1, 1) .and. &
          ubound(field_grid%electric_ohhelp, 2) == fsizes(2, 1) .and. &
          lbound(field_grid%electric_ohhelp, 3) == fsizes(1, 2) .and. &
          ubound(field_grid%electric_ohhelp, 3) == fsizes(2, 2) .and. &
          lbound(field_grid%electric_ohhelp, 4) == fsizes(1, 3) .and. &
          ubound(field_grid%electric_ohhelp, 4) == fsizes(2, 3)) then
        continue
      else
        deallocate (field_grid%electric_ohhelp)
      end if
    end if
    if (.not. allocated(field_grid%electric_ohhelp)) then
      call allocate_ohhelp_field_buffer(fsizes, component_count, field_grid%electric_ohhelp)
    end if
    field_grid%ohhelp_layout = .true.
    call local_grid_lower(field_grid%shape, decomp, field_grid%ohhelp_lower)
    field_grid%ohhelp_lower = field_grid%ohhelp_lower - decomp%lower
    field_grid%ohhelp_upper = field_grid%ohhelp_lower + field_grid%shape - 1
  end subroutine ensure_field_grid_ohhelp_storage

  subroutine ensure_charging_table_ohhelp_storage(table, decomp, fsizes, component_count, nspec)
    type(t_ChargingTable), intent(inout) :: table
    type(t_SpatialDecomposition), intent(in) :: decomp
    integer, intent(in) :: fsizes(:, :)
    integer, intent(in) :: component_count
    integer, intent(in) :: nspec

    if (allocated(table%charging_ohhelp)) then
      if (size(table%charging_ohhelp, 1) == component_count .and. &
          lbound(table%charging_ohhelp, 2) == fsizes(1, 1) .and. &
          ubound(table%charging_ohhelp, 2) == fsizes(2, 1) .and. &
          lbound(table%charging_ohhelp, 3) == fsizes(1, 2) .and. &
          ubound(table%charging_ohhelp, 3) == fsizes(2, 2) .and. &
          lbound(table%charging_ohhelp, 4) == fsizes(1, 3) .and. &
          ubound(table%charging_ohhelp, 4) == fsizes(2, 3)) then
        continue
      else
        deallocate (table%charging_ohhelp)
      end if
    end if
    if (.not. allocated(table%charging_ohhelp)) then
      call allocate_ohhelp_field_buffer(fsizes, component_count, table%charging_ohhelp)
    end if
    table%ohhelp_layout = .true.
    call local_grid_lower(table%shape, decomp, table%ohhelp_lower)
    table%ohhelp_lower = table%ohhelp_lower - decomp%lower
    table%ohhelp_upper = table%ohhelp_lower + table%shape - 1
    table%ohhelp_nspec = nspec
  end subroutine ensure_charging_table_ohhelp_storage

  subroutine promote_field_grid_to_ohhelp_storage(field_grid, decomp, fsizes)
    type(t_FieldGrid), intent(inout) :: field_grid
    type(t_SpatialDecomposition), intent(in) :: decomp
    integer, intent(in) :: fsizes(:, :)

    if (.not. field_grid%enabled) return
    if (allocated(field_grid%electric_ohhelp) .and. .not. allocated(field_grid%electric_x)) return
    call ensure_field_grid_ohhelp_storage(field_grid, decomp, fsizes, 3)
    field_grid%electric_ohhelp = 0.0_dp
    call pack_field_grid_to_ohhelp_buffer(field_grid, field_grid%electric_ohhelp)
    call drop_field_grid_flat_storage(field_grid)
  end subroutine promote_field_grid_to_ohhelp_storage

  subroutine promote_charging_table_to_ohhelp_storage(table, decomp, fsizes, nspec)
    type(t_ChargingTable), intent(inout) :: table
    type(t_SpatialDecomposition), intent(in) :: decomp
    integer, intent(in) :: fsizes(:, :)
    integer, intent(in) :: nspec

    if (.not. table%enabled) return
    if (table%nsize > nspec) error stop "charging table nsize exceeds OhHelp species count"
    if (allocated(table%charging_ohhelp) .and. .not. allocated(table%psi_eq)) return
    call ensure_charging_table_ohhelp_storage(table, decomp, fsizes, 2 * nspec, nspec)
    table%charging_ohhelp = 0.0_dp
    call pack_charging_table_to_ohhelp_buffer(table, nspec, table%charging_ohhelp)
    call drop_charging_table_flat_storage(table)
  end subroutine promote_charging_table_to_ohhelp_storage

  subroutine drop_field_grid_flat_storage(field_grid)
    type(t_FieldGrid), intent(inout) :: field_grid

    if (allocated(field_grid%electric_x)) deallocate (field_grid%electric_x)
    if (allocated(field_grid%electric_y)) deallocate (field_grid%electric_y)
    if (allocated(field_grid%electric_z)) deallocate (field_grid%electric_z)
  end subroutine drop_field_grid_flat_storage

  subroutine drop_charging_table_flat_storage(table)
    type(t_ChargingTable), intent(inout) :: table

    if (allocated(table%psi_eq)) deallocate (table%psi_eq)
    if (allocated(table%tau_q)) deallocate (table%tau_q)
  end subroutine drop_charging_table_flat_storage

  subroutine pack_field_grid_to_ohhelp_buffer(field_grid, buffer)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), allocatable, intent(inout) :: buffer(:, :, :, :)
    integer :: lower(3)
    integer :: ix
    integer :: iy
    integer :: iz
    integer :: cell
    integer :: ohx
    integer :: ohy
    integer :: ohz

    if (.not. field_grid%enabled) return
    call require_field_grid_storage(field_grid)
    lower = field_grid%ohhelp_lower
    do iz = 1, field_grid%shape(3)
      ohz = lower(3) + iz - 1
      do iy = 1, field_grid%shape(2)
        ohy = lower(2) + iy - 1
        do ix = 1, field_grid%shape(1)
          ohx = lower(1) + ix - 1
          call require_ohhelp_buffer_index(buffer, ohx, ohy, ohz)
          cell = ix + (iy - 1) * field_grid%shape(1) + (iz - 1) * field_grid%shape(1) * field_grid%shape(2)
          buffer(1, ohx, ohy, ohz) = field_grid%electric_x(cell)
          buffer(2, ohx, ohy, ohz) = field_grid%electric_y(cell)
          buffer(3, ohx, ohy, ohz) = field_grid%electric_z(cell)
        end do
      end do
    end do
  end subroutine pack_field_grid_to_ohhelp_buffer

  subroutine pack_charging_table_to_ohhelp_buffer(table, nspec, buffer)
    type(t_ChargingTable), intent(in) :: table
    integer, intent(in) :: nspec
    real(dp), allocatable, intent(inout) :: buffer(:, :, :, :)
    integer :: lower(3)
    integer :: ix
    integer :: iy
    integer :: iz
    integer :: cell
    integer :: slot
    integer :: isize
    integer :: ncell
    integer :: ohx
    integer :: ohy
    integer :: ohz

    if (.not. table%enabled) return
    call require_charging_table_storage(table)
    lower = table%ohhelp_lower
    ncell = product(table%shape)
    do iz = 1, table%shape(3)
      ohz = lower(3) + iz - 1
      do iy = 1, table%shape(2)
        ohy = lower(2) + iy - 1
        do ix = 1, table%shape(1)
          ohx = lower(1) + ix - 1
          call require_ohhelp_buffer_index(buffer, ohx, ohy, ohz)
          cell = ix + (iy - 1) * table%shape(1) + (iz - 1) * table%shape(1) * table%shape(2)
          do isize = 1, table%nsize
            slot = cell + (isize - 1) * ncell
            buffer(isize, ohx, ohy, ohz) = table%psi_eq(slot)
            buffer(nspec + isize, ohx, ohy, ohz) = table%tau_q(slot)
          end do
        end do
      end do
    end do
  end subroutine pack_charging_table_to_ohhelp_buffer

  subroutine local_grid_lower(shape, decomp, lower)
    integer, intent(in) :: shape(3)
    type(t_SpatialDecomposition), intent(in) :: decomp
    integer, intent(out) :: lower(3)
    integer :: ghost_extent(3)
    integer :: owned_extent(3)

    ghost_extent = max(0, decomp%ghost_upper - decomp%ghost_lower + 1)
    owned_extent = max(0, decomp%upper - decomp%lower + 1)
    if (all(shape == ghost_extent)) then
      lower = decomp%ghost_lower
    else if (all(shape == owned_extent)) then
      lower = decomp%lower
    else
      error stop "region grid shape does not match owned or ghost spatial decomposition extent"
    end if
  end subroutine local_grid_lower

  subroutine require_field_grid_storage(field_grid)
    type(t_FieldGrid), intent(in) :: field_grid
    integer :: ncell

    ncell = product(field_grid%shape)
    if (.not. allocated(field_grid%electric_x) .or. .not. allocated(field_grid%electric_y) &
        .or. .not. allocated(field_grid%electric_z)) then
      error stop "field grid arrays are not allocated"
    end if
    if (size(field_grid%electric_x) /= ncell .or. size(field_grid%electric_y) /= ncell &
        .or. size(field_grid%electric_z) /= ncell) then
      error stop "field grid array size mismatch"
    end if
  end subroutine require_field_grid_storage

  subroutine require_charging_table_storage(table)
    type(t_ChargingTable), intent(in) :: table
    integer :: ncell

    ncell = product(table%shape)
    if (.not. allocated(table%psi_eq) .or. .not. allocated(table%tau_q)) then
      error stop "charging table arrays are not allocated"
    end if
    if (size(table%psi_eq) /= ncell * max(1, table%nsize) .or. &
        size(table%tau_q) /= ncell * max(1, table%nsize)) then
      error stop "charging table array size mismatch"
    end if
  end subroutine require_charging_table_storage

  subroutine require_ohhelp_buffer_index(buffer, ix, iy, iz)
    real(dp), allocatable, intent(in) :: buffer(:, :, :, :)
    integer, intent(in) :: ix
    integer, intent(in) :: iy
    integer, intent(in) :: iz

    if (ix < lbound(buffer, 2) .or. ix > ubound(buffer, 2) .or. &
        iy < lbound(buffer, 3) .or. iy > ubound(buffer, 3) .or. &
        iz < lbound(buffer, 4) .or. iz > ubound(buffer, 4)) then
      error stop "OhHelp field buffer index is outside descriptor bounds"
    end if
  end subroutine require_ohhelp_buffer_index

  subroutine pack_field_grid(field_grid, buffer)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), allocatable, intent(out) :: buffer(:)
    integer :: ncell

    if (.not. field_grid%enabled) then
      allocate (buffer(0))
      return
    end if
    ncell = product(field_grid%shape)
    if (.not. allocated(field_grid%electric_x) .or. .not. allocated(field_grid%electric_y) &
        .or. .not. allocated(field_grid%electric_z)) then
      error stop "field grid arrays are not allocated"
    end if
    if (size(field_grid%electric_x) /= ncell .or. size(field_grid%electric_y) /= ncell &
        .or. size(field_grid%electric_z) /= ncell) then
      error stop "field grid array size mismatch"
    end if
    allocate (buffer(3 * ncell))
    buffer(1:ncell) = field_grid%electric_x
    buffer(ncell + 1:2 * ncell) = field_grid%electric_y
    buffer(2 * ncell + 1:3 * ncell) = field_grid%electric_z
  end subroutine pack_field_grid

  subroutine unpack_field_grid(buffer, field_grid)
    real(dp), intent(in) :: buffer(:)
    type(t_FieldGrid), intent(inout) :: field_grid
    integer :: ncell

    if (.not. field_grid%enabled) return
    ncell = product(field_grid%shape)
    if (size(buffer) /= 3 * ncell) error stop "OhHelp field broadcast size mismatch"
    if (.not. allocated(field_grid%electric_x) .or. .not. allocated(field_grid%electric_y) &
        .or. .not. allocated(field_grid%electric_z)) then
      error stop "field grid arrays are not allocated"
    end if
    field_grid%electric_x = buffer(1:ncell)
    field_grid%electric_y = buffer(ncell + 1:2 * ncell)
    field_grid%electric_z = buffer(2 * ncell + 1:3 * ncell)
  end subroutine unpack_field_grid

  subroutine broadcast_region_currents(regions)
    type(t_OhhelpRegionSet), intent(inout) :: regions
    real(dp), allocatable :: primary(:), secondary(:)
    logical :: active
    ! equilibrium_status is needed by every LUT-driven mode, currents only by transient ones.
    call broadcast_charging_component(regions%charging_table(OHHELP_PRIMARY)%equilibrium_status, &
      regions%charging_table(OHHELP_SECONDARY)%equilibrium_status, &
      regions%active(OHHELP_SECONDARY) .and. regions%charging_table(OHHELP_SECONDARY)%enabled .and. &
      allocated(regions%charging_table(OHHELP_SECONDARY)%equilibrium_status))
    if (.not. allocated(regions%charging_table(OHHELP_PRIMARY)%currents)) return
    primary = reshape(regions%charging_table(OHHELP_PRIMARY)%currents, &
      [size(regions%charging_table(OHHELP_PRIMARY)%currents)])
    active = regions%active(OHHELP_SECONDARY) .and. regions%charging_table(OHHELP_SECONDARY)%enabled
    if (active) then
      allocate (secondary(size(regions%charging_table(OHHELP_SECONDARY)%currents)))
    else
      allocate (secondary(0))
    end if
    call ohhelp_broadcast_real(primary, secondary)
    if (active) regions%charging_table(OHHELP_SECONDARY)%currents = &
      reshape(secondary, shape(regions%charging_table(OHHELP_SECONDARY)%currents))
  end subroutine broadcast_region_currents

  subroutine broadcast_charging_component(primary, secondary, secondary_active)
    real(dp), allocatable, intent(inout) :: primary(:)
    real(dp), allocatable, intent(inout) :: secondary(:)
    logical, intent(in) :: secondary_active
    real(dp), allocatable :: primary_buffer(:)
    real(dp), allocatable :: secondary_buffer(:)

    if (.not. allocated(primary)) return
    allocate (primary_buffer(size(primary)))
    primary_buffer = primary
    if (secondary_active) then
      if (.not. allocated(secondary)) error stop "secondary charging table component is not allocated"
      allocate (secondary_buffer(size(secondary)))
      secondary_buffer = secondary
    else
      allocate (secondary_buffer(0))
    end if
    call ohhelp_broadcast_real(primary_buffer, secondary_buffer)
    if (secondary_active) secondary = secondary_buffer
  end subroutine broadcast_charging_component

  subroutine reset_field_grid_storage(field_grid)
    type(t_FieldGrid), intent(inout) :: field_grid

    field_grid%enabled = .false.
    field_grid%shape = [0, 0, 0]
    field_grid%lower = 0.0_dp
    field_grid%spacing = 1.0_dp
    field_grid%electric_x_offset = 0.0_dp
    field_grid%electric_y_offset = 0.0_dp
    field_grid%electric_z_offset = 0.0_dp
    field_grid%ohhelp_layout = .false.
    field_grid%ohhelp_lower = [0, 0, 0]
    field_grid%ohhelp_upper = [-1, -1, -1]
    if (allocated(field_grid%electric_x)) deallocate (field_grid%electric_x)
    if (allocated(field_grid%electric_y)) deallocate (field_grid%electric_y)
    if (allocated(field_grid%electric_z)) deallocate (field_grid%electric_z)
    if (allocated(field_grid%electric_ohhelp)) deallocate (field_grid%electric_ohhelp)
  end subroutine reset_field_grid_storage

  subroutine reset_charging_table_storage(table)
    type(t_ChargingTable), intent(inout) :: table

    table = t_ChargingTable()
  end subroutine reset_charging_table_storage

  subroutine reduce_ohhelp_region_flux(regions, collective)
    type(t_OhhelpRegionSet), intent(inout) :: regions
    logical, intent(in), optional :: collective
    logical :: use_collective

    if (.not. regions%active(OHHELP_PRIMARY)) return
    if (.not. regions%flux(OHHELP_PRIMARY)%enabled) return
    use_collective = .false.
    if (present(collective)) use_collective = collective

    if (use_collective) then
      call reduce_flux_storage(regions%flux(OHHELP_PRIMARY), regions%flux(OHHELP_SECONDARY), reduce_region_flux_array)
    else
      if (.not. regions%active(OHHELP_SECONDARY)) return
      if (.not. regions%flux(OHHELP_SECONDARY)%enabled) return
      call add_flux_storage(regions%flux(OHHELP_PRIMARY), regions%flux(OHHELP_SECONDARY))
    end if
    call zero_flux_storage(regions%flux(OHHELP_SECONDARY))
  end subroutine reduce_ohhelp_region_flux

  subroutine copy_ohhelp_primary_flux_to_local(regions, target)
    type(t_OhhelpRegionSet), intent(in) :: regions
    type(t_FluxAccumulator), intent(inout) :: target

    if (.not. target%enabled) return
    if (.not. regions%active(OHHELP_PRIMARY)) return
    associate (source => regions%flux(OHHELP_PRIMARY))
      if (.not. source%enabled) return
      if (source%nsize /= target%nsize) error stop "OhHelp primary flux nsize does not match output"
      if (any(source%grid_shape /= target%grid_shape)) error stop "OhHelp primary flux shape does not match output"
      if (any(abs(source%lower - target%lower) > 0.5_dp * target%spacing)) then
        error stop "OhHelp primary flux lower bound does not match output"
      end if
      if (any(abs(source%spacing - target%spacing) > 0.0_dp)) then
        error stop "OhHelp primary flux spacing does not match output"
      end if
      call copy_flux_storage(source, target)
    end associate
  end subroutine copy_ohhelp_primary_flux_to_local

  subroutine merge_ohhelp_region_diagnostics(regions, collective)
    type(t_OhhelpRegionSet), intent(inout) :: regions
    logical, intent(in), optional :: collective
    logical :: use_collective

    if (.not. regions%active(OHHELP_PRIMARY)) return

    use_collective = .false.
    if (present(collective)) use_collective = collective

    call merge_boundary_diagnostics(regions%escape_boundary_count, regions%active(OHHELP_SECONDARY), use_collective)
    call merge_boundary_diagnostics(regions%escape_boundary_charge, regions%active(OHHELP_SECONDARY), use_collective)
    call merge_boundary_diagnostics(regions%impact_boundary_count, regions%active(OHHELP_SECONDARY), use_collective)
    call merge_boundary_diagnostics(regions%impact_boundary_charge, regions%active(OHHELP_SECONDARY), use_collective)
    call merge_boundary_diagnostics(regions%impact_boundary_volume, regions%active(OHHELP_SECONDARY), use_collective)
    call merge_scalar_diagnostic(regions%total_escape_weight, regions%active(OHHELP_SECONDARY), use_collective)
    call merge_scalar_diagnostic(regions%total_impact_weight, regions%active(OHHELP_SECONDARY), use_collective)
  end subroutine merge_ohhelp_region_diagnostics

  subroutine copy_ohhelp_primary_diagnostics_to_local( &
    regions, escape_boundary_count, escape_boundary_charge, total_escape_weight, &
    impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight &
  )
    type(t_OhhelpRegionSet), intent(in) :: regions
    real(dp), intent(inout) :: escape_boundary_count(6)
    real(dp), intent(inout) :: escape_boundary_charge(6)
    real(dp), intent(inout) :: total_escape_weight
    real(dp), intent(inout) :: impact_boundary_count(6)
    real(dp), intent(inout) :: impact_boundary_charge(6)
    real(dp), intent(inout) :: impact_boundary_volume(6)
    real(dp), intent(inout) :: total_impact_weight

    if (.not. regions%active(OHHELP_PRIMARY)) return
    escape_boundary_count = regions%escape_boundary_count(:, OHHELP_PRIMARY)
    escape_boundary_charge = regions%escape_boundary_charge(:, OHHELP_PRIMARY)
    total_escape_weight = regions%total_escape_weight(OHHELP_PRIMARY)
    impact_boundary_count = regions%impact_boundary_count(:, OHHELP_PRIMARY)
    impact_boundary_charge = regions%impact_boundary_charge(:, OHHELP_PRIMARY)
    impact_boundary_volume = regions%impact_boundary_volume(:, OHHELP_PRIMARY)
    total_impact_weight = regions%total_impact_weight(OHHELP_PRIMARY)
  end subroutine copy_ohhelp_primary_diagnostics_to_local

  subroutine clear_region_inputs(regions, ps)
    type(t_OhhelpRegionSet), intent(inout) :: regions
    integer, intent(in) :: ps

    regions%field_grid(ps) = t_FieldGrid()
    regions%charging_table(ps) = t_ChargingTable()
    call destroy_flux_accumulator(regions%flux(ps))
    call destroy_finbound_geometry(regions%finbound_geometry(ps))
  end subroutine clear_region_inputs

  subroutine reduce_region_flux_array(primary, secondary)
    real(dp), allocatable, intent(inout) :: primary(:)
    real(dp), allocatable, intent(in) :: secondary(:)
    real(dp) :: empty(0)

    if (.not. allocated(primary)) return
    if (allocated(secondary)) then
      call ohhelp_reduce_real_sum(primary, secondary)
    else
      call ohhelp_reduce_real_sum(primary, empty)
    end if
  end subroutine reduce_region_flux_array

  subroutine merge_boundary_diagnostics(values, secondary_active, collective)
    real(dp), intent(inout) :: values(6, OHHELP_REGION_COUNT)
    logical, intent(in) :: secondary_active
    logical, intent(in) :: collective
    real(dp) :: empty(0)

    if (collective) then
      if (secondary_active) then
        call ohhelp_reduce_real_sum(values(:, OHHELP_PRIMARY), values(:, OHHELP_SECONDARY))
      else
        call ohhelp_reduce_real_sum(values(:, OHHELP_PRIMARY), empty)
      end if
    else if (secondary_active) then
      values(:, OHHELP_PRIMARY) = values(:, OHHELP_PRIMARY) + values(:, OHHELP_SECONDARY)
    end if
    values(:, OHHELP_SECONDARY) = 0.0_dp
  end subroutine merge_boundary_diagnostics

  subroutine merge_scalar_diagnostic(values, secondary_active, collective)
    real(dp), intent(inout) :: values(OHHELP_REGION_COUNT)
    logical, intent(in) :: secondary_active
    logical, intent(in) :: collective
    real(dp) :: primary(1)
    real(dp) :: secondary(1)
    real(dp) :: empty(0)

    if (collective) then
      primary = [values(OHHELP_PRIMARY)]
      if (secondary_active) then
        secondary = [values(OHHELP_SECONDARY)]
        call ohhelp_reduce_real_sum(primary, secondary)
      else
        call ohhelp_reduce_real_sum(primary, empty)
      end if
      values(OHHELP_PRIMARY) = primary(1)
    else if (secondary_active) then
      values(OHHELP_PRIMARY) = values(OHHELP_PRIMARY) + values(OHHELP_SECONDARY)
    end if
    values(OHHELP_SECONDARY) = 0.0_dp
  end subroutine merge_scalar_diagnostic

end module drift_ohhelp_regions
