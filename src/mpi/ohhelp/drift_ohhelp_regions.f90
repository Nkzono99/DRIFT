module drift_ohhelp_regions
  use drift_domain_decomposition, only: initialize_spatial_decomposition_from_bounds, t_SpatialDecomposition
  use drift_finbound_collision, only: copy_finbound_geometry, destroy_finbound_geometry, t_FinboundCollisionGeometry
  use drift_flux_accumulator_ops, only: copy_flux_storage, reduce_flux_storage, zero_flux_storage
  use drift_hdf5_io, only: read_charging_lut_table_hdf5_spatial, read_field_snapshot_hdf5_spatial
  use drift_kinds, only: dp
  use drift_ohhelp, only: ohhelp_reduce_real_sum
  use drift_ohhelp_constants, only: OHHELP_PRIMARY, OHHELP_REGION_COUNT, OHHELP_SECONDARY
  use drift_simulation_accumulators, only: destroy_flux_accumulator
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
    include_ghost, field_snapshot_path, charging_lut_path, release_kernel_path &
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
    integer :: ps

    do ps = 1, OHHELP_REGION_COUNT
      call clear_region_inputs(regions, ps)
    end do
    call configure_ohhelp_region_decompositions(regions, global_shape, nodes, sdid, sdoms, ghost_width=ghost_width)
    call slice_ohhelp_region_inputs( &
      regions, field_grid, charging_table, flux, finbound_geometry, include_ghost=include_ghost, &
      field_snapshot_path=field_snapshot_path, charging_lut_path=charging_lut_path, &
      release_kernel_path=release_kernel_path &
    )
  end subroutine refresh_ohhelp_region_inputs

  subroutine slice_ohhelp_region_inputs( &
    regions, field_grid, charging_table, flux, finbound_geometry, include_ghost, field_snapshot_path, &
    charging_lut_path, release_kernel_path &
  )
    type(t_OhhelpRegionSet), intent(inout) :: regions
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_ChargingTable), intent(in) :: charging_table
    type(t_FluxAccumulator), intent(in) :: flux
    type(t_FinboundCollisionGeometry), intent(in), optional :: finbound_geometry
    logical, intent(in), optional :: include_ghost
    character(len=*), intent(in), optional :: field_snapshot_path
    character(len=*), intent(in), optional :: charging_lut_path
    character(len=*), intent(in), optional :: release_kernel_path
    logical :: with_ghost
    integer :: ps

    with_ghost = .true.
    if (present(include_ghost)) with_ghost = include_ghost

    do ps = 1, OHHELP_REGION_COUNT
      if (.not. regions%active(ps)) cycle
      if (field_grid%enabled) then
        if (present(field_snapshot_path)) then
          if (len_trim(field_snapshot_path) > 0) then
            call read_field_snapshot_hdf5_spatial( &
              trim(field_snapshot_path), regions%decomp(ps), regions%field_grid(ps), include_ghost=with_ghost &
            )
          else
            call slice_field_grid_spatial( &
              field_grid, regions%decomp(ps), regions%field_grid(ps), include_ghost=with_ghost &
            )
          end if
        else
          call slice_field_grid_spatial( &
            field_grid, regions%decomp(ps), regions%field_grid(ps), include_ghost=with_ghost &
          )
        end if
      end if
      if (charging_table%enabled) then
        call slice_charging_table_spatial( &
          charging_table, regions%decomp(ps), regions%charging_table(ps), include_ghost=with_ghost &
        )
      else if (present(charging_lut_path) .and. present(release_kernel_path)) then
        if (len_trim(charging_lut_path) > 0 .and. len_trim(release_kernel_path) > 0) then
          call read_charging_lut_table_hdf5_spatial( &
            trim(charging_lut_path), trim(release_kernel_path), field_grid, regions%decomp(ps), &
            regions%charging_table(ps), include_ghost=with_ghost &
          )
        end if
      end if
      if (flux%enabled) then
        call slice_flux_accumulator_spatial(flux, regions%decomp(ps), regions%flux(ps), include_ghost=.false.)
      end if
      if (present(finbound_geometry)) call copy_finbound_geometry(finbound_geometry, regions%finbound_geometry(ps))
    end do
  end subroutine slice_ohhelp_region_inputs

  subroutine reduce_ohhelp_region_flux(regions)
    type(t_OhhelpRegionSet), intent(inout) :: regions

    if (.not. regions%active(OHHELP_PRIMARY)) return
    if (.not. regions%flux(OHHELP_PRIMARY)%enabled) return
    if (.not. regions%active(OHHELP_SECONDARY)) return

    call reduce_flux_storage(regions%flux(OHHELP_PRIMARY), regions%flux(OHHELP_SECONDARY), reduce_region_flux_array)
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

  subroutine merge_ohhelp_region_diagnostics(regions)
    type(t_OhhelpRegionSet), intent(inout) :: regions

    if (.not. regions%active(OHHELP_PRIMARY)) return

    call merge_boundary_diagnostics(regions%escape_boundary_count, regions%active(OHHELP_SECONDARY))
    call merge_boundary_diagnostics(regions%escape_boundary_charge, regions%active(OHHELP_SECONDARY))
    call merge_boundary_diagnostics(regions%impact_boundary_count, regions%active(OHHELP_SECONDARY))
    call merge_boundary_diagnostics(regions%impact_boundary_charge, regions%active(OHHELP_SECONDARY))
    call merge_boundary_diagnostics(regions%impact_boundary_volume, regions%active(OHHELP_SECONDARY))
    call merge_scalar_diagnostic(regions%total_escape_weight, regions%active(OHHELP_SECONDARY))
    call merge_scalar_diagnostic(regions%total_impact_weight, regions%active(OHHELP_SECONDARY))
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

  subroutine merge_boundary_diagnostics(values, secondary_active)
    real(dp), intent(inout) :: values(6, OHHELP_REGION_COUNT)
    logical, intent(in) :: secondary_active

    if (secondary_active) values(:, OHHELP_PRIMARY) = values(:, OHHELP_PRIMARY) + values(:, OHHELP_SECONDARY)
    values(:, OHHELP_SECONDARY) = 0.0_dp
  end subroutine merge_boundary_diagnostics

  subroutine merge_scalar_diagnostic(values, secondary_active)
    real(dp), intent(inout) :: values(OHHELP_REGION_COUNT)
    logical, intent(in) :: secondary_active

    if (secondary_active) values(OHHELP_PRIMARY) = values(OHHELP_PRIMARY) + values(OHHELP_SECONDARY)
    values(OHHELP_SECONDARY) = 0.0_dp
  end subroutine merge_scalar_diagnostic

end module drift_ohhelp_regions
