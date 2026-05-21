module drift_ohhelp_regions
  use drift_domain_decomposition, only: initialize_spatial_decomposition_from_bounds, t_SpatialDecomposition
  use drift_finbound_collision, only: copy_finbound_geometry, t_FinboundCollisionGeometry
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator
  use drift_spatial_grid_slices, only: slice_charging_table_spatial, slice_field_grid_spatial, &
    slice_flux_accumulator_spatial
  implicit none
  private

  type :: t_OhhelpRegionSet
    logical :: active(2) = [.false., .false.]
    integer :: sdid(2) = [-1, -1]
    type(t_SpatialDecomposition) :: decomp(2)
    type(t_FieldGrid) :: field_grid(2)
    type(t_ChargingTable) :: charging_table(2)
    type(t_FluxAccumulator) :: flux(2)
    type(t_FinboundCollisionGeometry) :: finbound_geometry(2)
  end type t_OhhelpRegionSet

  public :: t_OhhelpRegionSet
  public :: configure_ohhelp_region_decompositions
  public :: configure_ohhelp_region_particle_ranges
  public :: slice_ohhelp_region_inputs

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

    do ps = 1, 2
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
    logical, intent(out) :: region_active(2)
    integer, intent(out) :: region_first(2)
    integer, intent(out) :: region_last(2)

    region_active = regions%active
    region_first = 1
    region_last = 0

    if (pbase(2) > 0) then
      region_first(1) = 1
      region_last(1) = pbase(2)
    else
      region_active(1) = .false.
    end if

    if (regions%active(2) .and. pbase(3) > pbase(2)) then
      region_first(2) = pbase(2) + 1
      region_last(2) = pbase(3)
    else
      region_active(2) = .false.
    end if
  end subroutine configure_ohhelp_region_particle_ranges

  subroutine slice_ohhelp_region_inputs(regions, field_grid, charging_table, flux, finbound_geometry, include_ghost)
    type(t_OhhelpRegionSet), intent(inout) :: regions
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_ChargingTable), intent(in) :: charging_table
    type(t_FluxAccumulator), intent(in) :: flux
    type(t_FinboundCollisionGeometry), intent(in), optional :: finbound_geometry
    logical, intent(in), optional :: include_ghost
    logical :: with_ghost
    integer :: ps

    with_ghost = .true.
    if (present(include_ghost)) with_ghost = include_ghost

    do ps = 1, 2
      if (.not. regions%active(ps)) cycle
      if (field_grid%enabled) then
        call slice_field_grid_spatial(field_grid, regions%decomp(ps), regions%field_grid(ps), include_ghost=with_ghost)
      end if
      if (charging_table%enabled) then
        call slice_charging_table_spatial( &
          charging_table, regions%decomp(ps), regions%charging_table(ps), include_ghost=with_ghost &
        )
      end if
      if (flux%enabled) call slice_flux_accumulator_spatial(flux, regions%decomp(ps), regions%flux(ps), include_ghost=with_ghost)
      if (present(finbound_geometry)) call copy_finbound_geometry(finbound_geometry, regions%finbound_geometry(ps))
    end do
  end subroutine slice_ohhelp_region_inputs
end module drift_ohhelp_regions
