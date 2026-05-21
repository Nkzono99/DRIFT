module drift_ohhelp_regions
  use drift_domain_decomposition, only: cell_from_linear_index, cell_is_local, initialize_spatial_decomposition_from_bounds, &
    linear_cell_index, t_SpatialDecomposition
  use drift_finbound_collision, only: copy_finbound_geometry, destroy_finbound_geometry, t_FinboundCollisionGeometry
  use drift_kinds, only: dp
  use drift_ohhelp, only: ohhelp_broadcast_real, ohhelp_reduce_real_sum
  use drift_simulation_accumulators, only: destroy_flux_accumulator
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
  public :: broadcast_ohhelp_region_grid_state
  public :: configure_ohhelp_region_decompositions
  public :: configure_ohhelp_region_particle_ranges
  public :: refresh_ohhelp_region_inputs
  public :: reduce_ohhelp_region_flux
  public :: scatter_ohhelp_region_flux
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

  subroutine refresh_ohhelp_region_inputs( &
    regions, global_shape, nodes, sdid, sdoms, field_grid, charging_table, flux, finbound_geometry, ghost_width, include_ghost &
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
    integer :: ps

    do ps = 1, 2
      call clear_region_inputs(regions, ps)
    end do
    call configure_ohhelp_region_decompositions(regions, global_shape, nodes, sdid, sdoms, ghost_width=ghost_width)
    call slice_ohhelp_region_inputs( &
      regions, field_grid, charging_table, flux, finbound_geometry, include_ghost=include_ghost &
    )
  end subroutine refresh_ohhelp_region_inputs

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

  subroutine broadcast_ohhelp_region_grid_state(regions)
    type(t_OhhelpRegionSet), intent(inout) :: regions

    if (.not. regions%active(1)) return
    call broadcast_region_array(regions%field_grid(1)%electric_x, regions%field_grid(2)%electric_x)
    call broadcast_region_array(regions%field_grid(1)%electric_y, regions%field_grid(2)%electric_y)
    call broadcast_region_array(regions%field_grid(1)%electric_z, regions%field_grid(2)%electric_z)
    call broadcast_region_array(regions%charging_table(1)%psi_eq, regions%charging_table(2)%psi_eq)
    call broadcast_region_array(regions%charging_table(1)%tau_q, regions%charging_table(2)%tau_q)
  end subroutine broadcast_ohhelp_region_grid_state

  subroutine reduce_ohhelp_region_flux(regions)
    type(t_OhhelpRegionSet), intent(inout) :: regions

    if (.not. regions%active(1)) return
    if (.not. regions%flux(1)%enabled) return

    call reduce_region_flux_array(regions%flux(1)%n_d, regions%flux(2)%n_d)
    call reduce_region_flux_array(regions%flux(1)%rho_q, regions%flux(2)%rho_q)
    call reduce_region_flux_array(regions%flux(1)%solid_volume_fraction, regions%flux(2)%solid_volume_fraction)
    call reduce_region_flux_array(regions%flux(1)%gamma_x, regions%flux(2)%gamma_x)
    call reduce_region_flux_array(regions%flux(1)%gamma_y, regions%flux(2)%gamma_y)
    call reduce_region_flux_array(regions%flux(1)%gamma_z, regions%flux(2)%gamma_z)
    call reduce_region_flux_array(regions%flux(1)%charge_gamma_x, regions%flux(2)%charge_gamma_x)
    call reduce_region_flux_array(regions%flux(1)%charge_gamma_y, regions%flux(2)%charge_gamma_y)
    call reduce_region_flux_array(regions%flux(1)%charge_gamma_z, regions%flux(2)%charge_gamma_z)
    call reduce_region_flux_array(regions%flux(1)%volume_gamma_x, regions%flux(2)%volume_gamma_x)
    call reduce_region_flux_array(regions%flux(1)%volume_gamma_y, regions%flux(2)%volume_gamma_y)
    call reduce_region_flux_array(regions%flux(1)%volume_gamma_z, regions%flux(2)%volume_gamma_z)
    call reduce_region_flux_array(regions%flux(1)%generated_count, regions%flux(2)%generated_count)
    call reduce_region_flux_array(regions%flux(1)%generated_charge, regions%flux(2)%generated_charge)
    call reduce_region_flux_array(regions%flux(1)%generated_volume, regions%flux(2)%generated_volume)
    call reduce_region_flux_array(regions%flux(1)%impact_count, regions%flux(2)%impact_count)
    call reduce_region_flux_array(regions%flux(1)%impact_charge, regions%flux(2)%impact_charge)
    call reduce_region_flux_array(regions%flux(1)%impact_volume, regions%flux(2)%impact_volume)
    call reduce_region_flux_array(regions%flux(1)%impact_speed, regions%flux(2)%impact_speed)
  end subroutine reduce_ohhelp_region_flux

  subroutine scatter_ohhelp_region_flux(regions, target, include_ghost)
    type(t_OhhelpRegionSet), intent(in) :: regions
    type(t_FluxAccumulator), intent(inout) :: target
    logical, intent(in), optional :: include_ghost
    integer :: region
    integer :: local_cell
    integer :: local_ncell
    integer :: global_ncell
    integer :: isize
    integer :: source_slot
    integer :: target_slot
    integer :: local_cell_index(3)
    integer :: global_cell(3)
    integer :: cell_offset(3)
    logical :: with_ghost

    if (.not. target%enabled) return
    with_ghost = .false.
    if (present(include_ghost)) with_ghost = include_ghost

    do region = 1, 2
      if (.not. regions%active(region)) cycle
      associate (source => regions%flux(region))
        if (.not. source%enabled) cycle
        if (source%nsize /= target%nsize) error stop "OhHelp region flux nsize does not match target"
        if (any(regions%decomp(region)%global_shape /= target%grid_shape)) then
          error stop "OhHelp region flux target grid shape does not match decomposition"
        end if
        cell_offset = nint((source%lower - target%lower) / target%spacing)
        local_ncell = product(source%grid_shape)
        global_ncell = product(target%grid_shape)
        do isize = 1, max(1, source%nsize)
          do local_cell = 1, local_ncell
            local_cell_index = cell_from_linear_index(local_cell, source%grid_shape)
            global_cell = cell_offset + local_cell_index
            if (.not. with_ghost .and. .not. cell_is_local(global_cell, regions%decomp(region))) cycle
            target_slot = linear_cell_index(global_cell, target%grid_shape)
            if (target_slot <= 0) cycle
            source_slot = local_cell + (isize - 1) * local_ncell
            target_slot = target_slot + (isize - 1) * global_ncell
            call add_flux_slot(target, target_slot, source, source_slot)
          end do
        end do
      end associate
    end do
  end subroutine scatter_ohhelp_region_flux

  subroutine clear_region_inputs(regions, ps)
    type(t_OhhelpRegionSet), intent(inout) :: regions
    integer, intent(in) :: ps

    regions%field_grid(ps) = t_FieldGrid()
    regions%charging_table(ps) = t_ChargingTable()
    call destroy_flux_accumulator(regions%flux(ps))
    call destroy_finbound_geometry(regions%finbound_geometry(ps))
  end subroutine clear_region_inputs

  subroutine broadcast_region_array(primary, secondary)
    real(dp), allocatable, intent(inout) :: primary(:)
    real(dp), allocatable, intent(inout) :: secondary(:)
    real(dp) :: empty(0)

    if (allocated(primary) .and. allocated(secondary)) then
      call ohhelp_broadcast_real(primary, secondary)
    else if (allocated(primary)) then
      call ohhelp_broadcast_real(primary, empty)
    else if (allocated(secondary)) then
      call ohhelp_broadcast_real(empty, secondary)
    end if
  end subroutine broadcast_region_array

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

  subroutine add_flux_slot(target, target_slot, source, source_slot)
    type(t_FluxAccumulator), intent(inout) :: target
    integer, intent(in) :: target_slot
    type(t_FluxAccumulator), intent(in) :: source
    integer, intent(in) :: source_slot

    if (allocated(target%n_d) .and. allocated(source%n_d)) then
      target%n_d(target_slot) = target%n_d(target_slot) + source%n_d(source_slot)
    end if
    if (allocated(target%rho_q) .and. allocated(source%rho_q)) then
      target%rho_q(target_slot) = target%rho_q(target_slot) + source%rho_q(source_slot)
    end if
    if (allocated(target%solid_volume_fraction) .and. allocated(source%solid_volume_fraction)) then
      target%solid_volume_fraction(target_slot) = target%solid_volume_fraction(target_slot) + &
        source%solid_volume_fraction(source_slot)
    end if
    if (allocated(target%gamma_x) .and. allocated(source%gamma_x)) then
      target%gamma_x(target_slot) = target%gamma_x(target_slot) + source%gamma_x(source_slot)
    end if
    if (allocated(target%gamma_y) .and. allocated(source%gamma_y)) then
      target%gamma_y(target_slot) = target%gamma_y(target_slot) + source%gamma_y(source_slot)
    end if
    if (allocated(target%gamma_z) .and. allocated(source%gamma_z)) then
      target%gamma_z(target_slot) = target%gamma_z(target_slot) + source%gamma_z(source_slot)
    end if
    if (allocated(target%charge_gamma_x) .and. allocated(source%charge_gamma_x)) then
      target%charge_gamma_x(target_slot) = target%charge_gamma_x(target_slot) + source%charge_gamma_x(source_slot)
    end if
    if (allocated(target%charge_gamma_y) .and. allocated(source%charge_gamma_y)) then
      target%charge_gamma_y(target_slot) = target%charge_gamma_y(target_slot) + source%charge_gamma_y(source_slot)
    end if
    if (allocated(target%charge_gamma_z) .and. allocated(source%charge_gamma_z)) then
      target%charge_gamma_z(target_slot) = target%charge_gamma_z(target_slot) + source%charge_gamma_z(source_slot)
    end if
    if (allocated(target%volume_gamma_x) .and. allocated(source%volume_gamma_x)) then
      target%volume_gamma_x(target_slot) = target%volume_gamma_x(target_slot) + source%volume_gamma_x(source_slot)
    end if
    if (allocated(target%volume_gamma_y) .and. allocated(source%volume_gamma_y)) then
      target%volume_gamma_y(target_slot) = target%volume_gamma_y(target_slot) + source%volume_gamma_y(source_slot)
    end if
    if (allocated(target%volume_gamma_z) .and. allocated(source%volume_gamma_z)) then
      target%volume_gamma_z(target_slot) = target%volume_gamma_z(target_slot) + source%volume_gamma_z(source_slot)
    end if
    if (allocated(target%generated_count) .and. allocated(source%generated_count)) then
      target%generated_count(target_slot) = target%generated_count(target_slot) + source%generated_count(source_slot)
    end if
    if (allocated(target%generated_charge) .and. allocated(source%generated_charge)) then
      target%generated_charge(target_slot) = target%generated_charge(target_slot) + source%generated_charge(source_slot)
    end if
    if (allocated(target%generated_volume) .and. allocated(source%generated_volume)) then
      target%generated_volume(target_slot) = target%generated_volume(target_slot) + source%generated_volume(source_slot)
    end if
    if (allocated(target%impact_count) .and. allocated(source%impact_count)) then
      target%impact_count(target_slot) = target%impact_count(target_slot) + source%impact_count(source_slot)
    end if
    if (allocated(target%impact_charge) .and. allocated(source%impact_charge)) then
      target%impact_charge(target_slot) = target%impact_charge(target_slot) + source%impact_charge(source_slot)
    end if
    if (allocated(target%impact_volume) .and. allocated(source%impact_volume)) then
      target%impact_volume(target_slot) = target%impact_volume(target_slot) + source%impact_volume(source_slot)
    end if
    if (allocated(target%impact_speed) .and. allocated(source%impact_speed)) then
      target%impact_speed(target_slot) = target%impact_speed(target_slot) + source%impact_speed(source_slot)
    end if
  end subroutine add_flux_slot
end module drift_ohhelp_regions
