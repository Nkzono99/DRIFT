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

  integer, parameter :: OHHELP_REGION_COUNT = 2
  integer, parameter :: OHHELP_PRIMARY = 1
  integer, parameter :: OHHELP_SECONDARY = 2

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
  end type t_OhhelpRegionSet

  public :: OHHELP_PRIMARY
  public :: OHHELP_REGION_COUNT
  public :: OHHELP_SECONDARY
  public :: t_OhhelpRegionSet
  public :: broadcast_ohhelp_region_grid_state
  public :: configure_ohhelp_region_decompositions
  public :: configure_ohhelp_region_particle_ranges
  public :: copy_ohhelp_primary_flux_to_local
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

    do ps = 1, OHHELP_REGION_COUNT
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

    do ps = 1, OHHELP_REGION_COUNT
      if (.not. regions%active(ps)) cycle
      if (field_grid%enabled) then
        call slice_field_grid_spatial(field_grid, regions%decomp(ps), regions%field_grid(ps), include_ghost=with_ghost)
      end if
      if (charging_table%enabled) then
        call slice_charging_table_spatial( &
          charging_table, regions%decomp(ps), regions%charging_table(ps), include_ghost=with_ghost &
        )
      end if
      if (flux%enabled) call slice_flux_accumulator_spatial(flux, regions%decomp(ps), regions%flux(ps), include_ghost=.false.)
      if (present(finbound_geometry)) call copy_finbound_geometry(finbound_geometry, regions%finbound_geometry(ps))
    end do
  end subroutine slice_ohhelp_region_inputs

  subroutine broadcast_ohhelp_region_grid_state(regions)
    type(t_OhhelpRegionSet), intent(inout) :: regions

    if (.not. regions%active(OHHELP_PRIMARY)) return
    call broadcast_region_array( &
      regions%field_grid(OHHELP_PRIMARY)%electric_x, regions%field_grid(OHHELP_SECONDARY)%electric_x &
    )
    call broadcast_region_array( &
      regions%field_grid(OHHELP_PRIMARY)%electric_y, regions%field_grid(OHHELP_SECONDARY)%electric_y &
    )
    call broadcast_region_array( &
      regions%field_grid(OHHELP_PRIMARY)%electric_z, regions%field_grid(OHHELP_SECONDARY)%electric_z &
    )
    call broadcast_region_array( &
      regions%charging_table(OHHELP_PRIMARY)%psi_eq, regions%charging_table(OHHELP_SECONDARY)%psi_eq &
    )
    call broadcast_region_array( &
      regions%charging_table(OHHELP_PRIMARY)%tau_q, regions%charging_table(OHHELP_SECONDARY)%tau_q &
    )
  end subroutine broadcast_ohhelp_region_grid_state

  subroutine reduce_ohhelp_region_flux(regions)
    type(t_OhhelpRegionSet), intent(inout) :: regions

    if (.not. regions%active(OHHELP_PRIMARY)) return
    if (.not. regions%flux(OHHELP_PRIMARY)%enabled) return

    call reduce_region_flux_array(regions%flux(OHHELP_PRIMARY)%n_d, regions%flux(OHHELP_SECONDARY)%n_d)
    call reduce_region_flux_array(regions%flux(OHHELP_PRIMARY)%rho_q, regions%flux(OHHELP_SECONDARY)%rho_q)
    call reduce_region_flux_array( &
      regions%flux(OHHELP_PRIMARY)%solid_volume_fraction, regions%flux(OHHELP_SECONDARY)%solid_volume_fraction &
    )
    call reduce_region_flux_array(regions%flux(OHHELP_PRIMARY)%gamma_x, regions%flux(OHHELP_SECONDARY)%gamma_x)
    call reduce_region_flux_array(regions%flux(OHHELP_PRIMARY)%gamma_y, regions%flux(OHHELP_SECONDARY)%gamma_y)
    call reduce_region_flux_array(regions%flux(OHHELP_PRIMARY)%gamma_z, regions%flux(OHHELP_SECONDARY)%gamma_z)
    call reduce_region_flux_array( &
      regions%flux(OHHELP_PRIMARY)%charge_gamma_x, regions%flux(OHHELP_SECONDARY)%charge_gamma_x &
    )
    call reduce_region_flux_array( &
      regions%flux(OHHELP_PRIMARY)%charge_gamma_y, regions%flux(OHHELP_SECONDARY)%charge_gamma_y &
    )
    call reduce_region_flux_array( &
      regions%flux(OHHELP_PRIMARY)%charge_gamma_z, regions%flux(OHHELP_SECONDARY)%charge_gamma_z &
    )
    call reduce_region_flux_array( &
      regions%flux(OHHELP_PRIMARY)%volume_gamma_x, regions%flux(OHHELP_SECONDARY)%volume_gamma_x &
    )
    call reduce_region_flux_array( &
      regions%flux(OHHELP_PRIMARY)%volume_gamma_y, regions%flux(OHHELP_SECONDARY)%volume_gamma_y &
    )
    call reduce_region_flux_array( &
      regions%flux(OHHELP_PRIMARY)%volume_gamma_z, regions%flux(OHHELP_SECONDARY)%volume_gamma_z &
    )
    call reduce_region_flux_array( &
      regions%flux(OHHELP_PRIMARY)%generated_count, regions%flux(OHHELP_SECONDARY)%generated_count &
    )
    call reduce_region_flux_array( &
      regions%flux(OHHELP_PRIMARY)%generated_charge, regions%flux(OHHELP_SECONDARY)%generated_charge &
    )
    call reduce_region_flux_array( &
      regions%flux(OHHELP_PRIMARY)%generated_volume, regions%flux(OHHELP_SECONDARY)%generated_volume &
    )
    call reduce_region_flux_array( &
      regions%flux(OHHELP_PRIMARY)%impact_count, regions%flux(OHHELP_SECONDARY)%impact_count &
    )
    call reduce_region_flux_array( &
      regions%flux(OHHELP_PRIMARY)%impact_charge, regions%flux(OHHELP_SECONDARY)%impact_charge &
    )
    call reduce_region_flux_array( &
      regions%flux(OHHELP_PRIMARY)%impact_volume, regions%flux(OHHELP_SECONDARY)%impact_volume &
    )
    call reduce_region_flux_array( &
      regions%flux(OHHELP_PRIMARY)%impact_speed, regions%flux(OHHELP_SECONDARY)%impact_speed &
    )
    call clear_flux_values(regions%flux(OHHELP_SECONDARY))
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

    do region = 1, OHHELP_REGION_COUNT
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
      call copy_flux_arrays(source, target)
    end associate
  end subroutine copy_ohhelp_primary_flux_to_local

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

  subroutine copy_flux_arrays(source, target)
    type(t_FluxAccumulator), intent(in) :: source
    type(t_FluxAccumulator), intent(inout) :: target

    if (allocated(target%n_d) .and. allocated(source%n_d)) target%n_d = source%n_d
    if (allocated(target%rho_q) .and. allocated(source%rho_q)) target%rho_q = source%rho_q
    if (allocated(target%solid_volume_fraction) .and. allocated(source%solid_volume_fraction)) then
      target%solid_volume_fraction = source%solid_volume_fraction
    end if
    if (allocated(target%gamma_x) .and. allocated(source%gamma_x)) target%gamma_x = source%gamma_x
    if (allocated(target%gamma_y) .and. allocated(source%gamma_y)) target%gamma_y = source%gamma_y
    if (allocated(target%gamma_z) .and. allocated(source%gamma_z)) target%gamma_z = source%gamma_z
    if (allocated(target%charge_gamma_x) .and. allocated(source%charge_gamma_x)) then
      target%charge_gamma_x = source%charge_gamma_x
    end if
    if (allocated(target%charge_gamma_y) .and. allocated(source%charge_gamma_y)) then
      target%charge_gamma_y = source%charge_gamma_y
    end if
    if (allocated(target%charge_gamma_z) .and. allocated(source%charge_gamma_z)) then
      target%charge_gamma_z = source%charge_gamma_z
    end if
    if (allocated(target%volume_gamma_x) .and. allocated(source%volume_gamma_x)) then
      target%volume_gamma_x = source%volume_gamma_x
    end if
    if (allocated(target%volume_gamma_y) .and. allocated(source%volume_gamma_y)) then
      target%volume_gamma_y = source%volume_gamma_y
    end if
    if (allocated(target%volume_gamma_z) .and. allocated(source%volume_gamma_z)) then
      target%volume_gamma_z = source%volume_gamma_z
    end if
    if (allocated(target%generated_count) .and. allocated(source%generated_count)) then
      target%generated_count = source%generated_count
    end if
    if (allocated(target%generated_charge) .and. allocated(source%generated_charge)) then
      target%generated_charge = source%generated_charge
    end if
    if (allocated(target%generated_volume) .and. allocated(source%generated_volume)) then
      target%generated_volume = source%generated_volume
    end if
    if (allocated(target%impact_count) .and. allocated(source%impact_count)) target%impact_count = source%impact_count
    if (allocated(target%impact_charge) .and. allocated(source%impact_charge)) target%impact_charge = source%impact_charge
    if (allocated(target%impact_volume) .and. allocated(source%impact_volume)) target%impact_volume = source%impact_volume
    if (allocated(target%impact_speed) .and. allocated(source%impact_speed)) target%impact_speed = source%impact_speed
  end subroutine copy_flux_arrays

  subroutine clear_flux_values(flux)
    type(t_FluxAccumulator), intent(inout) :: flux

    if (.not. flux%enabled) return
    if (allocated(flux%n_d)) flux%n_d = 0.0_dp
    if (allocated(flux%rho_q)) flux%rho_q = 0.0_dp
    if (allocated(flux%solid_volume_fraction)) flux%solid_volume_fraction = 0.0_dp
    if (allocated(flux%gamma_x)) flux%gamma_x = 0.0_dp
    if (allocated(flux%gamma_y)) flux%gamma_y = 0.0_dp
    if (allocated(flux%gamma_z)) flux%gamma_z = 0.0_dp
    if (allocated(flux%charge_gamma_x)) flux%charge_gamma_x = 0.0_dp
    if (allocated(flux%charge_gamma_y)) flux%charge_gamma_y = 0.0_dp
    if (allocated(flux%charge_gamma_z)) flux%charge_gamma_z = 0.0_dp
    if (allocated(flux%volume_gamma_x)) flux%volume_gamma_x = 0.0_dp
    if (allocated(flux%volume_gamma_y)) flux%volume_gamma_y = 0.0_dp
    if (allocated(flux%volume_gamma_z)) flux%volume_gamma_z = 0.0_dp
    if (allocated(flux%generated_count)) flux%generated_count = 0.0_dp
    if (allocated(flux%generated_charge)) flux%generated_charge = 0.0_dp
    if (allocated(flux%generated_volume)) flux%generated_volume = 0.0_dp
    if (allocated(flux%impact_count)) flux%impact_count = 0.0_dp
    if (allocated(flux%impact_charge)) flux%impact_charge = 0.0_dp
    if (allocated(flux%impact_volume)) flux%impact_volume = 0.0_dp
    if (allocated(flux%impact_speed)) flux%impact_speed = 0.0_dp
  end subroutine clear_flux_values
end module drift_ohhelp_regions
