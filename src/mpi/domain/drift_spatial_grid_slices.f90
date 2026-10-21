module drift_spatial_grid_slices
  use drift_domain_decomposition, only: global_cell_from_local_index, linear_cell_index, t_SpatialDecomposition
  use drift_flux_accumulator_ops, only: allocate_flux_storage, copy_flux_slot_values
  use drift_kinds, only: dp
  use drift_simulation_accumulators, only: destroy_flux_accumulator
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator
  implicit none
  private

  public :: slice_charging_table_spatial
  public :: copy_field_grid_geometry
  public :: slice_field_grid_spatial
  public :: slice_flux_accumulator_spatial

contains

  subroutine copy_field_grid_geometry(source, target)
    type(t_FieldGrid), intent(in) :: source
    type(t_FieldGrid), intent(inout) :: target

    call reset_field_grid(target)
    if (.not. source%enabled) return
    target%enabled = .true.
    target%shape = source%shape
    target%lower = source%lower
    target%spacing = source%spacing
    target%electric_x_offset = source%electric_x_offset
    target%electric_y_offset = source%electric_y_offset
    target%electric_z_offset = source%electric_z_offset
    target%ohhelp_layout = .false.
    target%ohhelp_lower = [0, 0, 0]
    target%ohhelp_upper = [-1, -1, -1]
  end subroutine copy_field_grid_geometry

  subroutine slice_field_grid_spatial(source, decomp, target, include_ghost)
    type(t_FieldGrid), intent(in) :: source
    type(t_SpatialDecomposition), intent(in) :: decomp
    type(t_FieldGrid), intent(inout) :: target
    logical, intent(in), optional :: include_ghost
    integer :: lower(3)
    integer :: upper(3)
    integer :: extent(3)
    integer :: local_cell
    integer :: global_cell(3)
    integer :: global_slot
    logical :: with_ghost

    call reset_field_grid(target)
    if (.not. source%enabled) return
    call spatial_extent(decomp, with_ghost, lower, upper, extent, include_ghost)
    if (any(source%shape /= decomp%global_shape)) error stop "field grid shape does not match spatial decomposition"
    if (any(extent <= 0)) return

    target%enabled = .true.
    target%shape = extent
    target%lower = source%lower + real(lower - 1, dp) * source%spacing
    target%spacing = source%spacing
    target%electric_x_offset = source%electric_x_offset
    target%electric_y_offset = source%electric_y_offset
    target%electric_z_offset = source%electric_z_offset
    allocate (target%electric_x(product(extent)), target%electric_y(product(extent)), target%electric_z(product(extent)))
    do local_cell = 1, product(extent)
      global_cell = global_cell_from_local_index(local_cell, decomp, include_ghost=with_ghost)
      global_slot = linear_cell_index(global_cell, source%shape)
      target%electric_x(local_cell) = source%electric_x(global_slot)
      target%electric_y(local_cell) = source%electric_y(global_slot)
      target%electric_z(local_cell) = source%electric_z(global_slot)
    end do
  end subroutine slice_field_grid_spatial

  subroutine slice_charging_table_spatial(source, decomp, target, include_ghost)
    type(t_ChargingTable), intent(in) :: source
    type(t_SpatialDecomposition), intent(in) :: decomp
    type(t_ChargingTable), intent(inout) :: target
    logical, intent(in), optional :: include_ghost
    integer :: lower(3)
    integer :: upper(3)
    integer :: extent(3)
    integer :: local_cell
    integer :: global_cell(3)
    integer :: global_slot
    integer :: local_ncell
    integer :: global_ncell
    integer :: isize
    logical :: with_ghost

    call reset_charging_table(target)
    if (.not. source%enabled) return
    call spatial_extent(decomp, with_ghost, lower, upper, extent, include_ghost)
    if (any(source%shape /= decomp%global_shape)) error stop "charging table shape does not match spatial decomposition"
    if (any(extent <= 0)) return

    target%enabled = .true.
    target%shape = extent
    target%nsize = source%nsize
    target%lower = source%lower + real(lower - 1, dp) * source%spacing
    target%spacing = source%spacing
    local_ncell = product(extent)
    global_ncell = product(source%shape)
    allocate (target%psi_eq(local_ncell * max(1, source%nsize)), target%tau_q(local_ncell * max(1, source%nsize)))
    if (allocated(source%currents)) then
      target%psi_grid = source%psi_grid
      allocate (target%currents(local_ncell, size(source%currents, 2), size(source%currents, 3)))
      do local_cell = 1, local_ncell
        global_cell = global_cell_from_local_index(local_cell, decomp, include_ghost=with_ghost)
        global_slot = linear_cell_index(global_cell, source%shape)
        target%currents(local_cell, :, :) = source%currents(global_slot, :, :)
      end do
    end if
    if (allocated(source%equilibrium_status) .or. allocated(source%currents)) then
      allocate (target%equilibrium_status(local_ncell))
      target%equilibrium_status = 0.0_dp
      if (allocated(source%equilibrium_status)) then
        do local_cell = 1, local_ncell
          global_cell = global_cell_from_local_index(local_cell, decomp, include_ghost=with_ghost)
          global_slot = linear_cell_index(global_cell, source%shape)
          target%equilibrium_status(local_cell) = source%equilibrium_status(global_slot)
        end do
      end if
    end if
    do isize = 1, max(1, source%nsize)
      do local_cell = 1, local_ncell
        global_cell = global_cell_from_local_index(local_cell, decomp, include_ghost=with_ghost)
        global_slot = linear_cell_index(global_cell, source%shape)
        target%psi_eq(local_cell + (isize - 1) * local_ncell) = source%psi_eq(global_slot + (isize - 1) * global_ncell)
        target%tau_q(local_cell + (isize - 1) * local_ncell) = source%tau_q(global_slot + (isize - 1) * global_ncell)
      end do
    end do
  end subroutine slice_charging_table_spatial

  subroutine slice_flux_accumulator_spatial(source, decomp, target, include_ghost)
    type(t_FluxAccumulator), intent(in) :: source
    type(t_SpatialDecomposition), intent(in) :: decomp
    type(t_FluxAccumulator), intent(inout) :: target
    logical, intent(in), optional :: include_ghost
    integer :: lower(3)
    integer :: upper(3)
    integer :: extent(3)
    integer :: local_ncell
    integer :: total_ncell
    integer :: local_cell
    integer :: global_cell(3)
    integer :: global_slot
    integer :: local_slot
    integer :: isize
    logical :: with_ghost

    call destroy_flux_accumulator(target)
    if (.not. source%enabled) return
    call spatial_extent(decomp, with_ghost, lower, upper, extent, include_ghost)
    if (any(source%grid_shape /= decomp%global_shape)) error stop "flux grid shape does not match spatial decomposition"
    if (any(extent <= 0)) return

    target%enabled = .true.
    target%grid_shape = extent
    target%nsize = source%nsize
    target%lower = source%lower + real(lower - 1, dp) * source%spacing
    target%spacing = source%spacing
    target%upper = target%lower + target%spacing * real(extent, dp)
    target%cell_volume = source%cell_volume
    target%charge_from_equilibrium = source%charge_from_equilibrium
    if (allocated(source%size_radius)) then
      allocate (target%size_radius(size(source%size_radius)))
      target%size_radius = source%size_radius
    end if
    target%record_count = source%record_count
    target%max_records = source%max_records
    if (allocated(source%record_step)) then
      allocate (target%record_step(size(source%record_step)))
      target%record_step = source%record_step
    end if

    local_ncell = product(extent)
    total_ncell = local_ncell * max(1, source%nsize)
    call allocate_flux_storage(target, total_ncell)
    if (allocated(source%equilibrium_charge)) then
      if (allocated(target%equilibrium_charge)) deallocate (target%equilibrium_charge)
      allocate (target%equilibrium_charge(total_ncell))
      target%equilibrium_charge = 0.0_dp
    end if
    do isize = 1, max(1, source%nsize)
      do local_cell = 1, local_ncell
        global_cell = global_cell_from_local_index(local_cell, decomp, include_ghost=with_ghost)
        global_slot = linear_cell_index(global_cell, source%grid_shape)
        local_slot = local_cell + (isize - 1) * local_ncell
        global_slot = global_slot + (isize - 1) * product(source%grid_shape)
        call copy_flux_slot_values(source, global_slot, target, local_slot)
      end do
    end do
  end subroutine slice_flux_accumulator_spatial

  subroutine spatial_extent(decomp, with_ghost, lower, upper, extent, include_ghost)
    type(t_SpatialDecomposition), intent(in) :: decomp
    logical, intent(out) :: with_ghost
    integer, intent(out) :: lower(3)
    integer, intent(out) :: upper(3)
    integer, intent(out) :: extent(3)
    logical, intent(in), optional :: include_ghost

    with_ghost = .false.
    if (present(include_ghost)) with_ghost = include_ghost
    if (with_ghost) then
      lower = decomp%ghost_lower
      upper = decomp%ghost_upper
    else
      lower = decomp%lower
      upper = decomp%upper
    end if
    extent = max(0, upper - lower + 1)
  end subroutine spatial_extent

  subroutine reset_field_grid(field_grid)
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
  end subroutine reset_field_grid

  subroutine reset_charging_table(table)
    type(t_ChargingTable), intent(inout) :: table

    table = t_ChargingTable()
  end subroutine reset_charging_table
end module drift_spatial_grid_slices
