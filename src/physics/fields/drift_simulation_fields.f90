module drift_simulation_fields
  use drift_field, only: t_UniformField
  use drift_kinds, only: dp
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid
  implicit none
  private
  public :: electric_at, electric_at_grid_coordinate, electric_at_ohhelp_grid_coordinate
  public :: charging_values_at, charging_values_at_grid_coordinate, charging_values_at_ohhelp_grid_coordinate
  public :: charging_current_curve_at, charging_status_at

contains

  subroutine charging_current_curve_at(table, position, curve, status)
    type(t_ChargingTable), intent(in) :: table
    real(dp), intent(in) :: position(3)
    real(dp), intent(out) :: curve(:, :), status
    integer :: i0(3), i1(3), index3(3), ix, iy, iz, cell
    real(dp) :: frac(3), weight
    curve = 0.0_dp
    status = 0.0_dp
    call interpolation_bounds(table%shape, table%lower, table%spacing, position, i0, i1, frac)
    do iz = 0, 1
      index3(3) = merge(i1(3), i0(3), iz == 1)
      do iy = 0, 1
        index3(2) = merge(i1(2), i0(2), iy == 1)
        do ix = 0, 1
          index3(1) = merge(i1(1), i0(1), ix == 1)
          weight = interpolation_weight(frac, ix, iy, iz)
          if (weight <= 0.0_dp) cycle
          cell = linear_cell(table%shape, index3)
          curve = curve + weight*table%currents(cell, :, :)
          if (allocated(table%equilibrium_status)) status = max(status, table%equilibrium_status(cell))
        end do
      end do
    end do
  end subroutine charging_current_curve_at

  !> Largest equilibrium_status among the interpolation nodes that carry weight (0 when absent).
  real(dp) function charging_status_at(table, position) result(status)
    type(t_ChargingTable), intent(in) :: table
    real(dp), intent(in) :: position(3)
    integer :: i0(3), i1(3), index3(3), ix, iy, iz
    real(dp) :: frac(3)
    status = 0.0_dp
    if (.not. allocated(table%equilibrium_status)) return
    call interpolation_bounds(table%shape, table%lower, table%spacing, position, i0, i1, frac)
    do iz = 0, 1
      index3(3) = merge(i1(3), i0(3), iz == 1)
      do iy = 0, 1
        index3(2) = merge(i1(2), i0(2), iy == 1)
        do ix = 0, 1
          index3(1) = merge(i1(1), i0(1), ix == 1)
          if (interpolation_weight(frac, ix, iy, iz) <= 0.0_dp) cycle
          status = max(status, table%equilibrium_status(linear_cell(table%shape, index3)))
        end do
      end do
    end do
  end function charging_status_at

  subroutine charging_values_at(charging_table, position, size_bin, psi_eq, tau_q)
    type(t_ChargingTable), intent(in) :: charging_table
    real(dp), intent(in) :: position(3)
    integer, intent(in) :: size_bin
    real(dp), intent(out) :: psi_eq
    real(dp), intent(out) :: tau_q
    integer :: size_index

    psi_eq = 0.0_dp
    tau_q = 0.0_dp
    if (.not. charging_table%enabled) return
    size_index = max(1, min(charging_table%nsize, size_bin + 1))
    if (charging_table%ohhelp_layout .and. allocated(charging_table%charging_ohhelp)) then
      call interpolate_ohhelp_charging_table(charging_table, position, size_index, psi_eq, tau_q)
    else
      psi_eq = interpolate_table_size_slice( &
        charging_table%psi_eq, charging_table%shape, charging_table%lower, charging_table%spacing, size_index, position &
      )
      tau_q = interpolate_table_size_slice( &
        charging_table%tau_q, charging_table%shape, charging_table%lower, charging_table%spacing, size_index, position &
      )
    end if
  end subroutine charging_values_at

  subroutine charging_values_at_grid_coordinate(charging_table, reference_grid, coordinate, size_bin, psi_eq, tau_q)
    type(t_ChargingTable), intent(in) :: charging_table
    type(t_FieldGrid), intent(in) :: reference_grid
    real(dp), intent(in) :: coordinate(3)
    integer, intent(in) :: size_bin
    real(dp), intent(out) :: psi_eq
    real(dp), intent(out) :: tau_q
    integer :: size_index
    real(dp) :: table_coordinate(3)

    psi_eq = 0.0_dp
    tau_q = 0.0_dp
    if (.not. charging_table%enabled) return
    size_index = max(1, min(charging_table%nsize, size_bin + 1))
    table_coordinate = coordinate_on_target_grid( &
      reference_grid%lower, reference_grid%spacing, charging_table%lower, charging_table%spacing, coordinate &
    )
    if (charging_table%ohhelp_layout .and. allocated(charging_table%charging_ohhelp)) then
      call interpolate_ohhelp_charging_table_coordinate(charging_table, table_coordinate, size_index, psi_eq, tau_q)
    else
      psi_eq = interpolate_table_size_slice_coordinate(charging_table%psi_eq, charging_table%shape, size_index, table_coordinate)
      tau_q = interpolate_table_size_slice_coordinate(charging_table%tau_q, charging_table%shape, size_index, table_coordinate)
    end if
  end subroutine charging_values_at_grid_coordinate

  subroutine charging_values_at_ohhelp_grid_coordinate(charging_table, reference_grid, coordinate, size_bin, psi_eq, tau_q)
    type(t_ChargingTable), intent(in) :: charging_table
    type(t_FieldGrid), intent(in) :: reference_grid
    real(dp), intent(in) :: coordinate(3)
    integer, intent(in) :: size_bin
    real(dp), intent(out) :: psi_eq
    real(dp), intent(out) :: tau_q
    integer :: size_index
    real(dp) :: table_coordinate(3)

    psi_eq = 0.0_dp
    tau_q = 0.0_dp
    if (.not. charging_table%enabled) return
    if (.not. charging_table%ohhelp_layout .or. .not. allocated(charging_table%charging_ohhelp)) then
      error stop "OhHelp charging interpolation requires OhHelp layout"
    end if

    size_index = max(1, min(charging_table%nsize, size_bin + 1))
    table_coordinate = coordinate_on_target_grid( &
      reference_grid%lower, reference_grid%spacing, charging_table%lower, charging_table%spacing, coordinate &
    )
    call interpolate_ohhelp_charging_table_coordinate(charging_table, table_coordinate, size_index, psi_eq, tau_q)
  end subroutine charging_values_at_ohhelp_grid_coordinate

  function electric_at(uniform_field, field_grid, position) result(electric)
    type(t_UniformField), intent(in) :: uniform_field
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: position(3)
    real(dp) :: electric(3)

    if (field_grid%enabled) then
      electric = interpolate_field_grid(field_grid, position)
    else
      electric = uniform_field%electric
    end if
  end function electric_at

  function electric_at_grid_coordinate(uniform_field, field_grid, reference_grid, coordinate) result(electric)
    type(t_UniformField), intent(in) :: uniform_field
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_FieldGrid), intent(in) :: reference_grid
    real(dp), intent(in) :: coordinate(3)
    real(dp) :: electric(3)
    real(dp) :: component_lower(3)
    real(dp) :: component_coordinate(3)

    if (.not. field_grid%enabled) then
      electric = uniform_field%electric
      return
    end if

    component_lower = field_grid%lower + field_grid%electric_x_offset
    component_coordinate = coordinate_on_target_grid(reference_grid%lower, reference_grid%spacing, component_lower, &
      field_grid%spacing, coordinate)
    electric(1) = field_component_at_coordinate(field_grid, 1, field_grid%electric_x, component_coordinate)
    component_lower = field_grid%lower + field_grid%electric_y_offset
    component_coordinate = coordinate_on_target_grid(reference_grid%lower, reference_grid%spacing, component_lower, &
      field_grid%spacing, coordinate)
    electric(2) = field_component_at_coordinate(field_grid, 2, field_grid%electric_y, component_coordinate)
    component_lower = field_grid%lower + field_grid%electric_z_offset
    component_coordinate = coordinate_on_target_grid(reference_grid%lower, reference_grid%spacing, component_lower, &
      field_grid%spacing, coordinate)
    electric(3) = field_component_at_coordinate(field_grid, 3, field_grid%electric_z, component_coordinate)
  end function electric_at_grid_coordinate

  function electric_at_ohhelp_grid_coordinate(uniform_field, field_grid, reference_grid, coordinate) result(electric)
    type(t_UniformField), intent(in) :: uniform_field
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_FieldGrid), intent(in) :: reference_grid
    real(dp), intent(in) :: coordinate(3)
    real(dp) :: electric(3)
    real(dp) :: component_lower(3)
    real(dp) :: component_coordinate(3)

    if (.not. field_grid%enabled) then
      electric = uniform_field%electric
      return
    end if
    if (.not. field_grid%ohhelp_layout .or. .not. allocated(field_grid%electric_ohhelp)) then
      error stop "OhHelp field interpolation requires OhHelp layout"
    end if

    component_lower = field_grid%lower + field_grid%electric_x_offset
    component_coordinate = coordinate_on_target_grid(reference_grid%lower, reference_grid%spacing, component_lower, &
      field_grid%spacing, coordinate)
    electric(1) = interpolate_ohhelp_field_component_coordinate(field_grid, 1, component_coordinate)
    component_lower = field_grid%lower + field_grid%electric_y_offset
    component_coordinate = coordinate_on_target_grid(reference_grid%lower, reference_grid%spacing, component_lower, &
      field_grid%spacing, coordinate)
    electric(2) = interpolate_ohhelp_field_component_coordinate(field_grid, 2, component_coordinate)
    component_lower = field_grid%lower + field_grid%electric_z_offset
    component_coordinate = coordinate_on_target_grid(reference_grid%lower, reference_grid%spacing, component_lower, &
      field_grid%spacing, coordinate)
    electric(3) = interpolate_ohhelp_field_component_coordinate(field_grid, 3, component_coordinate)
  end function electric_at_ohhelp_grid_coordinate

  function field_component_at_coordinate(field_grid, component, flat_values, coordinate) result(value)
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: component
    real(dp), allocatable, intent(in) :: flat_values(:)
    real(dp), intent(in) :: coordinate(3)
    real(dp) :: value

    if (field_grid%ohhelp_layout .and. allocated(field_grid%electric_ohhelp)) then
      value = interpolate_ohhelp_field_component_coordinate(field_grid, component, coordinate)
    else
      value = interpolate_flat_grid_coordinate(flat_values, field_grid%shape, coordinate)
    end if
  end function field_component_at_coordinate

  function interpolate_field_grid(field_grid, position) result(electric)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: position(3)
    real(dp) :: electric(3)
    real(dp) :: component_lower(3)

    if (.not. field_grid%enabled) then
      electric = 0.0_dp
      return
    end if

    if (field_grid%ohhelp_layout .and. allocated(field_grid%electric_ohhelp)) then
      component_lower = field_grid%lower + field_grid%electric_x_offset
      electric(1) = interpolate_ohhelp_field_component(field_grid, 1, component_lower, position)
      component_lower = field_grid%lower + field_grid%electric_y_offset
      electric(2) = interpolate_ohhelp_field_component(field_grid, 2, component_lower, position)
      component_lower = field_grid%lower + field_grid%electric_z_offset
      electric(3) = interpolate_ohhelp_field_component(field_grid, 3, component_lower, position)
    else
      component_lower = field_grid%lower + field_grid%electric_x_offset
      electric(1) = interpolate_flat_grid(field_grid%electric_x, field_grid%shape, component_lower, field_grid%spacing, position)
      component_lower = field_grid%lower + field_grid%electric_y_offset
      electric(2) = interpolate_flat_grid(field_grid%electric_y, field_grid%shape, component_lower, field_grid%spacing, position)
      component_lower = field_grid%lower + field_grid%electric_z_offset
      electric(3) = interpolate_flat_grid(field_grid%electric_z, field_grid%shape, component_lower, field_grid%spacing, position)
    end if
  end function interpolate_field_grid

  real(dp) function interpolate_ohhelp_field_component(field_grid, component, lower, position) result(value)
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: component
    real(dp), intent(in) :: lower(3)
    real(dp), intent(in) :: position(3)
    integer :: i0(3)
    integer :: i1(3)
    integer :: index3(3)
    integer :: ix
    integer :: iy
    integer :: iz
    real(dp) :: frac(3)
    real(dp) :: weight

    value = 0.0_dp
    if (component < lbound(field_grid%electric_ohhelp, 1) .or. component > ubound(field_grid%electric_ohhelp, 1)) return
    call interpolation_bounds(field_grid%shape, lower, field_grid%spacing, position, i0, i1, frac)
    do iz = 0, 1
      index3(3) = merge(i1(3), i0(3), iz == 1)
      do iy = 0, 1
        index3(2) = merge(i1(2), i0(2), iy == 1)
        do ix = 0, 1
          index3(1) = merge(i1(1), i0(1), ix == 1)
          weight = interpolation_weight(frac, ix, iy, iz)
          if (weight <= 0.0_dp) cycle
          value = value + weight * field_grid%electric_ohhelp( &
            component, field_grid%ohhelp_lower(1) + index3(1) - 1, &
            field_grid%ohhelp_lower(2) + index3(2) - 1, field_grid%ohhelp_lower(3) + index3(3) - 1 &
          )
        end do
      end do
    end do
  end function interpolate_ohhelp_field_component

  real(dp) function interpolate_ohhelp_field_component_coordinate(field_grid, component, coordinate) result(value)
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: component
    real(dp), intent(in) :: coordinate(3)
    integer :: i0(3)
    integer :: i1(3)
    integer :: index3(3)
    integer :: ix
    integer :: iy
    integer :: iz
    real(dp) :: frac(3)
    real(dp) :: weight

    value = 0.0_dp
    if (component < lbound(field_grid%electric_ohhelp, 1) .or. component > ubound(field_grid%electric_ohhelp, 1)) return
    call interpolation_bounds_coordinate(field_grid%shape, coordinate, i0, i1, frac)
    do iz = 0, 1
      index3(3) = merge(i1(3), i0(3), iz == 1)
      do iy = 0, 1
        index3(2) = merge(i1(2), i0(2), iy == 1)
        do ix = 0, 1
          index3(1) = merge(i1(1), i0(1), ix == 1)
          weight = interpolation_weight(frac, ix, iy, iz)
          if (weight <= 0.0_dp) cycle
          value = value + weight * field_grid%electric_ohhelp( &
            component, field_grid%ohhelp_lower(1) + index3(1) - 1, &
            field_grid%ohhelp_lower(2) + index3(2) - 1, field_grid%ohhelp_lower(3) + index3(3) - 1 &
          )
        end do
      end do
    end do
  end function interpolate_ohhelp_field_component_coordinate

  subroutine interpolate_ohhelp_charging_table(charging_table, position, size_index, psi_eq, tau_q)
    type(t_ChargingTable), intent(in) :: charging_table
    real(dp), intent(in) :: position(3)
    integer, intent(in) :: size_index
    real(dp), intent(out) :: psi_eq
    real(dp), intent(out) :: tau_q
    integer :: i0(3)
    integer :: i1(3)
    integer :: index3(3)
    integer :: ix
    integer :: iy
    integer :: iz
    real(dp) :: frac(3)
    real(dp) :: weight

    psi_eq = 0.0_dp
    tau_q = 0.0_dp
    if (size_index < 1 .or. size_index > charging_table%ohhelp_nspec) return
    call interpolation_bounds(charging_table%shape, charging_table%lower, charging_table%spacing, position, i0, i1, frac)
    do iz = 0, 1
      index3(3) = merge(i1(3), i0(3), iz == 1)
      do iy = 0, 1
        index3(2) = merge(i1(2), i0(2), iy == 1)
        do ix = 0, 1
          index3(1) = merge(i1(1), i0(1), ix == 1)
          weight = interpolation_weight(frac, ix, iy, iz)
          if (weight <= 0.0_dp) cycle
          psi_eq = psi_eq + weight * charging_table%charging_ohhelp( &
            size_index, charging_table%ohhelp_lower(1) + index3(1) - 1, &
            charging_table%ohhelp_lower(2) + index3(2) - 1, charging_table%ohhelp_lower(3) + index3(3) - 1 &
          )
          tau_q = tau_q + weight * charging_table%charging_ohhelp( &
            charging_table%ohhelp_nspec + size_index, charging_table%ohhelp_lower(1) + index3(1) - 1, &
            charging_table%ohhelp_lower(2) + index3(2) - 1, charging_table%ohhelp_lower(3) + index3(3) - 1 &
          )
        end do
      end do
    end do
  end subroutine interpolate_ohhelp_charging_table

  subroutine interpolate_ohhelp_charging_table_coordinate(charging_table, coordinate, size_index, psi_eq, tau_q)
    type(t_ChargingTable), intent(in) :: charging_table
    real(dp), intent(in) :: coordinate(3)
    integer, intent(in) :: size_index
    real(dp), intent(out) :: psi_eq
    real(dp), intent(out) :: tau_q
    integer :: i0(3)
    integer :: i1(3)
    integer :: index3(3)
    integer :: ix
    integer :: iy
    integer :: iz
    real(dp) :: frac(3)
    real(dp) :: weight

    psi_eq = 0.0_dp
    tau_q = 0.0_dp
    if (size_index < 1 .or. size_index > charging_table%ohhelp_nspec) return
    call interpolation_bounds_coordinate(charging_table%shape, coordinate, i0, i1, frac)
    do iz = 0, 1
      index3(3) = merge(i1(3), i0(3), iz == 1)
      do iy = 0, 1
        index3(2) = merge(i1(2), i0(2), iy == 1)
        do ix = 0, 1
          index3(1) = merge(i1(1), i0(1), ix == 1)
          weight = interpolation_weight(frac, ix, iy, iz)
          if (weight <= 0.0_dp) cycle
          psi_eq = psi_eq + weight * charging_table%charging_ohhelp( &
            size_index, charging_table%ohhelp_lower(1) + index3(1) - 1, &
            charging_table%ohhelp_lower(2) + index3(2) - 1, charging_table%ohhelp_lower(3) + index3(3) - 1 &
          )
          tau_q = tau_q + weight * charging_table%charging_ohhelp( &
            charging_table%ohhelp_nspec + size_index, charging_table%ohhelp_lower(1) + index3(1) - 1, &
            charging_table%ohhelp_lower(2) + index3(2) - 1, charging_table%ohhelp_lower(3) + index3(3) - 1 &
          )
        end do
      end do
    end do
  end subroutine interpolate_ohhelp_charging_table_coordinate

  real(dp) function interpolate_table_size_slice(values, shape, lower, spacing, size_index, position) result(value)
    real(dp), intent(in) :: values(:)
    integer, intent(in) :: shape(3)
    real(dp), intent(in) :: lower(3)
    real(dp), intent(in) :: spacing(3)
    integer, intent(in) :: size_index
    real(dp), intent(in) :: position(3)
    integer :: ncell
    integer :: cell
    integer :: slot
    integer :: i0(3)
    integer :: i1(3)
    integer :: index3(3)
    integer :: ix
    integer :: iy
    integer :: iz
    real(dp) :: frac(3)
    real(dp) :: weight

    value = 0.0_dp
    ncell = product(shape)
    if (ncell <= 0 .or. size(values) < ncell * size_index) return

    call interpolation_bounds(shape, lower, spacing, position, i0, i1, frac)
    do iz = 0, 1
      index3(3) = merge(i1(3), i0(3), iz == 1)
      do iy = 0, 1
        index3(2) = merge(i1(2), i0(2), iy == 1)
        do ix = 0, 1
          index3(1) = merge(i1(1), i0(1), ix == 1)
          weight = interpolation_weight(frac, ix, iy, iz)
          if (weight <= 0.0_dp) cycle
          cell = linear_cell(shape, index3)
          slot = cell + (size_index - 1) * ncell
          value = value + weight * values(slot)
        end do
      end do
    end do
  end function interpolate_table_size_slice

  real(dp) function interpolate_table_size_slice_coordinate(values, shape, size_index, coordinate) result(value)
    real(dp), intent(in) :: values(:)
    integer, intent(in) :: shape(3)
    integer, intent(in) :: size_index
    real(dp), intent(in) :: coordinate(3)
    integer :: ncell
    integer :: cell
    integer :: slot
    integer :: i0(3)
    integer :: i1(3)
    integer :: index3(3)
    integer :: ix
    integer :: iy
    integer :: iz
    real(dp) :: frac(3)
    real(dp) :: weight

    value = 0.0_dp
    ncell = product(shape)
    if (ncell <= 0 .or. size(values) < ncell * size_index) return

    call interpolation_bounds_coordinate(shape, coordinate, i0, i1, frac)
    do iz = 0, 1
      index3(3) = merge(i1(3), i0(3), iz == 1)
      do iy = 0, 1
        index3(2) = merge(i1(2), i0(2), iy == 1)
        do ix = 0, 1
          index3(1) = merge(i1(1), i0(1), ix == 1)
          weight = interpolation_weight(frac, ix, iy, iz)
          if (weight <= 0.0_dp) cycle
          cell = linear_cell(shape, index3)
          slot = cell + (size_index - 1) * ncell
          value = value + weight * values(slot)
        end do
      end do
    end do
  end function interpolate_table_size_slice_coordinate

  real(dp) function interpolate_flat_grid(values, shape, lower, spacing, position) result(value)
    real(dp), intent(in) :: values(:)
    integer, intent(in) :: shape(3)
    real(dp), intent(in) :: lower(3)
    real(dp), intent(in) :: spacing(3)
    real(dp), intent(in) :: position(3)
    integer :: i0(3)
    integer :: i1(3)
    integer :: index3(3)
    integer :: ix
    integer :: iy
    integer :: iz
    integer :: cell
    real(dp) :: frac(3)
    real(dp) :: weight

    value = 0.0_dp
    if (product(shape) <= 0 .or. size(values) < product(shape)) return

    call interpolation_bounds(shape, lower, spacing, position, i0, i1, frac)
    do iz = 0, 1
      index3(3) = merge(i1(3), i0(3), iz == 1)
      do iy = 0, 1
        index3(2) = merge(i1(2), i0(2), iy == 1)
        do ix = 0, 1
          index3(1) = merge(i1(1), i0(1), ix == 1)
          weight = interpolation_weight(frac, ix, iy, iz)
          if (weight <= 0.0_dp) cycle
          cell = linear_cell(shape, index3)
          value = value + weight * values(cell)
        end do
      end do
    end do
  end function interpolate_flat_grid

  real(dp) function interpolate_flat_grid_coordinate(values, shape, coordinate) result(value)
    real(dp), intent(in) :: values(:)
    integer, intent(in) :: shape(3)
    real(dp), intent(in) :: coordinate(3)
    integer :: i0(3)
    integer :: i1(3)
    integer :: index3(3)
    integer :: ix
    integer :: iy
    integer :: iz
    integer :: cell
    real(dp) :: frac(3)
    real(dp) :: weight

    value = 0.0_dp
    if (product(shape) <= 0 .or. size(values) < product(shape)) return

    call interpolation_bounds_coordinate(shape, coordinate, i0, i1, frac)
    do iz = 0, 1
      index3(3) = merge(i1(3), i0(3), iz == 1)
      do iy = 0, 1
        index3(2) = merge(i1(2), i0(2), iy == 1)
        do ix = 0, 1
          index3(1) = merge(i1(1), i0(1), ix == 1)
          weight = interpolation_weight(frac, ix, iy, iz)
          if (weight <= 0.0_dp) cycle
          cell = linear_cell(shape, index3)
          value = value + weight * values(cell)
        end do
      end do
    end do
  end function interpolate_flat_grid_coordinate

  subroutine interpolation_bounds(shape, lower, spacing, position, i0, i1, frac)
    integer, intent(in) :: shape(3)
    real(dp), intent(in) :: lower(3)
    real(dp), intent(in) :: spacing(3)
    real(dp), intent(in) :: position(3)
    integer, intent(out) :: i0(3)
    integer, intent(out) :: i1(3)
    real(dp), intent(out) :: frac(3)
    integer :: axis
    real(dp) :: coord

    do axis = 1, 3
      if (shape(axis) <= 1 .or. spacing(axis) <= 0.0_dp) then
        i0(axis) = 1
        i1(axis) = 1
        frac(axis) = 0.0_dp
      else
        coord = (position(axis) - lower(axis)) / spacing(axis)
        coord = max(0.0_dp, min(real(shape(axis) - 1, dp), coord))
        i0(axis) = min(shape(axis) - 1, int(floor(coord)) + 1)
        i1(axis) = i0(axis) + 1
        frac(axis) = coord - real(i0(axis) - 1, dp)
      end if
    end do
  end subroutine interpolation_bounds

  subroutine interpolation_bounds_coordinate(shape, coordinate, i0, i1, frac)
    integer, intent(in) :: shape(3)
    real(dp), intent(in) :: coordinate(3)
    integer, intent(out) :: i0(3)
    integer, intent(out) :: i1(3)
    real(dp), intent(out) :: frac(3)
    integer :: axis
    real(dp) :: coord

    do axis = 1, 3
      if (shape(axis) <= 1) then
        i0(axis) = 1
        i1(axis) = 1
        frac(axis) = 0.0_dp
      else
        coord = max(0.0_dp, min(real(shape(axis) - 1, dp), coordinate(axis)))
        i0(axis) = min(shape(axis) - 1, int(floor(coord)) + 1)
        i1(axis) = i0(axis) + 1
        frac(axis) = coord - real(i0(axis) - 1, dp)
      end if
    end do
  end subroutine interpolation_bounds_coordinate

  pure function coordinate_on_target_grid(reference_lower, reference_spacing, target_lower, target_spacing, coordinate) &
    result(target_coordinate)
    real(dp), intent(in) :: reference_lower(3)
    real(dp), intent(in) :: reference_spacing(3)
    real(dp), intent(in) :: target_lower(3)
    real(dp), intent(in) :: target_spacing(3)
    real(dp), intent(in) :: coordinate(3)
    real(dp) :: target_coordinate(3)
    integer :: axis

    do axis = 1, 3
      if (target_spacing(axis) > 0.0_dp) then
        target_coordinate(axis) = ((reference_lower(axis) - target_lower(axis)) + &
          coordinate(axis) * reference_spacing(axis)) / target_spacing(axis)
      else
        target_coordinate(axis) = 0.0_dp
      end if
    end do
  end function coordinate_on_target_grid

  pure real(dp) function interpolation_weight(frac, ix, iy, iz) result(weight)
    real(dp), intent(in) :: frac(3)
    integer, intent(in) :: ix
    integer, intent(in) :: iy
    integer, intent(in) :: iz

    weight = merge(frac(1), 1.0_dp - frac(1), ix == 1) * &
      merge(frac(2), 1.0_dp - frac(2), iy == 1) * &
      merge(frac(3), 1.0_dp - frac(3), iz == 1)
  end function interpolation_weight

  pure integer function linear_cell(shape, index3) result(cell)
    integer, intent(in) :: shape(3)
    integer, intent(in) :: index3(3)

    cell = index3(1) + (index3(2) - 1) * shape(1) + (index3(3) - 1) * shape(1) * shape(2)
  end function linear_cell

end module drift_simulation_fields
