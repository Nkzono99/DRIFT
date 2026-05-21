module drift_simulation_fields
  use drift_field, only: t_UniformField
  use drift_kinds, only: dp
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid
  implicit none
  private
  public :: electric_at, charging_values_at

contains

  subroutine charging_values_at(charging_table, position, size_bin, psi_eq, tau_q)
    type(t_ChargingTable), intent(in) :: charging_table
    real(dp), intent(in) :: position(3)
    integer, intent(in) :: size_bin
    real(dp), intent(out) :: psi_eq
    real(dp), intent(out) :: tau_q
    integer :: index3(3)
    integer :: axis
    integer :: cell
    integer :: size_index
    integer :: slot
    real(dp) :: coord

    do axis = 1, 3
      if (charging_table%shape(axis) <= 1 .or. charging_table%spacing(axis) <= 0.0_dp) then
        index3(axis) = 1
      else
        coord = (position(axis) - charging_table%lower(axis)) / charging_table%spacing(axis)
        index3(axis) = int(nint(coord)) + 1
        index3(axis) = max(1, min(charging_table%shape(axis), index3(axis)))
      end if
    end do

    size_index = max(1, min(charging_table%nsize, size_bin + 1))
    cell = index3(1) + (index3(2) - 1) * charging_table%shape(1) + &
      (index3(3) - 1) * charging_table%shape(1) * charging_table%shape(2)
    slot = cell + (size_index - 1) * product(charging_table%shape)
    psi_eq = charging_table%psi_eq(slot)
    tau_q = charging_table%tau_q(slot)
  end subroutine charging_values_at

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

  function interpolate_field_grid(field_grid, position) result(electric)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: position(3)
    real(dp) :: electric(3)
    integer :: i0(3)
    integer :: i1(3)
    real(dp) :: frac(3)
    real(dp) :: wx
    real(dp) :: wy
    real(dp) :: wz
    integer :: ix
    integer :: iy
    integer :: iz

    if (.not. field_grid%enabled) then
      electric = 0.0_dp
      return
    end if

    call interpolation_bounds(field_grid, position, i0, i1, frac)
    electric = 0.0_dp
    do iz = 0, 1
      wz = merge(frac(3), 1.0_dp - frac(3), iz == 1)
      do iy = 0, 1
        wy = merge(frac(2), 1.0_dp - frac(2), iy == 1)
        do ix = 0, 1
          wx = merge(frac(1), 1.0_dp - frac(1), ix == 1)
          electric = electric + wx * wy * wz * field_value_at(field_grid, [ &
            merge(i1(1), i0(1), ix == 1), &
            merge(i1(2), i0(2), iy == 1), &
            merge(i1(3), i0(3), iz == 1) &
          ])
        end do
      end do
    end do
  end function interpolate_field_grid

  subroutine interpolation_bounds(field_grid, position, i0, i1, frac)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: position(3)
    integer, intent(out) :: i0(3)
    integer, intent(out) :: i1(3)
    real(dp), intent(out) :: frac(3)
    integer :: axis
    real(dp) :: coord

    do axis = 1, 3
      if (field_grid%shape(axis) <= 1 .or. field_grid%spacing(axis) <= 0.0_dp) then
        i0(axis) = 1
        i1(axis) = 1
        frac(axis) = 0.0_dp
      else
        coord = (position(axis) - field_grid%lower(axis)) / field_grid%spacing(axis)
        coord = max(0.0_dp, min(real(field_grid%shape(axis) - 1, dp), coord))
        i0(axis) = min(field_grid%shape(axis) - 1, int(floor(coord)) + 1)
        i1(axis) = i0(axis) + 1
        frac(axis) = coord - real(i0(axis) - 1, dp)
      end if
    end do
  end subroutine interpolation_bounds

  function field_value_at(field_grid, index3) result(electric)
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: index3(3)
    real(dp) :: electric(3)
    integer :: cell

    cell = index3(1) + (index3(2) - 1) * field_grid%shape(1) + &
      (index3(3) - 1) * field_grid%shape(1) * field_grid%shape(2)
    electric = [ &
      field_grid%electric_x(cell), &
      field_grid%electric_y(cell), &
      field_grid%electric_z(cell) &
    ]
  end function field_value_at
end module drift_simulation_fields
