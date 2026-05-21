program test_fields
  use drift_field, only: t_UniformField
  use drift_kinds, only: dp
  use drift_simulation_fields, only: charging_values_at, electric_at
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid
  use test_helpers, only: assert_close, assert_close_vec
  implicit none

  call test_electric_component_offsets()
  call test_charging_table_trilinear()

  print *, "test_fields: all tests passed."

contains

  subroutine test_electric_component_offsets()
    type(t_FieldGrid) :: field_grid
    type(t_UniformField) :: uniform_field
    real(dp) :: electric(3)
    integer :: i
    integer :: j
    integer :: k
    integer :: cell

    field_grid%enabled = .true.
    field_grid%shape = [2, 2, 2]
    field_grid%lower = [0.0_dp, 0.0_dp, 0.0_dp]
    field_grid%spacing = [1.0_dp, 1.0_dp, 1.0_dp]
    field_grid%electric_x_offset = [0.5_dp, 0.0_dp, 0.0_dp]
    field_grid%electric_y_offset = [0.0_dp, 0.25_dp, 0.0_dp]
    field_grid%electric_z_offset = [0.0_dp, 0.0_dp, 0.75_dp]
    allocate (field_grid%electric_x(8), field_grid%electric_y(8), field_grid%electric_z(8))
    do k = 1, 2
      do j = 1, 2
        do i = 1, 2
          cell = i + (j - 1) * 2 + (k - 1) * 4
          field_grid%electric_x(cell) = 10.0_dp * real(i, dp)
          field_grid%electric_y(cell) = 100.0_dp * real(j, dp)
          field_grid%electric_z(cell) = 1000.0_dp * real(k, dp)
        end do
      end do
    end do

    uniform_field%electric = [9.0_dp, 9.0_dp, 9.0_dp]
    electric = electric_at(uniform_field, field_grid, [0.5_dp, 0.25_dp, 0.75_dp])

    call assert_close_vec("component-offset electric interpolation", electric, [10.0_dp, 100.0_dp, 1000.0_dp])
  end subroutine test_electric_component_offsets

  subroutine test_charging_table_trilinear()
    type(t_ChargingTable) :: table
    real(dp) :: psi_eq
    real(dp) :: tau_q
    integer :: i
    integer :: j
    integer :: k
    integer :: cell

    table%enabled = .true.
    table%shape = [2, 2, 2]
    table%nsize = 1
    table%lower = [0.0_dp, 0.0_dp, 0.0_dp]
    table%spacing = [1.0_dp, 1.0_dp, 1.0_dp]
    allocate (table%psi_eq(8), table%tau_q(8))
    do k = 1, 2
      do j = 1, 2
        do i = 1, 2
          cell = i + (j - 1) * 2 + (k - 1) * 4
          table%psi_eq(cell) = real(i - 1 + j - 1 + k - 1, dp)
          table%tau_q(cell) = 10.0_dp * table%psi_eq(cell)
        end do
      end do
    end do

    call charging_values_at(table, [0.5_dp, 0.5_dp, 0.5_dp], 0, psi_eq, tau_q)

    call assert_close("charging psi trilinear", psi_eq, 1.5_dp)
    call assert_close("charging tau trilinear", tau_q, 15.0_dp)
  end subroutine test_charging_table_trilinear
end program test_fields
