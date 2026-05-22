program test_fields
  use drift_field, only: t_UniformField
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_fields, only: charging_values_at, electric_at
  use drift_simulation_forces, only: update_particle_charge
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_SurfaceMesh
  use test_helpers, only: assert_close, assert_close_vec
  implicit none

  call test_electric_component_offsets()
  call test_electric_ohhelp_layout()
  call test_charging_table_trilinear()
  call test_charging_ohhelp_layout()
  call test_charge_update_does_not_apply_runtime_photoemission()

  print *, "test_fields: all tests passed."

contains

  subroutine test_electric_component_offsets()
    type(t_FieldGrid) :: field_grid
    type(t_UniformField) :: uniform_field
    real(dp) :: electric(3)
    real(dp) :: value
    integer :: i
    integer :: j
    integer :: k
    integer :: cell

    field_grid%enabled = .true.
    field_grid%shape = [2, 2, 2]
    field_grid%lower = [0.0_dp, 0.0_dp, 0.0_dp]
    field_grid%spacing = [1.0_dp, 1.0_dp, 1.0_dp]
    field_grid%electric_x_offset = [0.50_dp, 0.10_dp, 0.20_dp]
    field_grid%electric_y_offset = [0.25_dp, 0.50_dp, 0.30_dp]
    field_grid%electric_z_offset = [0.15_dp, 0.35_dp, 0.50_dp]
    allocate (field_grid%electric_x(8), field_grid%electric_y(8), field_grid%electric_z(8))
    do k = 1, 2
      do j = 1, 2
        do i = 1, 2
          cell = i + (j - 1) * 2 + (k - 1) * 4
          value = real((i - 1) + 2 * (j - 1) + 4 * (k - 1), dp)
          field_grid%electric_x(cell) = value
          field_grid%electric_y(cell) = 10.0_dp * value
          field_grid%electric_z(cell) = 100.0_dp * value
        end do
      end do
    end do

    uniform_field%electric = [9.0_dp, 9.0_dp, 9.0_dp]
    electric = electric_at(uniform_field, field_grid, [1.0_dp, 0.6_dp, 0.7_dp])

    call assert_close_vec("component-offset electric interpolation", electric, [3.5_dp, 25.5_dp, 215.0_dp])
  end subroutine test_electric_component_offsets

  subroutine test_electric_ohhelp_layout()
    type(t_FieldGrid) :: field_grid
    type(t_UniformField) :: uniform_field
    real(dp) :: electric(3)
    real(dp) :: value
    integer :: i
    integer :: j
    integer :: k
    integer :: ix
    integer :: iy
    integer :: iz

    field_grid%enabled = .true.
    field_grid%shape = [2, 2, 2]
    field_grid%lower = [0.0_dp, 0.0_dp, 0.0_dp]
    field_grid%spacing = [1.0_dp, 1.0_dp, 1.0_dp]
    field_grid%electric_x_offset = [0.50_dp, 0.10_dp, 0.20_dp]
    field_grid%electric_y_offset = [0.25_dp, 0.50_dp, 0.30_dp]
    field_grid%electric_z_offset = [0.15_dp, 0.35_dp, 0.50_dp]
    field_grid%ohhelp_layout = .true.
    field_grid%ohhelp_lower = [-1, -1, -1]
    field_grid%ohhelp_upper = [0, 0, 0]
    allocate (field_grid%electric_ohhelp(3, -1:0, -1:0, -1:0))
    do k = 1, 2
      iz = field_grid%ohhelp_lower(3) + k - 1
      do j = 1, 2
        iy = field_grid%ohhelp_lower(2) + j - 1
        do i = 1, 2
          ix = field_grid%ohhelp_lower(1) + i - 1
          value = real((i - 1) + 2 * (j - 1) + 4 * (k - 1), dp)
          field_grid%electric_ohhelp(1, ix, iy, iz) = value
          field_grid%electric_ohhelp(2, ix, iy, iz) = 10.0_dp * value
          field_grid%electric_ohhelp(3, ix, iy, iz) = 100.0_dp * value
        end do
      end do
    end do

    uniform_field%electric = [9.0_dp, 9.0_dp, 9.0_dp]
    electric = electric_at(uniform_field, field_grid, [1.0_dp, 0.6_dp, 0.7_dp])

    call assert_close_vec("OhHelp-layout electric interpolation", electric, [3.5_dp, 25.5_dp, 215.0_dp])
  end subroutine test_electric_ohhelp_layout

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

  subroutine test_charging_ohhelp_layout()
    type(t_ChargingTable) :: table
    real(dp) :: psi_eq
    real(dp) :: tau_q
    integer :: i
    integer :: j
    integer :: k
    integer :: ix
    integer :: iy
    integer :: iz
    real(dp) :: value

    table%enabled = .true.
    table%shape = [2, 2, 2]
    table%nsize = 1
    table%lower = [0.0_dp, 0.0_dp, 0.0_dp]
    table%spacing = [1.0_dp, 1.0_dp, 1.0_dp]
    table%ohhelp_layout = .true.
    table%ohhelp_lower = [-1, -1, -1]
    table%ohhelp_upper = [0, 0, 0]
    table%ohhelp_nspec = 2
    allocate (table%charging_ohhelp(4, -1:0, -1:0, -1:0))
    do k = 1, 2
      iz = table%ohhelp_lower(3) + k - 1
      do j = 1, 2
        iy = table%ohhelp_lower(2) + j - 1
        do i = 1, 2
          ix = table%ohhelp_lower(1) + i - 1
          value = real(i - 1 + j - 1 + k - 1, dp)
          table%charging_ohhelp(1, ix, iy, iz) = value
          table%charging_ohhelp(table%ohhelp_nspec + 1, ix, iy, iz) = 10.0_dp * value
        end do
      end do
    end do

    call charging_values_at(table, [0.5_dp, 0.5_dp, 0.5_dp], 0, psi_eq, tau_q)

    call assert_close("OhHelp-layout charging psi trilinear", psi_eq, 1.5_dp)
    call assert_close("OhHelp-layout charging tau trilinear", tau_q, 15.0_dp)
  end subroutine test_charging_ohhelp_layout

  subroutine test_charge_update_does_not_apply_runtime_photoemission()
    type(t_DustParticle) :: particle
    type(t_ChargingTable) :: charging_table

    particle%radius = 1.0_dp
    particle%source_face = 7
    particle%charge = 3.0_dp
    call update_particle_charge(particle, charging_table, "fixed", dt=1.0_dp)
    call assert_close("fixed charge has no runtime photoemission increment", particle%charge, 3.0_dp)
  end subroutine test_charge_update_does_not_apply_runtime_photoemission
end program test_fields
