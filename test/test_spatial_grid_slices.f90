program test_spatial_grid_slices
  use drift_domain_decomposition, only: initialize_spatial_decomposition, t_SpatialDecomposition
  use drift_kinds, only: dp
  use drift_spatial_grid_slices, only: copy_field_grid_geometry, slice_charging_table_spatial, slice_field_grid_spatial, &
                                      slice_flux_accumulator_spatial
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator
  use test_helpers, only: assert_close, assert_close_vec, assert_equal_int, assert_true
  implicit none

  type(t_SpatialDecomposition) :: decomp
  integer :: global_shape(3)
  integer :: nodes(3)

  global_shape = [4, 3, 2]
  nodes = [2, 1, 1]
  call initialize_spatial_decomposition(global_shape, nodes, 1, decomp, ghost_width=1)
  call test_field_grid_geometry_copy()
  call test_field_grid_slice(decomp)
  call test_charging_table_slice(decomp)
  call test_flux_accumulator_slice(decomp)
  call test_flux_metadata_slice_allocates_local_zeros(decomp)

  print *, "test_spatial_grid_slices: all tests passed."

contains

  subroutine test_field_grid_geometry_copy()
    type(t_FieldGrid) :: global_grid
    type(t_FieldGrid) :: geometry

    call initialize_field_grid(global_grid)
    call copy_field_grid_geometry(global_grid, geometry)

    call assert_true("geometry field enabled", geometry%enabled)
    call assert_equal_int("geometry nx", geometry%shape(1), 4)
    call assert_equal_int("geometry ny", geometry%shape(2), 3)
    call assert_equal_int("geometry nz", geometry%shape(3), 2)
    call assert_close_vec("geometry lower", geometry%lower, global_grid%lower)
    call assert_close_vec("geometry spacing", geometry%spacing, global_grid%spacing)
    call assert_close_vec("geometry Ex offset", geometry%electric_x_offset, global_grid%electric_x_offset)
    call assert_true("geometry does not duplicate Ex", .not. allocated(geometry%electric_x))
    call assert_true("geometry does not duplicate Ey", .not. allocated(geometry%electric_y))
    call assert_true("geometry does not duplicate Ez", .not. allocated(geometry%electric_z))
  end subroutine test_field_grid_geometry_copy

  subroutine test_field_grid_slice(decomp)
    type(t_SpatialDecomposition), intent(in) :: decomp
    type(t_FieldGrid) :: global_grid
    type(t_FieldGrid) :: local_grid

    call initialize_field_grid(global_grid)

    call slice_field_grid_spatial(global_grid, decomp, local_grid)
    call assert_true("local field enabled", local_grid%enabled)
    call assert_equal_int("local field nx", local_grid%shape(1), 2)
    call assert_equal_int("local field ny", local_grid%shape(2), 3)
    call assert_equal_int("local field nz", local_grid%shape(3), 2)
    call assert_close_vec("local field lower", local_grid%lower, [14.0_dp, 20.0_dp, 30.0_dp])
    call assert_close("local Ex first", local_grid%electric_x(1), 3.0_dp)
    call assert_close("local Ex second", local_grid%electric_x(2), 4.0_dp)

    call slice_field_grid_spatial(global_grid, decomp, local_grid, include_ghost=.true.)
    call assert_equal_int("ghost field nx", local_grid%shape(1), 3)
    call assert_close_vec("ghost field lower", local_grid%lower, [12.0_dp, 20.0_dp, 30.0_dp])
    call assert_close("ghost Ex first", local_grid%electric_x(1), 2.0_dp)
  end subroutine test_field_grid_slice

  subroutine test_charging_table_slice(decomp)
    type(t_SpatialDecomposition), intent(in) :: decomp
    type(t_ChargingTable) :: global_table
    type(t_ChargingTable) :: local_table

    call initialize_charging_table(global_table)

    call slice_charging_table_spatial(global_table, decomp, local_table)
    call assert_true("local charging enabled", local_table%enabled)
    call assert_equal_int("local charging nx", local_table%shape(1), 2)
    call assert_equal_int("local charging nsize", local_table%nsize, 2)
    call assert_close_vec("local charging lower", local_table%lower, [14.0_dp, 20.0_dp, 30.0_dp])
    call assert_close("local psi first size 1", local_table%psi_eq(1), 3.0_dp)
    call assert_close("local psi first size 2", local_table%psi_eq(13), 103.0_dp)
    call assert_close("local tau first size 1", local_table%tau_q(1), -3.0_dp)
  end subroutine test_charging_table_slice

  subroutine test_flux_accumulator_slice(decomp)
    type(t_SpatialDecomposition), intent(in) :: decomp
    type(t_FluxAccumulator) :: global_flux
    type(t_FluxAccumulator) :: local_flux

    call initialize_flux(global_flux)

    call slice_flux_accumulator_spatial(global_flux, decomp, local_flux)
    call assert_true("local flux enabled", local_flux%enabled)
    call assert_equal_int("local flux nx", local_flux%grid_shape(1), 2)
    call assert_equal_int("local flux record count", local_flux%record_count, 1)
    call assert_equal_int("local flux record step", local_flux%record_step(1), 7)
    call assert_close_vec("local flux lower", local_flux%lower, [14.0_dp, 20.0_dp, 30.0_dp])
    call assert_close("local flux generated first", local_flux%generated_count(1), 3.0_dp)
    call assert_close("local flux impact speed first", local_flux%impact_speed(1), 30.0_dp)
  end subroutine test_flux_accumulator_slice

  subroutine test_flux_metadata_slice_allocates_local_zeros(decomp)
    type(t_SpatialDecomposition), intent(in) :: decomp
    type(t_FluxAccumulator) :: global_flux
    type(t_FluxAccumulator) :: local_flux

    global_flux%enabled = .true.
    global_flux%grid_shape = [4, 3, 2]
    global_flux%nsize = 2
    global_flux%lower = [10.0_dp, 20.0_dp, 30.0_dp]
    global_flux%spacing = [2.0_dp, 3.0_dp, 5.0_dp]
    global_flux%upper = global_flux%lower + global_flux%spacing * real(global_flux%grid_shape, dp)
    global_flux%cell_volume = product(global_flux%spacing)
    global_flux%charge_from_equilibrium = .true.
    allocate (global_flux%size_radius(2))
    global_flux%size_radius = [1.0e-6_dp, 2.0e-6_dp]

    call slice_flux_accumulator_spatial(global_flux, decomp, local_flux)
    call assert_true("metadata local flux enabled", local_flux%enabled)
    call assert_equal_int("metadata local flux nx", local_flux%grid_shape(1), 2)
    call assert_equal_int("metadata local flux nsize", local_flux%nsize, 2)
    call assert_true("metadata local flux storage allocated", allocated(local_flux%generated_count))
    call assert_equal_int("metadata local flux storage size", size(local_flux%generated_count), 24)
    call assert_true("metadata local equilibrium remains lazy", .not. allocated(local_flux%equilibrium_charge))
    call assert_close("metadata local flux starts zero", sum(local_flux%generated_count), 0.0_dp)
    call assert_close("metadata local size radius copy", local_flux%size_radius(2), 2.0e-6_dp)
  end subroutine test_flux_metadata_slice_allocates_local_zeros

  subroutine initialize_field_grid(field_grid)
    type(t_FieldGrid), intent(inout) :: field_grid
    integer :: ncell
    integer :: cell

    field_grid%enabled = .true.
    field_grid%shape = [4, 3, 2]
    field_grid%lower = [10.0_dp, 20.0_dp, 30.0_dp]
    field_grid%spacing = [2.0_dp, 3.0_dp, 5.0_dp]
    field_grid%electric_x_offset = [0.5_dp, 0.0_dp, 0.0_dp]
    field_grid%electric_y_offset = [0.0_dp, 0.5_dp, 0.0_dp]
    field_grid%electric_z_offset = [0.0_dp, 0.0_dp, 0.5_dp]
    ncell = product(field_grid%shape)
    allocate (field_grid%electric_x(ncell), field_grid%electric_y(ncell), field_grid%electric_z(ncell))
    do cell = 1, ncell
      field_grid%electric_x(cell) = real(cell, dp)
      field_grid%electric_y(cell) = 10.0_dp * real(cell, dp)
      field_grid%electric_z(cell) = 100.0_dp * real(cell, dp)
    end do
  end subroutine initialize_field_grid

  subroutine initialize_charging_table(table)
    type(t_ChargingTable), intent(inout) :: table
    integer :: ncell
    integer :: cell
    integer :: isize
    integer :: slot

    table%enabled = .true.
    table%shape = [4, 3, 2]
    table%nsize = 2
    table%lower = [10.0_dp, 20.0_dp, 30.0_dp]
    table%spacing = [2.0_dp, 3.0_dp, 5.0_dp]
    ncell = product(table%shape)
    allocate (table%psi_eq(ncell * table%nsize), table%tau_q(ncell * table%nsize))
    do isize = 1, table%nsize
      do cell = 1, ncell
        slot = cell + (isize - 1) * ncell
        table%psi_eq(slot) = real(cell + 100 * (isize - 1), dp)
        table%tau_q(slot) = -real(cell + 100 * (isize - 1), dp)
      end do
    end do
  end subroutine initialize_charging_table

  subroutine initialize_flux(flux)
    type(t_FluxAccumulator), intent(inout) :: flux
    integer :: ncell
    integer :: cell

    flux%enabled = .true.
    flux%grid_shape = [4, 3, 2]
    flux%nsize = 1
    flux%lower = [10.0_dp, 20.0_dp, 30.0_dp]
    flux%spacing = [2.0_dp, 3.0_dp, 5.0_dp]
    flux%upper = flux%lower + flux%spacing * real(flux%grid_shape, dp)
    flux%cell_volume = product(flux%spacing)
    flux%record_count = 1
    flux%max_records = 1
    allocate (flux%record_step(1))
    flux%record_step = [7]
    ncell = product(flux%grid_shape) * flux%nsize
    allocate ( &
      flux%n_d(ncell), flux%rho_q(ncell), flux%solid_volume_fraction(ncell), &
      flux%gamma_x(ncell), flux%gamma_y(ncell), flux%gamma_z(ncell), &
      flux%charge_gamma_x(ncell), flux%charge_gamma_y(ncell), flux%charge_gamma_z(ncell), &
      flux%volume_gamma_x(ncell), flux%volume_gamma_y(ncell), flux%volume_gamma_z(ncell), &
      flux%generated_count(ncell), flux%generated_charge(ncell), flux%generated_volume(ncell), &
      flux%impact_count(ncell), flux%impact_charge(ncell), flux%impact_volume(ncell), flux%impact_speed(ncell) &
    )
    do cell = 1, ncell
      flux%n_d(cell) = real(cell, dp)
      flux%rho_q(cell) = real(cell, dp)
      flux%solid_volume_fraction(cell) = real(cell, dp)
      flux%gamma_x(cell) = real(cell, dp)
      flux%gamma_y(cell) = real(cell, dp)
      flux%gamma_z(cell) = real(cell, dp)
      flux%charge_gamma_x(cell) = real(cell, dp)
      flux%charge_gamma_y(cell) = real(cell, dp)
      flux%charge_gamma_z(cell) = real(cell, dp)
      flux%volume_gamma_x(cell) = real(cell, dp)
      flux%volume_gamma_y(cell) = real(cell, dp)
      flux%volume_gamma_z(cell) = real(cell, dp)
      flux%generated_count(cell) = real(cell, dp)
      flux%generated_charge(cell) = real(cell, dp)
      flux%generated_volume(cell) = real(cell, dp)
      flux%impact_count(cell) = real(cell, dp)
      flux%impact_charge(cell) = real(cell, dp)
      flux%impact_volume(cell) = real(cell, dp)
      flux%impact_speed(cell) = 10.0_dp * real(cell, dp)
    end do
  end subroutine initialize_flux
end program test_spatial_grid_slices
