program test_ohhelp_regions
  use drift_finbound_collision, only: configure_finbound_geometry, destroy_finbound_geometry, first_finbound_intersection, &
    t_FinboundCollisionGeometry
  use drift_kinds, only: dp
  use drift_ohhelp_regions, only: configure_ohhelp_region_decompositions, slice_ohhelp_region_inputs, t_OhhelpRegionSet
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator
  use test_helpers, only: assert_close, assert_close_vec, assert_equal_int, assert_true
  implicit none

  type(t_OhhelpRegionSet) :: regions
  type(t_FieldGrid) :: field_grid
  type(t_ChargingTable) :: charging_table
  type(t_FluxAccumulator) :: flux
  type(t_FinboundCollisionGeometry) :: finbound_geometry
  integer :: sdoms(2, 3, 4)
  integer :: global_shape(3)
  integer :: nodes(3)
  integer :: sdid(2)

  global_shape = [4, 3, 2]
  nodes = [2, 2, 1]
  sdid = [1, 2]
  call initialize_ohhelp_sdoms(sdoms)
  call configure_ohhelp_region_decompositions( &
    regions, global_shape=global_shape, nodes=nodes, sdid=sdid, sdoms=sdoms, ghost_width=1 &
  )

  call assert_true("primary region active", regions%active(1))
  call assert_true("secondary region active", regions%active(2))
  call assert_equal_int("primary sdid", regions%sdid(1), 1)
  call assert_equal_int("secondary sdid", regions%sdid(2), 2)
  call assert_equal_int("primary lower x from half-open sdom", regions%decomp(1)%lower(1), 3)
  call assert_equal_int("primary upper x from half-open sdom", regions%decomp(1)%upper(1), 4)
  call assert_equal_int("secondary lower y from half-open sdom", regions%decomp(2)%lower(2), 3)
  call assert_equal_int("secondary upper y from half-open sdom", regions%decomp(2)%upper(2), 3)

  call initialize_field_grid(field_grid)
  call initialize_charging_table(charging_table)
  call initialize_flux(flux)
  call initialize_finbound(finbound_geometry)
  call slice_ohhelp_region_inputs(regions, field_grid, charging_table, flux, finbound_geometry, include_ghost=.false.)

  call assert_true("primary field enabled", regions%field_grid(1)%enabled)
  call assert_equal_int("primary field nx", regions%field_grid(1)%shape(1), 2)
  call assert_equal_int("primary field ny", regions%field_grid(1)%shape(2), 2)
  call assert_close_vec("primary field lower", regions%field_grid(1)%lower, [14.0_dp, 20.0_dp, 30.0_dp])
  call assert_close("primary field first Ex", regions%field_grid(1)%electric_x(1), 3.0_dp)
  call assert_true("secondary field enabled", regions%field_grid(2)%enabled)
  call assert_equal_int("secondary field nx", regions%field_grid(2)%shape(1), 2)
  call assert_equal_int("secondary field ny", regions%field_grid(2)%shape(2), 1)
  call assert_close_vec("secondary field lower", regions%field_grid(2)%lower, [10.0_dp, 26.0_dp, 30.0_dp])
  call assert_close("secondary field first Ex", regions%field_grid(2)%electric_x(1), 9.0_dp)

  call assert_true("primary charging enabled", regions%charging_table(1)%enabled)
  call assert_close("primary charging first psi", regions%charging_table(1)%psi_eq(1), 3.0_dp)
  call assert_true("secondary flux enabled", regions%flux(2)%enabled)
  call assert_close("secondary flux first generated", regions%flux(2)%generated_count(1), 9.0_dp)
  call assert_region_finbound("primary finbound clone", regions%finbound_geometry(1))
  call assert_region_finbound("secondary finbound clone", regions%finbound_geometry(2))

  call destroy_finbound_geometry(regions%finbound_geometry(1))
  call destroy_finbound_geometry(regions%finbound_geometry(2))
  call destroy_finbound_geometry(finbound_geometry)

  print *, "test_ohhelp_regions: all tests passed."

contains

  subroutine initialize_ohhelp_sdoms(sdoms)
    integer, intent(out) :: sdoms(2, 3, 4)

    sdoms = 0
    sdoms(:, 1, 1) = [0, 2]
    sdoms(:, 2, 1) = [0, 2]
    sdoms(:, 3, 1) = [0, 2]
    sdoms(:, 1, 2) = [2, 4]
    sdoms(:, 2, 2) = [0, 2]
    sdoms(:, 3, 2) = [0, 2]
    sdoms(:, 1, 3) = [0, 2]
    sdoms(:, 2, 3) = [2, 3]
    sdoms(:, 3, 3) = [0, 2]
    sdoms(:, 1, 4) = [2, 4]
    sdoms(:, 2, 4) = [2, 3]
    sdoms(:, 3, 4) = [0, 2]
  end subroutine initialize_ohhelp_sdoms

  subroutine initialize_field_grid(field_grid)
    type(t_FieldGrid), intent(inout) :: field_grid
    integer :: ncell
    integer :: cell

    field_grid%enabled = .true.
    field_grid%shape = [4, 3, 2]
    field_grid%lower = [10.0_dp, 20.0_dp, 30.0_dp]
    field_grid%spacing = [2.0_dp, 3.0_dp, 5.0_dp]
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

    table%enabled = .true.
    table%shape = [4, 3, 2]
    table%nsize = 1
    table%lower = [10.0_dp, 20.0_dp, 30.0_dp]
    table%spacing = [2.0_dp, 3.0_dp, 5.0_dp]
    ncell = product(table%shape)
    allocate (table%psi_eq(ncell), table%tau_q(ncell))
    do cell = 1, ncell
      table%psi_eq(cell) = real(cell, dp)
      table%tau_q(cell) = -real(cell, dp)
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
    ncell = product(flux%grid_shape)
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
      flux%impact_speed(cell) = real(cell, dp)
    end do
  end subroutine initialize_flux

  subroutine initialize_finbound(geometry)
    type(t_FinboundCollisionGeometry), intent(inout) :: geometry
    integer :: kind(1)
    integer :: tag(1)
    real(dp) :: params(12, 1)

    kind = [1]
    tag = [7]
    params = 0.0_dp
    params(1, 1) = 12.0_dp
    call configure_finbound_geometry(geometry, kind, tag, params)
  end subroutine initialize_finbound

  subroutine assert_region_finbound(label, geometry)
    character(len=*), intent(in) :: label
    type(t_FinboundCollisionGeometry), intent(in) :: geometry
    integer :: hit_tag
    real(dp) :: hit_position(3)
    real(dp) :: hit_fraction
    real(dp) :: start(3)
    real(dp) :: finish(3)

    call assert_true(trim(label)//" enabled", geometry%enabled)
    start = [9.0_dp, 0.0_dp, 0.0_dp]
    finish = [15.0_dp, 0.0_dp, 0.0_dp]
    call first_finbound_intersection(geometry, start, finish, hit_tag, hit_position, hit_fraction)
    call assert_equal_int(trim(label)//" hit tag", hit_tag, 8)
    call assert_close(trim(label)//" hit x", hit_position(1), 12.0_dp)
  end subroutine assert_region_finbound
end program test_ohhelp_regions
