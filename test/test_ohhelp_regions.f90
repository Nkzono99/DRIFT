program test_ohhelp_regions
  use drift_field, only: t_UniformField
  use drift_finbound_collision, only: configure_finbound_geometry, destroy_finbound_geometry, &
    first_finbound_intersection, &
    t_FinboundCollisionGeometry
  use drift_kinds, only: dp
  use drift_mpi_runtime, only: finalize_mpi_runtime, start_mpi_runtime
  use drift_ohhelp, only: oh_particle
  use drift_ohhelp_regions, only: configure_ohhelp_region_particle_ranges, copy_ohhelp_primary_diagnostics_to_local, &
    copy_ohhelp_primary_flux_to_local, merge_ohhelp_region_diagnostics, reduce_ohhelp_region_flux, &
    refresh_ohhelp_region_inputs, t_OhhelpRegionSet
  use drift_ohhelp_runtime, only: clear_ohhelp_runtime_state, configure_ohhelp_runtime_state, &
    initialize_ohhelp_runtime_state, t_OhhelpRuntimeState
  use drift_ohhelp_spatial, only: sync_particles_to_ohhelp_buffer_by_region_ranges
  use drift_particle, only: t_DustParticle
  use drift_simulation_fields, only: charging_values_at, charging_values_at_ohhelp_grid_coordinate, &
    electric_at, electric_at_ohhelp_grid_coordinate
  use drift_simulation_particles, only: advance_active_particles_for_regions, t_ParticleAdvanceOptions
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator, t_SurfaceMesh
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
  call initialize_field_grid(field_grid)
  call initialize_charging_table(charging_table)
  call initialize_flux(flux)
  call initialize_finbound(finbound_geometry)
  call refresh_ohhelp_region_inputs( &
    regions, global_shape=global_shape, nodes=nodes, sdid=sdid, sdoms=sdoms, field_grid=field_grid, &
    charging_table=charging_table, flux=flux, finbound_geometry=finbound_geometry, &
    ghost_width=1, include_ghost=.false. &
  )

  call assert_true("primary region active", regions%active(1))
  call assert_true("secondary region active", regions%active(2))
  call assert_equal_int("primary sdid", regions%sdid(1), 1)
  call assert_equal_int("secondary sdid", regions%sdid(2), 2)
  call assert_equal_int("primary lower x from half-open sdom", regions%decomp(1)%lower(1), 3)
  call assert_equal_int("primary upper x from half-open sdom", regions%decomp(1)%upper(1), 4)
  call assert_equal_int("secondary lower y from half-open sdom", regions%decomp(2)%lower(2), 3)
  call assert_equal_int("secondary upper y from half-open sdom", regions%decomp(2)%upper(2), 3)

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
  call test_region_refresh(global_shape, nodes, sdoms, field_grid, charging_table, flux, finbound_geometry)
  call test_primary_flux_copy(regions)
  call test_region_accumulator_handoff()
  call test_region_particle_ranges(regions)
  call test_region_particle_buffer_pack(field_grid)
  call test_region_particle_advancement(regions)
  call test_region_boundary_diagnostics(regions)
  call test_promoted_grid_interpolation(field_grid, charging_table)

  call destroy_finbound_geometry(regions%finbound_geometry(1))
  call destroy_finbound_geometry(regions%finbound_geometry(2))
  call destroy_finbound_geometry(finbound_geometry)

  print *, "test_ohhelp_regions: all tests passed."

contains

  subroutine test_promoted_grid_interpolation(field, charging_table)
    type(t_FieldGrid), intent(in) :: field
    type(t_ChargingTable), intent(in) :: charging_table
    type(t_UniformField) :: uniform_field
    type(t_OhhelpRuntimeState) :: state
    type(t_OhhelpRegionSet) :: promoted
    type(t_FluxAccumulator) :: disabled_flux
    integer :: rank, world_size, layout(3)
    logical :: active
    real(dp) :: coordinate(3), position(3), expected_psi, expected_tau, psi, tau

    rank = 0
    world_size = 1
    call start_mpi_runtime(.true., rank, world_size, active)
    if (.not. active) return
    if (world_size <= 2) then
      layout = [world_size, 1, 1]
      call configure_ohhelp_runtime_state(state, field%shape, layout, [.false., .false., .false.], 8)
      call initialize_ohhelp_runtime_state(state)
      call refresh_ohhelp_region_inputs( &
        promoted, global_shape=field%shape, nodes=layout, sdid=state%sdid, sdoms=state%sdoms, field_grid=field, &
        charging_table=charging_table, flux=disabled_flux, ghost_width=1, include_ghost=.true., &
        broadcast_secondary=.true., ohhelp_fsizes=state%fsizes, ohhelp_nspec=state%nspec &
      )
      coordinate = real(promoted%decomp(1)%lower - 1, dp) + 0.5_dp
      position = field%lower + field%spacing * coordinate
      call assert_close_vec("promoted electric equals flat", &
        electric_at_ohhelp_grid_coordinate(uniform_field, promoted%field_grid(1), field, coordinate), &
        electric_at(uniform_field, field, position))
      call charging_values_at(charging_table, position, 0, expected_psi, expected_tau)
      call charging_values_at_ohhelp_grid_coordinate(promoted%charging_table(1), field, coordinate, 0, psi, tau)
      call assert_close("promoted equilibrium potential equals flat", psi, expected_psi)
      call assert_close("promoted charging time equals flat", tau, expected_tau)
      call clear_ohhelp_runtime_state(state)
    end if
    call finalize_mpi_runtime()
  end subroutine test_promoted_grid_interpolation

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

  subroutine zero_flux(flux)
    type(t_FluxAccumulator), intent(inout) :: flux

    flux%n_d = 0.0_dp
    flux%rho_q = 0.0_dp
    flux%solid_volume_fraction = 0.0_dp
    flux%gamma_x = 0.0_dp
    flux%gamma_y = 0.0_dp
    flux%gamma_z = 0.0_dp
    flux%charge_gamma_x = 0.0_dp
    flux%charge_gamma_y = 0.0_dp
    flux%charge_gamma_z = 0.0_dp
    flux%volume_gamma_x = 0.0_dp
    flux%volume_gamma_y = 0.0_dp
    flux%volume_gamma_z = 0.0_dp
    flux%generated_count = 0.0_dp
    flux%generated_charge = 0.0_dp
    flux%generated_volume = 0.0_dp
    flux%impact_count = 0.0_dp
    flux%impact_charge = 0.0_dp
    flux%impact_volume = 0.0_dp
    flux%impact_speed = 0.0_dp
  end subroutine zero_flux

  subroutine initialize_finbound(geometry)
    type(t_FinboundCollisionGeometry), intent(inout) :: geometry
    integer :: kind(1)
    integer :: tag(1)
    real(dp) :: params(1, 12)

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

  subroutine test_region_refresh(global_shape, nodes, sdoms, field_grid, charging_table, flux, finbound_geometry)
    integer, intent(in) :: global_shape(3)
    integer, intent(in) :: nodes(3)
    integer, intent(in) :: sdoms(:, :, :)
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_ChargingTable), intent(in) :: charging_table
    type(t_FluxAccumulator), intent(in) :: flux
    type(t_FinboundCollisionGeometry), intent(in) :: finbound_geometry
    type(t_OhhelpRegionSet) :: refreshed
    integer :: refresh_sdid(2)

    refresh_sdid = [1, 2]
    call refresh_ohhelp_region_inputs( &
      refreshed, global_shape, nodes, sdid=refresh_sdid, sdoms=sdoms, field_grid=field_grid, &
      charging_table=charging_table, flux=flux, finbound_geometry=finbound_geometry, include_ghost=.false. &
    )
    call assert_true("refresh secondary active", refreshed%active(2))
    call assert_true("refresh secondary field enabled", refreshed%field_grid(2)%enabled)
    call assert_region_finbound("refresh secondary finbound clone", refreshed%finbound_geometry(2))
    call test_reduce_without_secondary_skips_ohhelp(refreshed)

    refresh_sdid = [1, -1]
    call refresh_ohhelp_region_inputs( &
      refreshed, global_shape, nodes, sdid=refresh_sdid, sdoms=sdoms, field_grid=field_grid, &
      charging_table=charging_table, flux=flux, finbound_geometry=finbound_geometry, include_ghost=.false. &
    )
    call assert_true("refresh primary remains active", refreshed%active(1))
    call assert_true("refresh secondary inactive", .not. refreshed%active(2))
    call assert_true("refresh disabled secondary field", .not. refreshed%field_grid(2)%enabled)
    call assert_true("refresh disabled secondary flux", .not. refreshed%flux(2)%enabled)
    call assert_true("refresh disabled secondary finbound", .not. refreshed%finbound_geometry(2)%enabled)

    call destroy_finbound_geometry(refreshed%finbound_geometry(1))
    call destroy_finbound_geometry(refreshed%finbound_geometry(2))
  end subroutine test_region_refresh

  subroutine test_reduce_without_secondary_skips_ohhelp(regions)
    type(t_OhhelpRegionSet), intent(inout) :: regions
    real(dp) :: before

    regions%active(2) = .false.
    before = regions%flux(1)%generated_count(1)
    call reduce_ohhelp_region_flux(regions)
    call assert_close("reduce without secondary keeps primary flux", regions%flux(1)%generated_count(1), before)
  end subroutine test_reduce_without_secondary_skips_ohhelp

  subroutine test_primary_flux_copy(regions)
    type(t_OhhelpRegionSet), intent(in) :: regions
    type(t_FluxAccumulator) :: target

    target = regions%flux(1)
    call zero_flux(target)
    call copy_ohhelp_primary_flux_to_local(regions, target)
    call assert_close("copy primary generated", target%generated_count(1), regions%flux(1)%generated_count(1))
    call assert_close("copy primary impact", target%impact_count(1), regions%flux(1)%impact_count(1))
  end subroutine test_primary_flux_copy

  subroutine test_region_accumulator_handoff()
    type(t_OhhelpRegionSet) :: handoff_regions
    type(t_FluxAccumulator) :: template_flux
    type(t_FluxAccumulator) :: target
    real(dp) :: escape_boundary_count(6)
    real(dp) :: escape_boundary_charge(6)
    real(dp) :: impact_boundary_count(6)
    real(dp) :: impact_boundary_charge(6)
    real(dp) :: impact_boundary_volume(6)
    real(dp) :: total_escape_weight
    real(dp) :: total_impact_weight

    call initialize_flux(template_flux)
    handoff_regions%active = [.true., .true.]
    handoff_regions%flux(1) = template_flux
    handoff_regions%flux(2) = template_flux
    target = template_flux
    call zero_flux(handoff_regions%flux(1))
    call zero_flux(handoff_regions%flux(2))
    call zero_flux(target)

    handoff_regions%flux(1)%generated_count(1) = 10.0_dp
    handoff_regions%flux(1)%impact_count(1) = 20.0_dp
    handoff_regions%flux(2)%generated_count(1) = 2.5_dp
    handoff_regions%flux(2)%impact_count(1) = 3.5_dp
    handoff_regions%escape_boundary_count(2, 1) = 4.0_dp
    handoff_regions%escape_boundary_count(2, 2) = 5.0_dp
    handoff_regions%escape_boundary_charge(2, 1) = 6.0_dp
    handoff_regions%escape_boundary_charge(2, 2) = 7.0_dp
    handoff_regions%impact_boundary_count(3, 1) = 8.0_dp
    handoff_regions%impact_boundary_count(3, 2) = 9.0_dp
    handoff_regions%impact_boundary_charge(3, 1) = 10.0_dp
    handoff_regions%impact_boundary_charge(3, 2) = 11.0_dp
    handoff_regions%impact_boundary_volume(3, 1) = 12.0_dp
    handoff_regions%impact_boundary_volume(3, 2) = 13.0_dp
    handoff_regions%total_escape_weight = [14.0_dp, 15.0_dp]
    handoff_regions%total_impact_weight = [16.0_dp, 17.0_dp]

    call reduce_ohhelp_region_flux(handoff_regions)
    call merge_ohhelp_region_diagnostics(handoff_regions)
    call copy_ohhelp_primary_flux_to_local(handoff_regions, target)
    call copy_ohhelp_primary_diagnostics_to_local( &
      handoff_regions, escape_boundary_count, escape_boundary_charge, total_escape_weight, &
      impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight &
    )

    call assert_close("handoff generated sum", target%generated_count(1), 12.5_dp)
    call assert_close("handoff impact sum", target%impact_count(1), 23.5_dp)
    call assert_close("handoff secondary generated zeroed", handoff_regions%flux(2)%generated_count(1), 0.0_dp)
    call assert_close("handoff escape count sum", escape_boundary_count(2), 9.0_dp)
    call assert_close("handoff escape charge sum", escape_boundary_charge(2), 13.0_dp)
    call assert_close("handoff impact count sum", impact_boundary_count(3), 17.0_dp)
    call assert_close("handoff impact charge sum", impact_boundary_charge(3), 21.0_dp)
    call assert_close("handoff impact volume sum", impact_boundary_volume(3), 25.0_dp)
    call assert_close("handoff total escape sum", total_escape_weight, 29.0_dp)
    call assert_close("handoff total impact sum", total_impact_weight, 33.0_dp)
    call assert_close("handoff secondary diagnostics zeroed", handoff_regions%total_escape_weight(2), 0.0_dp)
  end subroutine test_region_accumulator_handoff

  subroutine test_region_particle_ranges(regions)
    type(t_OhhelpRegionSet), intent(in) :: regions
    logical :: active(2)
    integer :: first(2)
    integer :: last(2)
    integer :: pbase(3)

    pbase = [0, 3, 5]
    call configure_ohhelp_region_particle_ranges(regions, pbase, active, first, last)
    call assert_true("primary particle range active", active(1))
    call assert_true("secondary particle range active", active(2))
    call assert_equal_int("primary particle first", first(1), 1)
    call assert_equal_int("primary particle last", last(1), 3)
    call assert_equal_int("secondary particle first", first(2), 4)
    call assert_equal_int("secondary particle last", last(2), 5)

    pbase = [0, 4, 4]
    call configure_ohhelp_region_particle_ranges(regions, pbase, active, first, last)
    call assert_true("primary only particle range active", active(1))
    call assert_true("empty secondary particle range inactive", .not. active(2))
    call assert_equal_int("primary only particle last", last(1), 4)
  end subroutine test_region_particle_ranges

  subroutine test_region_particle_buffer_pack(field_grid)
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_DustParticle) :: particles(5)
    type(oh_particle) :: pbuf(5)
    logical :: active(2)
    integer :: first(2)
    integer :: last(2)
    integer :: nodes(3)
    integer :: pbase(3)
    integer :: iparticle

    particles = t_DustParticle()
    do iparticle = 1, size(particles)
      particles(iparticle)%id = iparticle
      particles(iparticle)%position = [10.5_dp, 20.5_dp, 30.5_dp]
      particles(iparticle)%mass = 1.0_dp
      particles(iparticle)%status = 0
    end do
    particles(2)%status = 1
    active = [.true., .true.]
    first = [1, 3]
    last = [2, 4]
    nodes = [2, 2, 1]

    call sync_particles_to_ohhelp_buffer_by_region_ranges( &
      particles, particle_count=5, field_grid=field_grid, nodes=nodes, pbuf=pbuf, pbase=pbase, &
      region_active=active, region_first=first, region_last=last, primary_append_first=5, dt=1.0_dp &
    )

    call assert_equal_int("packed pbase primary", pbase(2), 2)
    call assert_equal_int("packed pbase total", pbase(3), 4)
    call assert_equal_int("packed primary first id", pbuf(1)%pid, 1)
    call assert_equal_int("packed appended primary id", pbuf(2)%pid, 5)
    call assert_equal_int("packed secondary first id", pbuf(3)%pid, 3)
    call assert_equal_int("packed secondary last id", pbuf(4)%pid, 4)
  end subroutine test_region_particle_buffer_pack

  subroutine test_region_particle_advancement(regions)
    type(t_OhhelpRegionSet), intent(inout) :: regions
    type(t_DustParticle) :: particles(2)
    type(t_UniformField) :: field
    type(t_SurfaceMesh) :: surface_mesh
    type(t_ChargingTable) :: charging_disabled(2)
    type(t_FinboundCollisionGeometry) :: finbound_disabled(2)
    type(t_FluxAccumulator) :: flux_disabled(2)
    type(t_ParticleAdvanceOptions) :: options
    real(dp) :: escape_boundary_count(6, 2)
    real(dp) :: escape_boundary_charge(6, 2)
    real(dp) :: impact_boundary_count(6, 2)
    real(dp) :: impact_boundary_charge(6, 2)
    real(dp) :: impact_boundary_volume(6, 2)
    real(dp) :: total_escape_weight(2)
    real(dp) :: total_impact_weight(2)
    real(dp) :: zero_vector(3)
    logical :: periodic_axes(3)
    logical :: active(2)
    integer :: first(2)
    integer :: last(2)

    regions%field_grid(1)%electric_x = 1.0_dp
    regions%field_grid(1)%electric_y = 0.0_dp
    regions%field_grid(1)%electric_z = 0.0_dp
    regions%field_grid(2)%electric_x = 3.0_dp
    regions%field_grid(2)%electric_y = 0.0_dp
    regions%field_grid(2)%electric_z = 0.0_dp

    particles = t_DustParticle()
    particles(1)%position = [14.0_dp, 20.0_dp, 30.0_dp]
    particles(2)%position = [10.0_dp, 26.0_dp, 30.0_dp]
    particles%mass = 1.0_dp
    particles%charge = 1.0_dp
    particles%status = 0

    field%electric = 0.0_dp
    field%magnetic = 0.0_dp
    active = [.true., .true.]
    first = [1, 2]
    last = [1, 2]
    escape_boundary_count = 0.0_dp
    escape_boundary_charge = 0.0_dp
    impact_boundary_count = 0.0_dp
    impact_boundary_charge = 0.0_dp
    impact_boundary_volume = 0.0_dp
    total_escape_weight = 0.0_dp
    total_impact_weight = 0.0_dp
    zero_vector = 0.0_dp
    periodic_axes = .false.
    options%dt = 1.0_dp
    options%particle_parallel = .false.
    options%gravity = zero_vector
    options%electrostatic_enabled = .true.
    options%periodic_axes = periodic_axes

    call advance_active_particles_for_regions( &
      particles, particle_count=2, region_active=active, region_first=first, region_last=last, &
      field=field, options=options, &
      field_grid=regions%field_grid, charging_table=charging_disabled, &
      charging_mode="fixed", surface_mesh=surface_mesh, finbound_geometry=finbound_disabled, &
      escape_boundary_count=escape_boundary_count, &
      escape_boundary_charge=escape_boundary_charge, total_escape_weight=total_escape_weight, &
      impact_boundary_count=impact_boundary_count, impact_boundary_charge=impact_boundary_charge, &
      impact_boundary_volume=impact_boundary_volume, total_impact_weight=total_impact_weight, &
      flux=flux_disabled &
    )

    call assert_close("primary region particle velocity", particles(1)%velocity(1), 1.0_dp)
    call assert_close("secondary region particle velocity", particles(2)%velocity(1), 3.0_dp)
  end subroutine test_region_particle_advancement

  subroutine test_region_boundary_diagnostics(regions)
    type(t_OhhelpRegionSet), intent(in) :: regions
    type(t_DustParticle) :: particles(1)
    type(t_UniformField) :: field
    type(t_SurfaceMesh) :: surface_mesh
    type(t_ChargingTable) :: charging_disabled(2)
    type(t_FinboundCollisionGeometry) :: finbound_disabled(2)
    type(t_FluxAccumulator) :: flux_disabled(2)
    type(t_ParticleAdvanceOptions) :: options
    real(dp) :: escape_boundary_count(6, 2)
    real(dp) :: escape_boundary_charge(6, 2)
    real(dp) :: impact_boundary_count(6, 2)
    real(dp) :: impact_boundary_charge(6, 2)
    real(dp) :: impact_boundary_volume(6, 2)
    real(dp) :: total_escape_weight(2)
    real(dp) :: total_impact_weight(2)
    real(dp) :: zero_vector(3)
    logical :: periodic_axes(3)
    logical :: active(2)
    integer :: first(2)
    integer :: last(2)

    particles = t_DustParticle()
    particles(1)%position = [0.5_dp, 0.5_dp, 0.5_dp]
    particles(1)%velocity = [2.0_dp, 0.0_dp, 0.0_dp]
    particles(1)%mass = 1.0_dp
    particles(1)%charge = 0.25_dp
    particles(1)%weight = 4.0_dp
    particles(1)%status = 0
    field%electric = 0.0_dp
    field%magnetic = 0.0_dp
    zero_vector = 0.0_dp
    periodic_axes = .false.
    options%dt = 1.0_dp
    options%particle_parallel = .false.
    options%gravity = zero_vector
    options%electrostatic_enabled = .false.
    options%domain_configured = .true.
    options%domain_lower = [0.0_dp, 0.0_dp, 0.0_dp]
    options%domain_upper = [1.0_dp, 1.0_dp, 1.0_dp]
    options%periodic_axes = periodic_axes
    options%collision_mode = "open"
    active = [.false., .true.]
    first = [1, 1]
    last = [0, 1]
    escape_boundary_count = 0.0_dp
    escape_boundary_charge = 0.0_dp
    impact_boundary_count = 0.0_dp
    impact_boundary_charge = 0.0_dp
    impact_boundary_volume = 0.0_dp
    total_escape_weight = 0.0_dp
    total_impact_weight = 0.0_dp

    call advance_active_particles_for_regions( &
      particles, particle_count=1, region_active=active, region_first=first, region_last=last, &
      field=field, options=options, &
      field_grid=regions%field_grid, charging_table=charging_disabled, &
      charging_mode="fixed", surface_mesh=surface_mesh, finbound_geometry=finbound_disabled, &
      escape_boundary_count=escape_boundary_count, &
      escape_boundary_charge=escape_boundary_charge, total_escape_weight=total_escape_weight, &
      impact_boundary_count=impact_boundary_count, impact_boundary_charge=impact_boundary_charge, &
      impact_boundary_volume=impact_boundary_volume, total_impact_weight=total_impact_weight, &
      flux=flux_disabled &
    )

    call assert_close("secondary escape boundary count", escape_boundary_count(2, 2), 4.0_dp)
    call assert_close("secondary escape boundary charge", escape_boundary_charge(2, 2), 1.0_dp)
    call assert_close("secondary total escape", total_escape_weight(2), 4.0_dp)
    call assert_close("primary escape untouched", total_escape_weight(1), 0.0_dp)
  end subroutine test_region_boundary_diagnostics
end program test_ohhelp_regions
