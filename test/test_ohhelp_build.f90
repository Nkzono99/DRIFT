program test_ohhelp_build
  use drift_field, only: t_UniformField
  use drift_finbound_collision, only: configure_finbound_geometry, destroy_finbound_geometry, t_FinboundCollisionGeometry
  use drift_flux_accumulator_ops, only: allocate_flux_storage
  use drift_kinds, only: dp
  use drift_ohhelp, only: OH_PCL_ALIVE, oh_particle
  use drift_ohhelp_particle_advance, only: advance_ohhelp_particle_state
  use drift_ohhelp_runtime, only: clear_ohhelp_runtime_state, configure_ohhelp_runtime_state, t_OhhelpRuntimeState
  use drift_ohhelp_spatial, only: append_ohhelp_particle_to_primary, dust_particle_to_ohhelp, ohhelp_grid_coordinate, &
    ohhelp_owner_rank_for_position, restore_dust_particle_payload_from_ohhelp, &
    restore_particles_from_ohhelp_buffer, sync_particles_to_ohhelp_buffer_by_region_ranges
  use drift_simulator_ohhelp, only: advance_ohhelp_particle_buffer, materialize_ohhelp_particle_view
  use drift_particle, only: t_DustParticle
  use drift_simulation_particles, only: t_ParticleAdvanceOptions
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator, t_SurfaceMesh
  use test_helpers, only: assert_close, assert_close_vec, assert_equal_int
  implicit none

  call test_ohhelp_particle_adapter()
  call test_ohhelp_particle_payload_roundtrip()
  call test_ohhelp_single_primary_append()
  call test_ohhelp_buffer_sync()
  call test_ohhelp_buffer_advance()
  call test_collision_timing_and_periodicity()

  print *, "test_ohhelp_build: all tests passed."

contains

  subroutine test_collision_timing_and_periodicity()
    type(t_DustParticle) :: particle
    type(oh_particle) :: mapped
    type(t_UniformField) :: field
    type(t_FieldGrid) :: ownership_grid, field_grid
    type(t_ChargingTable) :: table
    type(t_SurfaceMesh) :: surface
    type(t_FinboundCollisionGeometry) :: geometry
    type(t_ParticleAdvanceOptions) :: options
    type(t_FluxAccumulator) :: flux
    real(dp), parameter :: dt = 0.1_dp, radius = 1.0e-6_dp, eps0 = 8.8541878128e-12_dp
    real(dp), parameter :: capacitance = 4.0_dp * acos(-1.0_dp) * eps0 * radius
    real(dp) :: params(1, 12), centers(3, 4), starts(3, 4), velocities(3, 4), hit_x(4), elapsed(4)
    real(dp) :: escape_count(6), escape_charge(6), impact_count(6), impact_charge(6), impact_volume(6)
    real(dp) :: escape_weight, impact_weight, expected_psi
    integer :: i, nodes(3)

    nodes = 1
    ownership_grid%enabled = .true.
    ownership_grid%shape = [3, 3, 3]
    ownership_grid%spacing = 0.5_dp
    options%domain_configured = .true.
    options%domain_upper = 1.0_dp
    options%electrostatic_enabled = .false.
    flux%enabled = .true.
    flux%grid_shape = [2, 2, 2]
    flux%nsize = 1
    flux%upper = 1.0_dp
    flux%spacing = 0.5_dp
    flux%cell_volume = product(flux%spacing)
    call allocate_flux_storage(flux, 8)

    starts(:, 1) = [0.9_dp, 0.5_dp, 0.5_dp]
    starts(:, 2) = [0.9_dp, 0.7_dp, 0.5_dp]
    starts(:, 3) = starts(:, 1)
    starts(:, 4) = [0.9_dp, 0.9_dp, 0.5_dp]
    centers(:, 1) = [0.1_dp, 0.5_dp, 0.5_dp]
    centers(:, 2) = centers(:, 1)
    centers(:, 3) = [0.97_dp, 0.5_dp, 0.5_dp]
    centers(:, 4) = [0.1_dp, 0.1_dp, 0.5_dp]
    velocities = 0.0_dp
    velocities(1, :) = 3.0_dp
    velocities(2, 4) = 3.0_dp
    hit_x = [0.05_dp, 0.2_dp, 0.92_dp, 0.1_dp - 0.05_dp / sqrt(2.0_dp)]
    elapsed = [0.05_dp, dt, (hit_x(3) - 0.9_dp) / 3.0_dp, (hit_x(4) + 0.1_dp) / 3.0_dp]
    options%periodic_axes = [.true., .true., .false.]
    escape_count = 0.0_dp
    escape_charge = 0.0_dp
    impact_count = 0.0_dp
    impact_charge = 0.0_dp
    impact_volume = 0.0_dp
    escape_weight = 0.0_dp
    impact_weight = 0.0_dp

    do i = 1, size(elapsed)
      params = 0.0_dp
      params(1, 1:3) = centers(:, i)
      params(1, 4) = 0.05_dp
      call configure_finbound_geometry(geometry, [19], [0], params)
      particle%position = starts(:, i)
      particle%velocity = velocities(:, i)
      particle%radius = radius
      call dust_particle_to_ohhelp(particle, ownership_grid, nodes, mapped, dt=dt)
      call advance_ohhelp_particle_state(mapped, ownership_grid, nodes, dt, field, options, field_grid, table, &
        "fixed", surface, geometry, escape_count, escape_charge, escape_weight, impact_count, impact_charge, &
        impact_volume, impact_weight, flux)
      call assert_equal_int("first periodic collision status", mapped%status, merge(0, 2, i == 2))
      call assert_close("first periodic collision position", mapped%x * ownership_grid%spacing(1), hit_x(i))
      call assert_close("first periodic collision time", mapped%flight_time, elapsed(i))
      call assert_close("first periodic collision distance", mapped%flight_distance, &
        elapsed(i) * norm2(velocities(:, i)))
    end do
    call assert_close("periodic impacts deposited", sum(flux%impact_count), 3.0_dp)
    call destroy_finbound_geometry(geometry)

    options%periodic_axes = .false.
    table%enabled = .true.
    table%shape = ownership_grid%shape
    table%spacing = ownership_grid%spacing
    table%nsize = 1
    allocate (table%psi_eq(27), table%tau_q(27), table%currents(27, 3, 1))
    table%psi_eq = -3.0_dp
    table%tau_q = 1.0_dp
    table%psi_grid = [-6.0_dp, -3.0_dp, 0.0_dp]
    do i = 1, size(table%psi_grid)
      table%currents(:, i, 1) = -(4.0_dp * eps0 / radius) * (table%psi_grid(i) + 3.0_dp)
    end do
    particle%position = [0.5_dp, 0.5_dp, 0.0001_dp]
    particle%velocity = [0.0_dp, 0.0_dp, -0.1_dp]
    call dust_particle_to_ohhelp(particle, ownership_grid, nodes, mapped, dt=dt)
    call advance_ohhelp_particle_state(mapped, ownership_grid, nodes, dt, field, options, field_grid, table, &
      "current_balance", surface, geometry, escape_count, escape_charge, escape_weight, impact_count, impact_charge, &
      impact_volume, impact_weight, flux)
    expected_psi = -3.0_dp * 0.001_dp / 1.001_dp
    call assert_equal_int("partial-step boundary impact", mapped%status, 2)
    call assert_close("partial-step flight time", mapped%flight_time, 0.001_dp)
    call assert_close("partial-step impact charge in capacitance units", impact_charge(5) / capacitance, expected_psi)
  end subroutine test_collision_timing_and_periodicity

  subroutine test_ohhelp_particle_adapter()
    type(t_FieldGrid) :: field_grid
    type(t_DustParticle) :: particle
    type(oh_particle) :: mapped
    real(dp) :: coordinate(3)
    integer :: nodes(3)
    integer :: owner

    nodes = [2, 1, 1]
    field_grid%enabled = .true.
    field_grid%shape = [4, 2, 1]
    field_grid%lower = [10.0_dp, 20.0_dp, 0.0_dp]
    field_grid%spacing = [2.0_dp, 5.0_dp, 1.0_dp]

    particle%id = 42
    particle%position = [15.0_dp, 24.0_dp, 0.0_dp]
    particle%velocity = [4.0_dp, 10.0_dp, 1.0_dp]
    particle%radius = 1.25e-6_dp
    particle%mass = 3.0_dp
    particle%charge = -4.0_dp
    particle%weight = 5.0_dp
    particle%source_time = 6.0_dp
    particle%flight_time = 7.0_dp
    particle%flight_distance = 8.0_dp
    particle%source_area = 9.0_dp
    particle%source_face = 9
    particle%size_bin = 2
    particle%status = 0

    coordinate = ohhelp_grid_coordinate(field_grid, particle%position)
    owner = ohhelp_owner_rank_for_position(field_grid, particle%position, nodes)
    call dust_particle_to_ohhelp(particle, field_grid, nodes, mapped, owner=owner, dt=0.5_dp)

    call assert_close_vec("OhHelp grid coordinate", coordinate, [2.5_dp, 0.8_dp, 0.0_dp])
    call assert_equal_int("OhHelp owner rank", owner, 1)
    call assert_close("OhHelp x", mapped%x, 2.5_dp)
    call assert_close("OhHelp y", mapped%y, 0.8_dp)
    call assert_close("OhHelp vx", mapped%vx, 1.0_dp)
    call assert_close("OhHelp vy", mapped%vy, 1.0_dp)
    call assert_equal_int("OhHelp pid", mapped%pid, 42)
    call assert_equal_int("OhHelp preside", mapped%preside, OH_PCL_ALIVE)
    call assert_equal_int("OhHelp nid", int(mapped%nid), 1)
    call assert_equal_int("OhHelp spec", mapped%spec, 3)
    call assert_close("OhHelp radius payload", mapped%radius, particle%radius)
    call assert_close("OhHelp charge payload", mapped%charge, particle%charge)
    call assert_close("OhHelp source area payload", mapped%source_area, particle%source_area)
    call assert_equal_int("OhHelp source face payload", mapped%source_face, particle%source_face)
    call assert_equal_int("OhHelp size bin payload", mapped%size_bin, particle%size_bin)
  end subroutine test_ohhelp_particle_adapter

  subroutine test_ohhelp_particle_payload_roundtrip()
    type(t_FieldGrid) :: field_grid
    type(t_DustParticle) :: particle
    type(t_DustParticle) :: restored
    type(oh_particle) :: mapped
    integer :: nodes(3)

    nodes = [2, 1, 1]
    field_grid%enabled = .true.
    field_grid%shape = [4, 2, 1]
    field_grid%lower = [10.0_dp, 20.0_dp, 0.0_dp]
    field_grid%spacing = [2.0_dp, 5.0_dp, 1.0_dp]

    particle%id = 52
    particle%position = [15.0_dp, 24.0_dp, 0.0_dp]
    particle%velocity = [4.0_dp, 10.0_dp, 0.0_dp]
    particle%radius = 2.0e-6_dp
    particle%mass = 2.5_dp
    particle%charge = -6.0_dp
    particle%weight = 3.5_dp
    particle%source_time = 4.5_dp
    particle%flight_time = 5.5_dp
    particle%flight_distance = 6.5_dp
    particle%source_area = 7.5_dp
    particle%source_face = 202
    particle%size_bin = 2
    particle%status = 0

    call dust_particle_to_ohhelp(particle, field_grid, nodes, mapped, dt=0.5_dp)
    mapped%x = mapped%x + 0.25_dp
    mapped%vx = mapped%vx + 0.5_dp
    call restore_dust_particle_payload_from_ohhelp(mapped, field_grid, restored, dt=0.5_dp)

    call assert_equal_int("OhHelp payload id", restored%id, particle%id)
    call assert_close_vec("OhHelp payload position", restored%position, [15.5_dp, 24.0_dp, 0.0_dp])
    call assert_close_vec("OhHelp payload velocity", restored%velocity, [6.0_dp, 10.0_dp, 0.0_dp])
    call assert_close("OhHelp payload radius", restored%radius, particle%radius)
    call assert_close("OhHelp payload mass", restored%mass, particle%mass)
    call assert_close("OhHelp payload charge", restored%charge, particle%charge)
    call assert_close("OhHelp payload weight", restored%weight, particle%weight)
    call assert_close("OhHelp payload source time", restored%source_time, particle%source_time)
    call assert_close("OhHelp payload flight time", restored%flight_time, particle%flight_time)
    call assert_close("OhHelp payload flight distance", restored%flight_distance, particle%flight_distance)
    call assert_close("OhHelp payload source area", restored%source_area, particle%source_area)
    call assert_equal_int("OhHelp payload source face", restored%source_face, particle%source_face)
    call assert_equal_int("OhHelp payload size bin", restored%size_bin, particle%size_bin)
  end subroutine test_ohhelp_particle_payload_roundtrip

  subroutine test_ohhelp_single_primary_append()
    type(oh_particle) :: pbuf(4)
    type(oh_particle) :: particle
    integer :: pbase(3)

    call reset_ohhelp_particles(pbuf)
    call reset_ohhelp_particle(particle)
    pbase = [0, 1, 3]
    pbuf(1)%pid = 10
    pbuf(2)%pid = 20
    pbuf(3)%pid = 30
    particle%pid = 99

    call append_ohhelp_particle_to_primary(particle, pbuf, pbase)

    call assert_equal_int("single append primary count", pbase(2), 2)
    call assert_equal_int("single append total count", pbase(3), 4)
    call assert_equal_int("single append existing primary", pbuf(1)%pid, 10)
    call assert_equal_int("single append inserted primary", pbuf(2)%pid, 99)
    call assert_equal_int("single append preserves secondary first", pbuf(3)%pid, 20)
    call assert_equal_int("single append preserves secondary last", pbuf(4)%pid, 30)
  end subroutine test_ohhelp_single_primary_append

  subroutine reset_ohhelp_particles(particles)
    type(oh_particle), intent(out) :: particles(:)
    integer :: i

    do i = 1, size(particles)
      call reset_ohhelp_particle(particles(i))
    end do
  end subroutine reset_ohhelp_particles

  subroutine reset_ohhelp_particle(particle)
    type(oh_particle), intent(out) :: particle

    particle%x = 0.0_dp
    particle%y = 0.0_dp
    particle%z = 0.0_dp
    particle%vx = 0.0_dp
    particle%vy = 0.0_dp
    particle%vz = 0.0_dp
    particle%radius = 0.0_dp
    particle%mass = 0.0_dp
    particle%charge = 0.0_dp
    particle%weight = 0.0_dp
    particle%source_time = 0.0_dp
    particle%flight_time = 0.0_dp
    particle%flight_distance = 0.0_dp
    particle%source_area = 0.0_dp
    particle%pid = 0
    particle%preside = 0
    particle%trace_id = 0
    particle%nid = 0
    particle%spec = 0
    particle%source_face = 0
    particle%size_bin = 0
    particle%status = 0
  end subroutine reset_ohhelp_particle

  subroutine test_ohhelp_buffer_sync()
    type(t_FieldGrid) :: field_grid
    type(t_DustParticle) :: particles(4)
    type(t_DustParticle) :: restored(4)
    type(oh_particle) :: pbuf(4)
    integer :: pbase(3)
    integer :: nodes(3)
    integer :: particle_count
    logical :: region_active(2)
    integer :: region_first(2)
    integer :: region_last(2)

    nodes = [2, 1, 1]
    field_grid%enabled = .true.
    field_grid%shape = [4, 2, 1]
    field_grid%lower = [10.0_dp, 20.0_dp, 0.0_dp]
    field_grid%spacing = [2.0_dp, 5.0_dp, 1.0_dp]

    particles = t_DustParticle()
    particles(1)%id = 101
    particles(1)%position = [11.0_dp, 20.0_dp, 0.0_dp]
    particles(1)%velocity = [2.0_dp, 0.0_dp, 0.0_dp]
    particles(1)%mass = 1.0_dp
    particles(1)%weight = 1.0_dp
    particles(1)%status = 0
    particles(2)%id = 102
    particles(2)%status = 2
    particles(3)%id = 103
    particles(3)%position = [15.0_dp, 25.0_dp, 0.0_dp]
    particles(3)%velocity = [4.0_dp, 5.0_dp, 0.0_dp]
    particles(3)%mass = 2.0_dp
    particles(3)%weight = 3.0_dp
    particles(3)%status = 0

    region_active = [.true., .false.]
    region_first = [1, 1]
    region_last = [3, 0]
    call sync_particles_to_ohhelp_buffer_by_region_ranges( &
      particles, 3, field_grid, nodes, pbuf, pbase, region_active, region_first, region_last, dt=0.5_dp &
    )
    call assert_equal_int("OhHelp sync primary base", pbase(2), 2)
    call assert_equal_int("OhHelp sync total base", pbase(3), 2)
    call assert_equal_int("OhHelp sync first pid", pbuf(1)%pid, 101)
    call assert_equal_int("OhHelp sync skips inactive pid", pbuf(2)%pid, 103)

    pbase = [0, 1, 2]
    pbuf(2)%x = pbuf(2)%x + 0.5_dp
    restored = particles
    particle_count = 3
    call restore_particles_from_ohhelp_buffer(pbuf, pbase, field_grid, restored, particle_count, dt=0.5_dp)
    call assert_equal_int("OhHelp restore count keeps active only", particle_count, 2)
    call assert_equal_int("OhHelp restore primary pid", restored(1)%id, 101)
    call assert_equal_int("OhHelp restore secondary pid", restored(2)%id, 103)
    call assert_close_vec("OhHelp restore secondary position", restored(2)%position, [16.0_dp, 25.0_dp, 0.0_dp])
  end subroutine test_ohhelp_buffer_sync

  subroutine test_ohhelp_buffer_advance()
    type(t_OhhelpRuntimeState) :: state
    type(t_FieldGrid) :: ownership_grid
    type(t_FieldGrid) :: region_grid(2)
    type(t_ChargingTable) :: charging_table(2)
    type(t_FluxAccumulator) :: flux(2)
    type(t_FinboundCollisionGeometry) :: finbound(2)
    type(t_SurfaceMesh) :: surface_mesh
    type(t_UniformField) :: field
    type(t_ParticleAdvanceOptions) :: options
    type(t_DustParticle), allocatable :: particles(:)
    type(t_DustParticle) :: particle
    real(dp) :: escape_boundary_count(6, 2)
    real(dp) :: escape_boundary_charge(6, 2)
    real(dp) :: impact_boundary_count(6, 2)
    real(dp) :: impact_boundary_charge(6, 2)
    real(dp) :: impact_boundary_volume(6, 2)
    real(dp) :: total_escape_weight(2)
    real(dp) :: total_impact_weight(2)
    logical :: periodic_axes(3)
    logical :: region_active(2)
    integer :: region_first(2)
    integer :: region_last(2)
    integer :: particle_count
    integer :: nodes(3)

    nodes = [1, 1, 1]
    periodic_axes = [.false., .false., .false.]
    ownership_grid%enabled = .true.
    ownership_grid%shape = [8, 1, 1]
    ownership_grid%lower = [0.0_dp, 0.0_dp, 0.0_dp]
    ownership_grid%spacing = [1.0_dp, 1.0_dp, 1.0_dp]
    call configure_ohhelp_runtime_state(state, ownership_grid%shape, nodes, periodic_axes, 4, nspec=1)

    allocate (particles(4))
    particles = t_DustParticle()
    particle%id = 201
    particle%position = [1.0_dp, 0.0_dp, 0.0_dp]
    particle%velocity = [2.0_dp, 0.0_dp, 0.0_dp]
    particle%mass = 1.0_dp
    particle%weight = 1.0_dp
    particle%status = 0
    call dust_particle_to_ohhelp(particle, ownership_grid, nodes, state%pbuf(1), dt=0.5_dp)
    state%pbase = [0, 1, 1]
    particles(1) = particle
    particle_count = 1

    options%dt = 0.5_dp
    options%electrostatic_enabled = .false.
    escape_boundary_count = 0.0_dp
    escape_boundary_charge = 0.0_dp
    impact_boundary_count = 0.0_dp
    impact_boundary_charge = 0.0_dp
    impact_boundary_volume = 0.0_dp
    total_escape_weight = 0.0_dp
    total_impact_weight = 0.0_dp
    region_active = [.true., .false.]
    region_first = [1, 1]
    region_last = [1, 0]
    call advance_ohhelp_particle_buffer( &
      state, ownership_grid, nodes, 0.5_dp, region_active, region_first, region_last, &
      field, options, region_grid, charging_table, "constant", surface_mesh, finbound, &
      escape_boundary_count, escape_boundary_charge, total_escape_weight, impact_boundary_count, &
      impact_boundary_charge, impact_boundary_volume, total_impact_weight, flux &
    )

    call assert_equal_int("OhHelp direct advance active count", state%pbase(3), 1)
    call assert_close("OhHelp direct advance pbuf x", state%pbuf(1)%x, 2.0_dp)
    call materialize_ohhelp_particle_view(state, ownership_grid, particles, particle_count, dt=0.5_dp)
    call assert_equal_int("OhHelp direct advance particle view count", particle_count, 1)
    call assert_close_vec("OhHelp direct advance view position", particles(1)%position, [2.0_dp, 0.0_dp, 0.0_dp])
    call clear_ohhelp_runtime_state(state)
  end subroutine test_ohhelp_buffer_advance

end program test_ohhelp_build
