program test_ohhelp_build
  use drift_kinds, only: dp
  use drift_ohhelp, only: OH_PCL_ALIVE, oh_particle
  use drift_ohhelp_spatial, only: dust_particle_to_ohhelp, ohhelp_grid_coordinate, &
    ohhelp_owner_rank_for_position, restore_dust_particle_payload_from_ohhelp
  use drift_particle, only: t_DustParticle
  use drift_simulation_types, only: t_FieldGrid
  use test_helpers, only: assert_close, assert_close_vec, assert_equal_int
  implicit none

  call test_ohhelp_particle_adapter()
  call test_ohhelp_particle_payload_roundtrip()

  print *, "test_ohhelp_build: all tests passed."

contains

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
    call assert_equal_int("OhHelp payload source face", restored%source_face, particle%source_face)
    call assert_equal_int("OhHelp payload size bin", restored%size_bin, particle%size_bin)
  end subroutine test_ohhelp_particle_payload_roundtrip

end program test_ohhelp_build
