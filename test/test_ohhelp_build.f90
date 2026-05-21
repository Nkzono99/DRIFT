program test_ohhelp_build
  use drift_kinds, only: dp
  use drift_ohhelp, only: OH_PCL_ALIVE, oh_particle
  use drift_ohhelp_spatial, only: build_ohhelp_particle_buffer, dust_particle_to_ohhelp, ohhelp_grid_coordinate, &
    ohhelp_owner_rank_for_position, restore_dust_particle_from_ohhelp, t_OhhelpParticleSidecar
  use drift_particle, only: t_DustParticle
  use drift_simulation_types, only: t_FieldGrid
  use test_helpers, only: assert_close, assert_close_vec, assert_equal_int
  implicit none

  call test_ohhelp_particle_adapter()
  call test_ohhelp_sidecar_restores_full_dust_state()

  print *, "test_ohhelp_build: all tests passed."

contains

  subroutine test_ohhelp_particle_adapter()
    type(t_FieldGrid) :: field_grid
    type(t_DustParticle) :: particle
    type(oh_particle) :: mapped
    real(dp) :: coordinate(3)
    integer :: owner

    field_grid%enabled = .true.
    field_grid%shape = [4, 2, 1]
    field_grid%lower = [10.0_dp, 20.0_dp, 0.0_dp]
    field_grid%spacing = [2.0_dp, 5.0_dp, 1.0_dp]

    particle%id = 42
    particle%position = [15.0_dp, 24.0_dp, 0.0_dp]
    particle%velocity = [4.0_dp, 10.0_dp, 1.0_dp]
    particle%size_bin = 2

    coordinate = ohhelp_grid_coordinate(field_grid, particle%position)
    owner = ohhelp_owner_rank_for_position(field_grid, particle%position, [2, 1, 1])
    call dust_particle_to_ohhelp(particle, field_grid, [2, 1, 1], mapped, owner=owner, dt=0.5_dp)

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
  end subroutine test_ohhelp_particle_adapter

  subroutine test_ohhelp_sidecar_restores_full_dust_state()
    type(t_FieldGrid) :: field_grid
    type(t_DustParticle), allocatable :: particles(:)
    type(t_DustParticle) :: restored
    type(oh_particle), allocatable :: pbuf(:)
    type(t_OhhelpParticleSidecar) :: sidecar
    integer, allocatable :: owners(:)
    logical :: found

    field_grid%enabled = .true.
    field_grid%shape = [4, 2, 1]
    field_grid%lower = [10.0_dp, 20.0_dp, 0.0_dp]
    field_grid%spacing = [2.0_dp, 5.0_dp, 1.0_dp]

    allocate (particles(2))
    particles(1)%id = 11
    particles(1)%position = [11.0_dp, 21.0_dp, 0.0_dp]
    particles(1)%velocity = [2.0_dp, 5.0_dp, 0.0_dp]
    particles(1)%radius = 1.0e-6_dp
    particles(1)%mass = 2.0_dp
    particles(1)%charge = -3.0_dp
    particles(1)%weight = 4.0_dp
    particles(1)%source_time = 5.0_dp
    particles(1)%flight_time = 6.0_dp
    particles(1)%flight_distance = 7.0_dp
    particles(1)%source_face = 101
    particles(1)%size_bin = 1
    particles(1)%status = 0
    particles(2) = particles(1)
    particles(2)%id = 22
    particles(2)%position = [15.0_dp, 24.0_dp, 0.0_dp]
    particles(2)%velocity = [4.0_dp, 10.0_dp, 0.0_dp]
    particles(2)%radius = 2.0e-6_dp
    particles(2)%charge = -6.0_dp
    particles(2)%source_face = 202
    particles(2)%size_bin = 2

    call build_ohhelp_particle_buffer(particles, field_grid, [2, 1, 1], pbuf, owners, sidecar, dt=0.5_dp)
    pbuf(2)%x = pbuf(2)%x + 0.25_dp
    pbuf(2)%vx = pbuf(2)%vx + 0.5_dp
    call restore_dust_particle_from_ohhelp(pbuf(2), field_grid, sidecar, restored, found, dt=0.5_dp)

    call assert_equal_int("OhHelp pbuf count", size(pbuf), 2)
    call assert_equal_int("OhHelp sidecar owner", owners(2), 1)
    call assert_equal_int("OhHelp sidecar restored found", merge(1, 0, found), 1)
    call assert_equal_int("OhHelp sidecar id", restored%id, 22)
    call assert_close_vec("OhHelp sidecar position", restored%position, [15.5_dp, 24.0_dp, 0.0_dp])
    call assert_close_vec("OhHelp sidecar velocity", restored%velocity, [6.0_dp, 10.0_dp, 0.0_dp])
    call assert_close("OhHelp sidecar radius", restored%radius, particles(2)%radius)
    call assert_close("OhHelp sidecar charge", restored%charge, particles(2)%charge)
    call assert_close("OhHelp sidecar weight", restored%weight, particles(2)%weight)
    call assert_equal_int("OhHelp sidecar source face", restored%source_face, particles(2)%source_face)
    call assert_equal_int("OhHelp sidecar size bin", restored%size_bin, particles(2)%size_bin)
  end subroutine test_ohhelp_sidecar_restores_full_dust_state
end program test_ohhelp_build
