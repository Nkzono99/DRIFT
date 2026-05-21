program test_ohhelp_build
  use drift_kinds, only: dp
  use drift_ohhelp, only: OH_PCL_ALIVE, oh_particle
  use drift_ohhelp_spatial, only: dust_particle_to_ohhelp, ohhelp_grid_coordinate, ohhelp_owner_rank_for_position
  use drift_particle, only: t_DustParticle
  use drift_simulation_types, only: t_FieldGrid
  use test_helpers, only: assert_close, assert_close_vec, assert_equal_int
  implicit none

  call test_ohhelp_particle_adapter()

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
end program test_ohhelp_build
