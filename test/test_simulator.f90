program test_simulator
  use drift_field, only: t_UniformField
  use drift_kinds, only: dp
  use drift_particle, only: make_dust_particle, t_DustParticle
  use drift_simulator, only: run_uniform_steps, t_DriftSimulation
  use test_helpers, only: assert_close_vec, assert_equal_int
  implicit none

  type(t_DustParticle) :: particle
  type(t_DriftSimulation) :: simulation
  real(dp) :: initial_position(3)
  real(dp) :: initial_velocity(3)
  real(dp) :: zero_field(3)

  initial_position = [0.0_dp, 0.0_dp, 0.0_dp]
  initial_velocity = [1.0_dp, 0.0_dp, 0.0_dp]
  zero_field = [0.0_dp, 0.0_dp, 0.0_dp]
  particle = make_dust_particle( &
    initial_position, &
    initial_velocity, &
    mass=1.0_dp, &
    charge=0.0_dp &
  )
  simulation%field = t_UniformField(electric=zero_field, magnetic=zero_field)
  simulation%dt = 0.25_dp

  call run_uniform_steps(particle, simulation, 4)

  call assert_close_vec("position", particle%position, [1.0_dp, 0.0_dp, 0.0_dp])
  call assert_equal_int("step", simulation%step, 4)

  print *, "test_simulator: all tests passed."
end program test_simulator
