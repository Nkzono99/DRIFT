program test_simulator
  use drift_field, only: t_UniformField
  use drift_kinds, only: dp
  use drift_particle, only: make_dust_particle, t_DustParticle
  use drift_simulator, only: run_uniform_steps, t_DriftSimulation
  use test_helpers, only: assert_close_vec, assert_equal_int
  implicit none

  type(t_DustParticle) :: particle
  type(t_DriftSimulation) :: simulation

  particle = make_dust_particle( &
    [0.0_dp, 0.0_dp, 0.0_dp], &
    [1.0_dp, 0.0_dp, 0.0_dp], &
    mass=1.0_dp, &
    charge=0.0_dp &
  )
  simulation%field = t_UniformField(electric=[0.0_dp, 0.0_dp, 0.0_dp], magnetic=[0.0_dp, 0.0_dp, 0.0_dp])
  simulation%dt = 0.25_dp

  call run_uniform_steps(particle, simulation, 4)

  call assert_close_vec("position", particle%position, [1.0_dp, 0.0_dp, 0.0_dp])
  call assert_equal_int("step", simulation%step, 4)

  print *, "test_simulator: all tests passed."
end program test_simulator

