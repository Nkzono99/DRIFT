module drift_simulator
  use drift_field, only: t_UniformField
  use drift_integrator, only: advance_uniform_particle
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  implicit none
  private

  public :: t_DriftSimulation
  public :: run_uniform_steps

  type :: t_DriftSimulation
    type(t_UniformField) :: field
    real(dp) :: dt = 0.0_dp
    integer :: step = 0
  end type t_DriftSimulation

contains

  pure subroutine run_uniform_steps(particle, simulation, nsteps)
    type(t_DustParticle), intent(inout) :: particle
    type(t_DriftSimulation), intent(inout) :: simulation
    integer, intent(in) :: nsteps
    integer :: istep

    do istep = 1, max(0, nsteps)
      call advance_uniform_particle(particle, simulation%field, simulation%dt)
      simulation%step = simulation%step + 1
    end do
  end subroutine run_uniform_steps
end module drift_simulator

