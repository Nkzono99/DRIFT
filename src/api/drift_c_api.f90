module drift_c_api
  use, intrinsic :: iso_c_binding, only: c_double
  use drift_integrator, only: advance_uniform
  implicit none
  private

  public :: drift_advance_uniform_c

contains

  subroutine drift_advance_uniform_c(position, velocity, charge, mass, electric_field, magnetic_field, dt) &
      bind(c, name="drift_advance_uniform")
    real(c_double), intent(inout) :: position(3)
    real(c_double), intent(inout) :: velocity(3)
    real(c_double), intent(in), value :: charge
    real(c_double), intent(in), value :: mass
    real(c_double), intent(in) :: electric_field(3)
    real(c_double), intent(in) :: magnetic_field(3)
    real(c_double), intent(in), value :: dt

    call advance_uniform(position, velocity, charge, mass, electric_field, magnetic_field, dt)
  end subroutine drift_advance_uniform_c
end module drift_c_api

