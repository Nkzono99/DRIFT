module drift_integrator
  use drift_field, only: t_UniformField
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  implicit none
  private

  public :: cross_product
  public :: lorentz_acceleration
  public :: advance_uniform
  public :: advance_uniform_particle
  public :: advance_uniform_particle_with_gravity

contains

  pure function cross_product(a, b) result(c)
    real(dp), intent(in) :: a(3)
    real(dp), intent(in) :: b(3)
    real(dp) :: c(3)

    c(1) = a(2) * b(3) - a(3) * b(2)
    c(2) = a(3) * b(1) - a(1) * b(3)
    c(3) = a(1) * b(2) - a(2) * b(1)
  end function cross_product

  pure function lorentz_acceleration(velocity, charge, mass, field) result(acceleration)
    real(dp), intent(in) :: velocity(3)
    real(dp), intent(in) :: charge
    real(dp), intent(in) :: mass
    type(t_UniformField), intent(in) :: field
    real(dp) :: acceleration(3)

    if (mass <= 0.0_dp) then
      acceleration = 0.0_dp
      return
    end if

    acceleration = (charge / mass) * (field%electric + cross_product(velocity, field%magnetic))
  end function lorentz_acceleration

  pure subroutine advance_uniform(position, velocity, charge, mass, electric_field, magnetic_field, dt)
    real(dp), intent(inout) :: position(3)
    real(dp), intent(inout) :: velocity(3)
    real(dp), intent(in) :: charge
    real(dp), intent(in) :: mass
    real(dp), intent(in) :: electric_field(3)
    real(dp), intent(in) :: magnetic_field(3)
    real(dp), intent(in) :: dt
    type(t_UniformField) :: field
    real(dp) :: acceleration(3)

    field = t_UniformField(electric=electric_field, magnetic=magnetic_field)
    acceleration = lorentz_acceleration(velocity, charge, mass, field)
    velocity = velocity + dt * acceleration
    position = position + dt * velocity
  end subroutine advance_uniform

  pure subroutine advance_uniform_particle(particle, field, dt)
    type(t_DustParticle), intent(inout) :: particle
    type(t_UniformField), intent(in) :: field
    real(dp), intent(in) :: dt
    real(dp) :: acceleration(3)

    acceleration = lorentz_acceleration(particle%velocity, particle%charge, particle%mass, field)
    particle%velocity = particle%velocity + dt * acceleration
    particle%position = particle%position + dt * particle%velocity
  end subroutine advance_uniform_particle

  pure subroutine advance_uniform_particle_with_gravity(particle, field, gravity, dt)
    type(t_DustParticle), intent(inout) :: particle
    type(t_UniformField), intent(in) :: field
    real(dp), intent(in) :: gravity(3)
    real(dp), intent(in) :: dt
    real(dp) :: acceleration(3)

    acceleration = lorentz_acceleration(particle%velocity, particle%charge, particle%mass, field) + gravity
    particle%velocity = particle%velocity + dt * acceleration
    particle%position = particle%position + dt * particle%velocity
  end subroutine advance_uniform_particle_with_gravity
end module drift_integrator
