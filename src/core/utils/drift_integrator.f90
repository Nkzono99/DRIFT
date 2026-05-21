module drift_integrator
  use drift_field, only: t_UniformField
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  implicit none
  private

  public :: cross_product
  public :: boris_leapfrog_velocity_update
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

  pure function boris_leapfrog_velocity_update( &
      velocity_half, charge, mass, electric_field, magnetic_field, extra_acceleration, dt &
    ) &
      result(updated_velocity)
    ! Advance a leapfrog half-step velocity through E/B Boris rotation and explicit non-Lorentz kicks.
    real(dp), intent(in) :: velocity_half(3)
    real(dp), intent(in) :: charge
    real(dp), intent(in) :: mass
    real(dp), intent(in) :: electric_field(3)
    real(dp), intent(in) :: magnetic_field(3)
    real(dp), intent(in) :: extra_acceleration(3)
    real(dp), intent(in) :: dt
    real(dp) :: updated_velocity(3)
    real(dp) :: half_kick(3)
    real(dp) :: t_vector(3)
    real(dp) :: s_vector(3)
    real(dp) :: v_minus(3)
    real(dp) :: v_prime(3)
    real(dp) :: v_plus(3)
    real(dp) :: t2

    if (dt == 0.0_dp) then
      updated_velocity = velocity_half
      return
    end if
    if (mass <= 0.0_dp) then
      updated_velocity = velocity_half + dt * extra_acceleration
      return
    end if

    half_kick = 0.5_dp * dt * ((charge / mass) * electric_field + extra_acceleration)
    v_minus = velocity_half + half_kick
    t_vector = 0.5_dp * dt * (charge / mass) * magnetic_field
    t2 = dot_product(t_vector, t_vector)
    s_vector = 2.0_dp * t_vector / (1.0_dp + t2)
    v_prime = v_minus + cross_product(v_minus, t_vector)
    v_plus = v_minus + cross_product(v_prime, s_vector)
    updated_velocity = v_plus + half_kick
  end function boris_leapfrog_velocity_update

  pure subroutine advance_uniform(position, velocity, charge, mass, electric_field, magnetic_field, dt)
    real(dp), intent(inout) :: position(3)
    real(dp), intent(inout) :: velocity(3)
    real(dp), intent(in) :: charge
    real(dp), intent(in) :: mass
    real(dp), intent(in) :: electric_field(3)
    real(dp), intent(in) :: magnetic_field(3)
    real(dp), intent(in) :: dt

    velocity = boris_leapfrog_velocity_update( &
      velocity, charge, mass, electric_field, magnetic_field, extra_acceleration=[0.0_dp, 0.0_dp, 0.0_dp], dt=dt &
    )
    position = position + dt * velocity
  end subroutine advance_uniform

  pure subroutine advance_uniform_particle(particle, field, dt)
    type(t_DustParticle), intent(inout) :: particle
    type(t_UniformField), intent(in) :: field
    real(dp), intent(in) :: dt

    particle%velocity = boris_leapfrog_velocity_update( &
      particle%velocity, particle%charge, particle%mass, field%electric, field%magnetic, &
      extra_acceleration=[0.0_dp, 0.0_dp, 0.0_dp], dt=dt &
    )
    particle%position = particle%position + dt * particle%velocity
  end subroutine advance_uniform_particle

  pure subroutine advance_uniform_particle_with_gravity(particle, field, gravity, dt)
    type(t_DustParticle), intent(inout) :: particle
    type(t_UniformField), intent(in) :: field
    real(dp), intent(in) :: gravity(3)
    real(dp), intent(in) :: dt

    particle%velocity = boris_leapfrog_velocity_update( &
      particle%velocity, particle%charge, particle%mass, field%electric, field%magnetic, &
      extra_acceleration=gravity, dt=dt &
    )
    particle%position = particle%position + dt * particle%velocity
  end subroutine advance_uniform_particle_with_gravity
end module drift_integrator
