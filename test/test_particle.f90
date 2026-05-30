program test_particle
  use drift_kinds, only: dp
  use drift_particle, only: kinetic_energy, make_dust_particle, particle_potential
  use test_helpers, only: assert_close, assert_close_vec
  implicit none

  call test_constructor_sets_optional_values()
  call test_kinetic_energy()
  call test_particle_potential()

  print *, "test_particle: all tests passed."

contains

  subroutine test_constructor_sets_optional_values()
    use drift_particle, only: t_DustParticle
    real(dp) :: position(3)
    real(dp) :: velocity(3)
    type(t_DustParticle) :: particle

    position = [1.0_dp, 2.0_dp, 3.0_dp]
    velocity = [4.0_dp, 5.0_dp, 6.0_dp]
    particle = make_dust_particle(position, velocity, radius=0.5_dp, mass=2.0_dp, charge=-3.0_dp)

    call assert_close_vec("position", particle%position, position)
    call assert_close_vec("velocity", particle%velocity, velocity)
    call assert_close("radius", particle%radius, 0.5_dp)
    call assert_close("mass", particle%mass, 2.0_dp)
    call assert_close("charge", particle%charge, -3.0_dp)
  end subroutine test_constructor_sets_optional_values

  subroutine test_kinetic_energy()
    use drift_particle, only: t_DustParticle
    type(t_DustParticle) :: particle
    real(dp) :: position(3)
    real(dp) :: velocity(3)

    position = [0.0_dp, 0.0_dp, 0.0_dp]
    velocity = [3.0_dp, 4.0_dp, 0.0_dp]
    particle = make_dust_particle(position, velocity, mass=2.0_dp)
    call assert_close("kinetic energy", kinetic_energy(particle), 25.0_dp)
  end subroutine test_kinetic_energy

  subroutine test_particle_potential()
    use drift_particle, only: t_DustParticle
    type(t_DustParticle) :: particle
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp
    real(dp) :: position(3)
    real(dp) :: velocity(3)

    position = [0.0_dp, 0.0_dp, 0.0_dp]
    velocity = [0.0_dp, 0.0_dp, 0.0_dp]
    particle = make_dust_particle(position, velocity, radius=2.0e-6_dp, charge=4.0e-15_dp)
    call assert_close("particle potential", particle_potential(particle), &
      particle%charge / (4.0_dp * pi * epsilon_0 * particle%radius))

    particle%radius = 0.0_dp
    call assert_close("zero-radius particle potential", particle_potential(particle), 0.0_dp)
  end subroutine test_particle_potential
end program test_particle
