module drift_particle
  use drift_kinds, only: dp
  implicit none
  private

  public :: t_DustParticle
  public :: make_dust_particle
  public :: kinetic_energy
  public :: particle_potential

  type :: t_DustParticle
    integer :: id = 0
    real(dp) :: position(3) = 0.0_dp
    real(dp) :: velocity(3) = 0.0_dp
    real(dp) :: radius = 0.0_dp
    real(dp) :: mass = 1.0_dp
    real(dp) :: charge = 0.0_dp
    real(dp) :: weight = 1.0_dp
    real(dp) :: source_time = 0.0_dp
    real(dp) :: flight_time = 0.0_dp
    real(dp) :: flight_distance = 0.0_dp
    real(dp) :: source_area = 1.0_dp
    integer :: source_face = 0
    integer :: size_bin = 0
    integer :: status = 0
  end type t_DustParticle

contains

  pure function make_dust_particle(position, velocity, radius, mass, charge) result(particle)
    real(dp), intent(in) :: position(3)
    real(dp), intent(in) :: velocity(3)
    real(dp), intent(in), optional :: radius
    real(dp), intent(in), optional :: mass
    real(dp), intent(in), optional :: charge
    type(t_DustParticle) :: particle

    particle%position = position
    particle%velocity = velocity
    if (present(radius)) particle%radius = radius
    if (present(mass)) particle%mass = mass
    if (present(charge)) particle%charge = charge
  end function make_dust_particle

  pure function kinetic_energy(particle) result(energy)
    type(t_DustParticle), intent(in) :: particle
    real(dp) :: energy

    energy = 0.5_dp * particle%mass * sum(particle%velocity * particle%velocity)
  end function kinetic_energy

  pure function particle_potential(particle) result(psi)
    type(t_DustParticle), intent(in) :: particle
    real(dp) :: psi
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp

    if (particle%radius > 0.0_dp) then
      psi = particle%charge / (4.0_dp * pi * epsilon_0 * particle%radius)
    else
      psi = 0.0_dp
    end if
  end function particle_potential
end module drift_particle
