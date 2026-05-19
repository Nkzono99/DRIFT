module drift_particle
  use drift_kinds, only: dp
  implicit none
  private

  public :: t_DustParticle
  public :: make_dust_particle
  public :: kinetic_energy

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
end module drift_particle
