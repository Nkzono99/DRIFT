module drift_simulation_history
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_types, only: t_FluxAccumulator, t_TrajectoryHistory
  implicit none
  private

  public :: append_trajectory_snapshot, initialize_trajectory_history

contains

  subroutine initialize_trajectory_history(history, max_particles, max_records)
    type(t_TrajectoryHistory), intent(inout) :: history
    integer, intent(in) :: max_particles
    integer, intent(in) :: max_records

    history%max_particles = max(0, max_particles)
    history%max_records = max(0, max_records)
    if (allocated(history%record_count)) deallocate (history%record_count)
    if (allocated(history%t)) deallocate (history%t)
    if (allocated(history%x)) deallocate (history%x)
    if (allocated(history%y)) deallocate (history%y)
    if (allocated(history%z)) deallocate (history%z)
    if (allocated(history%vx)) deallocate (history%vx)
    if (allocated(history%vy)) deallocate (history%vy)
    if (allocated(history%vz)) deallocate (history%vz)
    if (allocated(history%q)) deallocate (history%q)
    if (allocated(history%psi)) deallocate (history%psi)
    if (allocated(history%cell_id)) deallocate (history%cell_id)
    if (history%max_particles <= 0 .or. history%max_records <= 0) return
    allocate ( &
      history%record_count(history%max_particles), &
      history%t(history%max_particles, history%max_records), &
      history%x(history%max_particles, history%max_records), &
      history%y(history%max_particles, history%max_records), &
      history%z(history%max_particles, history%max_records), &
      history%vx(history%max_particles, history%max_records), &
      history%vy(history%max_particles, history%max_records), &
      history%vz(history%max_particles, history%max_records), &
      history%q(history%max_particles, history%max_records), &
      history%psi(history%max_particles, history%max_records), &
      history%cell_id(history%max_particles, history%max_records) &
    )
    history%record_count = 0
    history%t = 0.0_dp
    history%x = 0.0_dp
    history%y = 0.0_dp
    history%z = 0.0_dp
    history%vx = 0.0_dp
    history%vy = 0.0_dp
    history%vz = 0.0_dp
    history%q = 0.0_dp
    history%psi = 0.0_dp
    history%cell_id = -1
  end subroutine initialize_trajectory_history

  subroutine append_trajectory_snapshot(history, particles, particle_count, time, flux)
    type(t_TrajectoryHistory), intent(inout) :: history
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    real(dp), intent(in) :: time
    type(t_FluxAccumulator), intent(in) :: flux
    integer :: iparticle
    integer :: record

    if (.not. allocated(history%record_count)) return
    do iparticle = 1, min(particle_count, history%max_particles)
      record = history%record_count(iparticle) + 1
      if (record > history%max_records) cycle
      history%record_count(iparticle) = record
      history%t(iparticle, record) = time
      history%x(iparticle, record) = particles(iparticle)%position(1)
      history%y(iparticle, record) = particles(iparticle)%position(2)
      history%z(iparticle, record) = particles(iparticle)%position(3)
      history%vx(iparticle, record) = particles(iparticle)%velocity(1)
      history%vy(iparticle, record) = particles(iparticle)%velocity(2)
      history%vz(iparticle, record) = particles(iparticle)%velocity(3)
      history%q(iparticle, record) = particles(iparticle)%charge
      history%psi(iparticle, record) = particle_potential(particles(iparticle))
      history%cell_id(iparticle, record) = trajectory_cell_id(flux, particles(iparticle)%position)
    end do
  end subroutine append_trajectory_snapshot

  integer function trajectory_cell_id(flux, position) result(cell_id)
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), intent(in) :: position(3)
    integer :: ijk(3)
    integer :: axis

    cell_id = -1
    if (.not. flux%enabled) return
    if (any(position < flux%lower) .or. any(position > flux%upper)) return
    do axis = 1, 3
      ijk(axis) = int(floor((position(axis) - flux%lower(axis)) / flux%spacing(axis))) + 1
      ijk(axis) = max(1, min(flux%grid_shape(axis), ijk(axis)))
    end do
    cell_id = ijk(1) + (ijk(2) - 1) * flux%grid_shape(1) + &
      (ijk(3) - 1) * flux%grid_shape(1) * flux%grid_shape(2) - 1
  end function trajectory_cell_id

  real(dp) function particle_potential(particle) result(psi)
    type(t_DustParticle), intent(in) :: particle
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp

    if (particle%radius > 0.0_dp) then
      psi = particle%charge / (4.0_dp * pi * epsilon_0 * particle%radius)
    else
      psi = 0.0_dp
    end if
  end function particle_potential
end module drift_simulation_history
