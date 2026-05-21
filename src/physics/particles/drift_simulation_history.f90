module drift_simulation_history
  use drift_kinds, only: dp
  use drift_particle, only: particle_potential, t_DustParticle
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

  subroutine ensure_trajectory_particle_capacity(history, required_particles)
    type(t_TrajectoryHistory), intent(inout) :: history
    integer, intent(in) :: required_particles
    integer :: old_capacity
    integer :: new_capacity

    if (history%max_records <= 0) return
    if (required_particles <= history%max_particles) return
    old_capacity = history%max_particles
    new_capacity = max(required_particles, max(1, 2 * old_capacity))
    if (.not. allocated(history%record_count)) then
      call initialize_trajectory_history(history, new_capacity, history%max_records)
      return
    end if
    call grow_history_arrays(history, old_capacity, new_capacity)
  end subroutine ensure_trajectory_particle_capacity

  subroutine append_trajectory_snapshot(history, particles, particle_count, time, flux)
    type(t_TrajectoryHistory), intent(inout) :: history
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    real(dp), intent(in) :: time
    type(t_FluxAccumulator), intent(in) :: flux
    integer :: iparticle
    integer :: record

    if (.not. allocated(history%record_count)) return
    call ensure_trajectory_particle_capacity(history, particle_count)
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

  subroutine grow_history_arrays(history, old_capacity, new_capacity)
    type(t_TrajectoryHistory), intent(inout) :: history
    integer, intent(in) :: old_capacity
    integer, intent(in) :: new_capacity
    integer, allocatable :: old_record_count(:)
    integer, allocatable :: old_cell_id(:, :)
    real(dp), allocatable :: old_t(:, :)
    real(dp), allocatable :: old_x(:, :)
    real(dp), allocatable :: old_y(:, :)
    real(dp), allocatable :: old_z(:, :)
    real(dp), allocatable :: old_vx(:, :)
    real(dp), allocatable :: old_vy(:, :)
    real(dp), allocatable :: old_vz(:, :)
    real(dp), allocatable :: old_q(:, :)
    real(dp), allocatable :: old_psi(:, :)

    call move_alloc(history%record_count, old_record_count)
    call move_alloc(history%t, old_t)
    call move_alloc(history%x, old_x)
    call move_alloc(history%y, old_y)
    call move_alloc(history%z, old_z)
    call move_alloc(history%vx, old_vx)
    call move_alloc(history%vy, old_vy)
    call move_alloc(history%vz, old_vz)
    call move_alloc(history%q, old_q)
    call move_alloc(history%psi, old_psi)
    call move_alloc(history%cell_id, old_cell_id)
    call initialize_trajectory_history(history, new_capacity, history%max_records)
    if (old_capacity <= 0) return
    history%record_count(1:old_capacity) = old_record_count(1:old_capacity)
    history%t(1:old_capacity, :) = old_t(1:old_capacity, :)
    history%x(1:old_capacity, :) = old_x(1:old_capacity, :)
    history%y(1:old_capacity, :) = old_y(1:old_capacity, :)
    history%z(1:old_capacity, :) = old_z(1:old_capacity, :)
    history%vx(1:old_capacity, :) = old_vx(1:old_capacity, :)
    history%vy(1:old_capacity, :) = old_vy(1:old_capacity, :)
    history%vz(1:old_capacity, :) = old_vz(1:old_capacity, :)
    history%q(1:old_capacity, :) = old_q(1:old_capacity, :)
    history%psi(1:old_capacity, :) = old_psi(1:old_capacity, :)
    history%cell_id(1:old_capacity, :) = old_cell_id(1:old_capacity, :)
  end subroutine grow_history_arrays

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

end module drift_simulation_history
