module drift_particle_storage
  use drift_particle, only: t_DustParticle
  implicit none
  private

  public :: ensure_particle_capacity

contains

  subroutine ensure_particle_capacity(particles, required_capacity)
    type(t_DustParticle), allocatable, intent(inout) :: particles(:)
    integer, intent(in) :: required_capacity
    type(t_DustParticle), allocatable :: old_particles(:)
    integer :: old_capacity
    integer :: new_capacity

    if (required_capacity <= 0) return
    if (allocated(particles)) then
      old_capacity = size(particles)
    else
      old_capacity = 0
    end if
    if (required_capacity <= old_capacity) return
    new_capacity = max(required_capacity, max(1, 2 * old_capacity))
    if (allocated(particles)) then
      call move_alloc(particles, old_particles)
      allocate (particles(new_capacity))
      if (old_capacity > 0) particles(1:old_capacity) = old_particles(1:old_capacity)
    else
      allocate (particles(new_capacity))
    end if
  end subroutine ensure_particle_capacity

end module drift_particle_storage
