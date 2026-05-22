module drift_ohhelp_spatial
  use drift_kinds, only: dp
  use drift_ohhelp, only: oh_particle
  use drift_ohhelp_particle_codec, only: dust_particle_to_ohhelp, ohhelp_grid_coordinate, &
    ohhelp_owner_rank_for_position, restore_dust_particle_payload_from_ohhelp
  use drift_particle, only: t_DustParticle
  use drift_simulation_types, only: t_FieldGrid
  implicit none
  private

  public :: dust_particle_to_ohhelp
  public :: ohhelp_grid_coordinate
  public :: ohhelp_owner_rank_for_position
  public :: restore_dust_particle_payload_from_ohhelp
  public :: append_ohhelp_particle_to_primary
  public :: append_particles_to_ohhelp_primary
  public :: restore_particles_from_ohhelp_buffer
  public :: sync_particles_to_ohhelp_buffer_by_region_ranges

contains

  subroutine sync_particles_to_ohhelp_buffer_by_region_ranges( &
    particles, particle_count, field_grid, nodes, pbuf, pbase, region_active, region_first, region_last, &
    primary_append_first, dt &
  )
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: nodes(3)
    type(oh_particle), intent(inout) :: pbuf(:)
    integer, intent(out) :: pbase(3)
    logical, intent(in) :: region_active(:)
    integer, intent(in) :: region_first(:)
    integer, intent(in) :: region_last(:)
    integer, intent(in), optional :: primary_append_first
    real(dp), intent(in), optional :: dt
    integer :: active_count
    integer :: append_first

    if (particle_count < 0 .or. particle_count > size(particles)) error stop "particle_count outside particle array"
    if (size(region_active) < 2 .or. size(region_first) < 2 .or. size(region_last) < 2) then
      error stop "OhHelp region ranges must include primary and secondary entries"
    end if

    active_count = 0
    if (region_active(1)) then
      call pack_particle_range(max(1, region_first(1)), min(particle_count, region_last(1)), active_count)
    end if
    append_first = particle_count + 1
    if (present(primary_append_first)) append_first = max(1, primary_append_first)
    if (append_first <= particle_count) then
      call pack_particle_range(append_first, particle_count, active_count)
    end if
    pbase(1) = 0
    pbase(2) = active_count
    if (region_active(2)) then
      call pack_particle_range(max(1, region_first(2)), min(particle_count, region_last(2)), active_count)
    end if
    pbase(3) = active_count

  contains

    subroutine pack_particle_range(first_particle, last_particle, count)
      integer, intent(in) :: first_particle
      integer, intent(in) :: last_particle
      integer, intent(inout) :: count
      integer :: iparticle

      if (last_particle < first_particle) return
      do iparticle = first_particle, last_particle
        if (particles(iparticle)%status /= 0) cycle
        count = count + 1
        if (count > size(pbuf)) error stop "OhHelp particle buffer is too small"
        call dust_particle_to_ohhelp(particles(iparticle), field_grid, nodes, pbuf(count), dt=dt)
      end do
    end subroutine pack_particle_range
  end subroutine sync_particles_to_ohhelp_buffer_by_region_ranges

  subroutine append_particles_to_ohhelp_primary(particles, first_particle, last_particle, field_grid, nodes, pbuf, pbase, dt)
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: first_particle
    integer, intent(in) :: last_particle
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: nodes(3)
    type(oh_particle), intent(inout) :: pbuf(:)
    integer, intent(inout) :: pbase(3)
    real(dp), intent(in), optional :: dt
    type(oh_particle), allocatable :: secondary(:)
    integer :: active_new_count
    integer :: secondary_count
    integer :: primary_count
    integer :: total_count
    integer :: write_index
    integer :: iparticle

    if (any(pbase < 0) .or. pbase(2) > pbase(3)) error stop "invalid OhHelp particle bases"
    if (pbase(3) > size(pbuf)) error stop "OhHelp particle count outside buffer"
    if (last_particle < first_particle) return
    if (first_particle < 1 .or. last_particle > size(particles)) error stop "particle append range outside particle array"

    active_new_count = 0
    do iparticle = first_particle, last_particle
      if (particles(iparticle)%status == 0) active_new_count = active_new_count + 1
    end do
    if (active_new_count <= 0) return
    if (pbase(3) + active_new_count > size(pbuf)) error stop "OhHelp particle buffer is too small"

    primary_count = pbase(2)
    total_count = pbase(3)
    secondary_count = total_count - primary_count
    if (secondary_count > 0) then
      allocate (secondary(secondary_count))
      secondary = pbuf(primary_count + 1:total_count)
    end if

    write_index = primary_count
    do iparticle = first_particle, last_particle
      if (particles(iparticle)%status /= 0) cycle
      write_index = write_index + 1
      call dust_particle_to_ohhelp(particles(iparticle), field_grid, nodes, pbuf(write_index), dt=dt)
    end do
    if (secondary_count > 0) then
      pbuf(write_index + 1:write_index + secondary_count) = secondary
    end if
    pbase(2) = primary_count + active_new_count
    pbase(3) = total_count + active_new_count
  end subroutine append_particles_to_ohhelp_primary

  subroutine append_ohhelp_particle_to_primary(particle, pbuf, pbase)
    type(oh_particle), intent(in) :: particle
    type(oh_particle), intent(inout) :: pbuf(:)
    integer, intent(inout) :: pbase(3)
    integer :: primary_count
    integer :: total_count
    integer :: secondary_count

    if (any(pbase < 0) .or. pbase(2) > pbase(3)) error stop "invalid OhHelp particle bases"
    primary_count = pbase(2)
    total_count = pbase(3)
    secondary_count = total_count - primary_count
    if (total_count + 1 > size(pbuf)) error stop "OhHelp particle buffer is too small"
    if (secondary_count > 0) then
      pbuf(primary_count + 2:total_count + 1) = pbuf(primary_count + 1:total_count)
    end if
    pbuf(primary_count + 1) = particle
    pbase(2) = primary_count + 1
    pbase(3) = total_count + 1
  end subroutine append_ohhelp_particle_to_primary

  subroutine restore_particles_from_ohhelp_buffer(pbuf, pbase, field_grid, particles, particle_count, dt)
    type(oh_particle), intent(in) :: pbuf(:)
    integer, intent(in) :: pbase(3)
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_DustParticle), intent(inout) :: particles(:)
    integer, intent(inout) :: particle_count
    real(dp), intent(in), optional :: dt
    type(t_DustParticle), allocatable :: inactive_particles(:)
    integer :: active_count
    integer :: inactive_count
    integer :: iparticle

    if (any(pbase < 0) .or. pbase(2) > pbase(3)) error stop "invalid OhHelp particle bases"
    if (pbase(3) > size(pbuf)) error stop "OhHelp particle count outside buffer"
    if (particle_count < 0 .or. particle_count > size(particles)) error stop "particle_count outside particle array"

    active_count = pbase(3)
    inactive_count = inactive_particle_count(particles, particle_count)
    if (active_count + inactive_count > size(particles)) error stop "particle array is too small for OhHelp restore"

    if (inactive_count > 0) then
      allocate (inactive_particles(inactive_count))
      call copy_inactive_particles(particles, particle_count, inactive_particles)
    end if
    do iparticle = 1, active_count
      call restore_dust_particle_payload_from_ohhelp(pbuf(iparticle), field_grid, particles(iparticle), dt=dt)
    end do
    do iparticle = 1, inactive_count
      particles(active_count + iparticle) = inactive_particles(iparticle)
    end do
    particle_count = active_count + inactive_count
  end subroutine restore_particles_from_ohhelp_buffer

  pure integer function inactive_particle_count(particles, particle_count) result(count)
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    integer :: iparticle

    count = 0
    do iparticle = 1, particle_count
      if (particles(iparticle)%status /= 0) count = count + 1
    end do
  end function inactive_particle_count

  pure subroutine copy_inactive_particles(particles, particle_count, inactive_particles)
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    type(t_DustParticle), intent(out) :: inactive_particles(:)
    integer :: inactive_count
    integer :: iparticle

    inactive_count = 0
    do iparticle = 1, particle_count
      if (particles(iparticle)%status == 0) cycle
      inactive_count = inactive_count + 1
      inactive_particles(inactive_count) = particles(iparticle)
    end do
  end subroutine copy_inactive_particles
end module drift_ohhelp_spatial
