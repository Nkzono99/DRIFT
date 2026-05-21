module drift_ohhelp_spatial
  use iso_fortran_env, only: int64
  use drift_domain_decomposition, only: owner_rank_from_cell
  use drift_kinds, only: dp
  use drift_ohhelp, only: OH_PCL_ALIVE, oh_particle
  use drift_particle, only: t_DustParticle
  use drift_simulation_types, only: t_FieldGrid
  implicit none
  private

  public :: build_ohhelp_particle_buffer
  public :: dust_particle_to_ohhelp
  public :: ohhelp_grid_coordinate
  public :: ohhelp_owner_rank_for_position
  public :: restore_dust_particle_payload_from_ohhelp
  public :: restore_particles_from_ohhelp_buffer
  public :: sync_particles_to_ohhelp_buffer_by_region_ranges
  public :: sync_particles_to_ohhelp_buffer

contains

  subroutine build_ohhelp_particle_buffer(particles, field_grid, nodes, pbuf, owners, dt)
    type(t_DustParticle), intent(in) :: particles(:)
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: nodes(3)
    type(oh_particle), allocatable, intent(out) :: pbuf(:)
    integer, allocatable, intent(out) :: owners(:)
    real(dp), intent(in), optional :: dt
    integer :: iparticle

    allocate (pbuf(size(particles)), owners(size(particles)))
    do iparticle = 1, size(particles)
      call dust_particle_to_ohhelp(particles(iparticle), field_grid, nodes, pbuf(iparticle), owners(iparticle), dt=dt)
    end do
  end subroutine build_ohhelp_particle_buffer

  subroutine sync_particles_to_ohhelp_buffer(particles, particle_count, field_grid, nodes, pbuf, pbase, dt)
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: nodes(3)
    type(oh_particle), intent(inout) :: pbuf(:)
    integer, intent(out) :: pbase(3)
    real(dp), intent(in), optional :: dt
    integer :: iparticle
    integer :: active_count

    if (particle_count < 0 .or. particle_count > size(particles)) error stop "particle_count outside particle array"

    active_count = 0
    do iparticle = 1, particle_count
      if (particles(iparticle)%status /= 0) cycle
      active_count = active_count + 1
      if (active_count > size(pbuf)) error stop "OhHelp particle buffer is too small"
      call dust_particle_to_ohhelp(particles(iparticle), field_grid, nodes, pbuf(active_count), dt=dt)
    end do

    pbase = [0, active_count, active_count]
  end subroutine sync_particles_to_ohhelp_buffer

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

  subroutine restore_particles_from_ohhelp_buffer(pbuf, pbase, field_grid, particles, particle_count, dt)
    type(oh_particle), intent(in) :: pbuf(:)
    integer, intent(in) :: pbase(3)
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_DustParticle), intent(inout) :: particles(:)
    integer, intent(out) :: particle_count
    real(dp), intent(in), optional :: dt
    integer :: iparticle

    if (any(pbase < 0) .or. pbase(2) > pbase(3)) error stop "invalid OhHelp particle bases"
    if (pbase(3) > size(pbuf)) error stop "OhHelp particle count outside buffer"
    if (pbase(3) > size(particles)) error stop "particle array is too small for OhHelp buffer"

    particle_count = pbase(3)
    do iparticle = 1, particle_count
      call restore_dust_particle_payload_from_ohhelp(pbuf(iparticle), field_grid, particles(iparticle), dt=dt)
    end do
  end subroutine restore_particles_from_ohhelp_buffer

  pure function ohhelp_grid_coordinate(field_grid, position) result(coordinate)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: position(3)
    real(dp) :: coordinate(3)
    integer :: axis
    real(dp) :: upper_open

    coordinate = 0.0_dp
    do axis = 1, 3
      if (field_grid%shape(axis) <= 1 .or. field_grid%spacing(axis) <= 0.0_dp) cycle
      coordinate(axis) = (position(axis) - field_grid%lower(axis)) / field_grid%spacing(axis)
      upper_open = max(0.0_dp, real(field_grid%shape(axis), dp) - epsilon(1.0_dp))
      coordinate(axis) = max(0.0_dp, min(upper_open, coordinate(axis)))
    end do
  end function ohhelp_grid_coordinate

  function ohhelp_owner_rank_for_position(field_grid, position, nodes) result(owner)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: position(3)
    integer, intent(in) :: nodes(3)
    integer :: owner
    integer :: cell(3)

    owner = 0
    if (.not. field_grid%enabled) return
    if (any(field_grid%shape <= 0) .or. any(field_grid%spacing <= 0.0_dp)) return
    if (any(nodes <= 0)) error stop "parallel.nodes entries must be positive for OhHelp spatial ownership"

    cell = ohhelp_cell_for_position(field_grid, position)
    owner = owner_rank_from_cell(cell, field_grid%shape, nodes)
  end function ohhelp_owner_rank_for_position

  subroutine dust_particle_to_ohhelp(particle, field_grid, nodes, oh_particle_out, owner, dt)
    type(t_DustParticle), intent(in) :: particle
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: nodes(3)
    type(oh_particle), intent(out) :: oh_particle_out
    integer, intent(out), optional :: owner
    real(dp), intent(in), optional :: dt
    real(dp) :: coordinate(3)
    real(dp) :: step_scale
    integer :: target_rank

    coordinate = ohhelp_grid_coordinate(field_grid, particle%position)
    target_rank = ohhelp_owner_rank_for_position(field_grid, particle%position, nodes)
    step_scale = 1.0_dp
    if (present(dt)) step_scale = dt

    oh_particle_out%x = coordinate(1)
    oh_particle_out%y = coordinate(2)
    oh_particle_out%z = coordinate(3)
    oh_particle_out%vx = normalized_velocity_component(particle%velocity(1), field_grid%spacing(1), step_scale)
    oh_particle_out%vy = normalized_velocity_component(particle%velocity(2), field_grid%spacing(2), step_scale)
    oh_particle_out%vz = normalized_velocity_component(particle%velocity(3), field_grid%spacing(3), step_scale)
    oh_particle_out%radius = particle%radius
    oh_particle_out%mass = particle%mass
    oh_particle_out%charge = particle%charge
    oh_particle_out%weight = particle%weight
    oh_particle_out%source_time = particle%source_time
    oh_particle_out%flight_time = particle%flight_time
    oh_particle_out%flight_distance = particle%flight_distance
    oh_particle_out%pid = particle%id
    oh_particle_out%preside = OH_PCL_ALIVE
    oh_particle_out%trace_id = int(max(0, particle%id), int64)
    oh_particle_out%nid = target_rank
    oh_particle_out%spec = max(1, particle%size_bin + 1)
    oh_particle_out%source_face = particle%source_face
    oh_particle_out%size_bin = particle%size_bin
    oh_particle_out%status = particle%status
    if (present(owner)) owner = target_rank
  end subroutine dust_particle_to_ohhelp

  subroutine restore_dust_particle_payload_from_ohhelp(oh_particle_in, field_grid, particle, dt)
    type(oh_particle), intent(in) :: oh_particle_in
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_DustParticle), intent(out) :: particle
    real(dp), intent(in), optional :: dt
    real(dp) :: coordinate(3)
    real(dp) :: step_scale

    particle = t_DustParticle()
    particle%id = oh_particle_in%pid
    coordinate = [oh_particle_in%x, oh_particle_in%y, oh_particle_in%z]
    particle%position = position_from_ohhelp_grid(field_grid, coordinate)
    step_scale = 1.0_dp
    if (present(dt)) step_scale = dt
    particle%velocity(1) = physical_velocity_component(oh_particle_in%vx, field_grid%spacing(1), step_scale)
    particle%velocity(2) = physical_velocity_component(oh_particle_in%vy, field_grid%spacing(2), step_scale)
    particle%velocity(3) = physical_velocity_component(oh_particle_in%vz, field_grid%spacing(3), step_scale)
    particle%radius = oh_particle_in%radius
    particle%mass = oh_particle_in%mass
    particle%charge = oh_particle_in%charge
    particle%weight = oh_particle_in%weight
    particle%source_time = oh_particle_in%source_time
    particle%flight_time = oh_particle_in%flight_time
    particle%flight_distance = oh_particle_in%flight_distance
    particle%source_face = oh_particle_in%source_face
    particle%size_bin = oh_particle_in%size_bin
    particle%status = status_from_ohhelp_preside(oh_particle_in%preside, oh_particle_in%status)
  end subroutine restore_dust_particle_payload_from_ohhelp

  pure function ohhelp_cell_for_position(field_grid, position) result(cell)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: position(3)
    integer :: cell(3)
    real(dp) :: coordinate(3)
    integer :: axis

    coordinate = ohhelp_grid_coordinate(field_grid, position)
    do axis = 1, 3
      if (field_grid%shape(axis) <= 1) then
        cell(axis) = 1
      else
        cell(axis) = int(floor(coordinate(axis))) + 1
        cell(axis) = max(1, min(field_grid%shape(axis), cell(axis)))
      end if
    end do
  end function ohhelp_cell_for_position

  pure real(dp) function normalized_velocity_component(velocity, spacing, dt) result(value)
    real(dp), intent(in) :: velocity
    real(dp), intent(in) :: spacing
    real(dp), intent(in) :: dt

    if (spacing > 0.0_dp) then
      value = velocity * dt / spacing
    else
      value = 0.0_dp
    end if
  end function normalized_velocity_component

  pure function position_from_ohhelp_grid(field_grid, coordinate) result(position)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: coordinate(3)
    real(dp) :: position(3)

    position = field_grid%lower + coordinate * field_grid%spacing
  end function position_from_ohhelp_grid

  pure real(dp) function physical_velocity_component(normalized_velocity, spacing, dt) result(value)
    real(dp), intent(in) :: normalized_velocity
    real(dp), intent(in) :: spacing
    real(dp), intent(in) :: dt

    if (dt > 0.0_dp) then
      value = normalized_velocity * spacing / dt
    else
      value = normalized_velocity * spacing
    end if
  end function physical_velocity_component

  pure integer function status_from_ohhelp_preside(preside, fallback_status) result(status)
    integer, intent(in) :: preside
    integer, intent(in) :: fallback_status

    if (preside == OH_PCL_ALIVE) then
      status = 0
    else
      status = fallback_status
    end if
  end function status_from_ohhelp_preside
end module drift_ohhelp_spatial
