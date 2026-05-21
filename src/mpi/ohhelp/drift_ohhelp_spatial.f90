module drift_ohhelp_spatial
  use iso_fortran_env, only: int64
  use drift_domain_decomposition, only: owner_rank_from_cell
  use drift_kinds, only: dp
  use drift_ohhelp, only: OH_PCL_ALIVE, oh_particle
  use drift_particle, only: t_DustParticle
  use drift_simulation_types, only: t_FieldGrid
  implicit none
  private

  type :: t_OhhelpParticleSidecar
    integer :: count = 0
    integer, allocatable :: particle_id(:)
    type(t_DustParticle), allocatable :: particle(:)
  end type t_OhhelpParticleSidecar

  public :: t_OhhelpParticleSidecar
  public :: build_ohhelp_particle_buffer
  public :: build_ohhelp_particle_sidecar
  public :: dust_particle_to_ohhelp
  public :: ohhelp_grid_coordinate
  public :: ohhelp_owner_rank_for_position
  public :: restore_dust_particle_from_ohhelp

contains

  subroutine build_ohhelp_particle_buffer(particles, field_grid, nodes, pbuf, owners, sidecar, dt)
    type(t_DustParticle), intent(in) :: particles(:)
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: nodes(3)
    type(oh_particle), allocatable, intent(out) :: pbuf(:)
    integer, allocatable, intent(out) :: owners(:)
    type(t_OhhelpParticleSidecar), intent(out), optional :: sidecar
    real(dp), intent(in), optional :: dt
    integer :: iparticle

    allocate (pbuf(size(particles)), owners(size(particles)))
    do iparticle = 1, size(particles)
      call dust_particle_to_ohhelp(particles(iparticle), field_grid, nodes, pbuf(iparticle), owners(iparticle), dt=dt)
    end do
    if (present(sidecar)) call build_ohhelp_particle_sidecar(particles, sidecar)
  end subroutine build_ohhelp_particle_buffer

  subroutine build_ohhelp_particle_sidecar(particles, sidecar)
    type(t_DustParticle), intent(in) :: particles(:)
    type(t_OhhelpParticleSidecar), intent(out) :: sidecar
    integer :: iparticle

    sidecar%count = size(particles)
    allocate (sidecar%particle_id(sidecar%count), sidecar%particle(sidecar%count))
    do iparticle = 1, sidecar%count
      sidecar%particle_id(iparticle) = particles(iparticle)%id
      sidecar%particle(iparticle) = particles(iparticle)
    end do
  end subroutine build_ohhelp_particle_sidecar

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
    oh_particle_out%pid = particle%id
    oh_particle_out%preside = OH_PCL_ALIVE
    oh_particle_out%trace_id = int(max(0, particle%id), int64)
    oh_particle_out%nid = target_rank
    oh_particle_out%spec = max(1, particle%size_bin + 1)
    if (present(owner)) owner = target_rank
  end subroutine dust_particle_to_ohhelp

  subroutine restore_dust_particle_from_ohhelp(oh_particle_in, field_grid, sidecar, particle, found, dt)
    type(oh_particle), intent(in) :: oh_particle_in
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_OhhelpParticleSidecar), intent(in) :: sidecar
    type(t_DustParticle), intent(out) :: particle
    logical, intent(out) :: found
    real(dp), intent(in), optional :: dt
    real(dp) :: coordinate(3)
    integer :: slot
    real(dp) :: step_scale

    found = .false.
    particle = t_DustParticle()
    slot = sidecar_slot_for_particle(sidecar, oh_particle_in%pid)
    if (slot <= 0) return

    found = .true.
    particle = sidecar%particle(slot)
    particle%id = oh_particle_in%pid
    coordinate = [oh_particle_in%x, oh_particle_in%y, oh_particle_in%z]
    particle%position = position_from_ohhelp_grid(field_grid, coordinate)
    step_scale = 1.0_dp
    if (present(dt)) step_scale = dt
    particle%velocity(1) = physical_velocity_component(oh_particle_in%vx, field_grid%spacing(1), step_scale)
    particle%velocity(2) = physical_velocity_component(oh_particle_in%vy, field_grid%spacing(2), step_scale)
    particle%velocity(3) = physical_velocity_component(oh_particle_in%vz, field_grid%spacing(3), step_scale)
    particle%status = status_from_ohhelp_preside(oh_particle_in%preside, particle%status)
  end subroutine restore_dust_particle_from_ohhelp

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

  pure integer function sidecar_slot_for_particle(sidecar, particle_id) result(slot)
    type(t_OhhelpParticleSidecar), intent(in) :: sidecar
    integer, intent(in) :: particle_id
    integer :: i

    slot = 0
    if (.not. allocated(sidecar%particle_id)) return
    do i = 1, sidecar%count
      if (sidecar%particle_id(i) == particle_id) then
        slot = i
        return
      end if
    end do
  end function sidecar_slot_for_particle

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
