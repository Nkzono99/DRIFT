module drift_ohhelp_particle_codec
  use iso_fortran_env, only: int64
  use drift_domain_decomposition, only: owner_rank_from_cell
  use drift_internal_units, only: configure_grid_step_units, grid_coordinate_to_si_position, &
    si_position_to_grid_coordinate, si_velocity_to_step_velocity, step_velocity_to_si_velocity, t_InternalUnitSystem
  use drift_kinds, only: dp
  use drift_ohhelp, only: OH_PCL_ALIVE, oh_particle
  use drift_particle, only: t_DustParticle
  use drift_simulation_types, only: t_FieldGrid
  implicit none
  private

  public :: dust_particle_to_ohhelp
  public :: ohhelp_grid_coordinate
  public :: ohhelp_owner_rank_for_coordinate
  public :: ohhelp_owner_rank_for_position
  public :: restore_dust_particle_payload_from_ohhelp

contains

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
    real(dp) :: raw_coordinate(3)
    real(dp) :: step_velocity(3)
    type(t_InternalUnitSystem) :: units
    integer :: target_rank

    units = ohhelp_units(field_grid, dt)
    raw_coordinate = si_position_to_grid_coordinate(units, particle%position)
    coordinate = bounded_grid_coordinate(field_grid, raw_coordinate)
    target_rank = ohhelp_owner_rank_for_coordinate(field_grid, coordinate, nodes)
    step_velocity = si_velocity_to_step_velocity(units, particle%velocity)

    oh_particle_out%x = coordinate(1)
    oh_particle_out%y = coordinate(2)
    oh_particle_out%z = coordinate(3)
    oh_particle_out%vx = step_velocity(1)
    oh_particle_out%vy = step_velocity(2)
    oh_particle_out%vz = step_velocity(3)
    oh_particle_out%radius = particle%radius
    oh_particle_out%mass = particle%mass
    oh_particle_out%charge = particle%charge
    oh_particle_out%weight = particle%weight
    oh_particle_out%source_time = particle%source_time
    oh_particle_out%flight_time = particle%flight_time
    oh_particle_out%flight_distance = particle%flight_distance
    oh_particle_out%source_area = particle%source_area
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

  function ohhelp_owner_rank_for_coordinate(field_grid, coordinate, nodes) result(owner)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: coordinate(3)
    integer, intent(in) :: nodes(3)
    integer :: owner
    integer :: cell(3)

    owner = 0
    if (.not. field_grid%enabled) return
    if (any(field_grid%shape <= 0)) return
    if (any(nodes <= 0)) error stop "parallel.nodes entries must be positive for OhHelp spatial ownership"

    cell = ohhelp_cell_for_coordinate(field_grid, coordinate)
    owner = owner_rank_from_cell(cell, field_grid%shape, nodes)
  end function ohhelp_owner_rank_for_coordinate

  subroutine restore_dust_particle_payload_from_ohhelp(oh_particle_in, field_grid, particle, dt)
    type(oh_particle), intent(in) :: oh_particle_in
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_DustParticle), intent(out) :: particle
    real(dp), intent(in), optional :: dt
    real(dp) :: coordinate(3)
    real(dp) :: step_velocity(3)
    type(t_InternalUnitSystem) :: units

    particle = t_DustParticle()
    particle%id = oh_particle_in%pid
    units = ohhelp_units(field_grid, dt)
    coordinate = [oh_particle_in%x, oh_particle_in%y, oh_particle_in%z]
    step_velocity = [oh_particle_in%vx, oh_particle_in%vy, oh_particle_in%vz]
    particle%position = grid_coordinate_to_si_position(units, coordinate)
    particle%velocity = step_velocity_to_si_velocity(units, step_velocity)
    particle%radius = oh_particle_in%radius
    particle%mass = oh_particle_in%mass
    particle%charge = oh_particle_in%charge
    particle%weight = oh_particle_in%weight
    particle%source_time = oh_particle_in%source_time
    particle%flight_time = oh_particle_in%flight_time
    particle%flight_distance = oh_particle_in%flight_distance
    particle%source_area = oh_particle_in%source_area
    particle%source_face = oh_particle_in%source_face
    particle%size_bin = oh_particle_in%size_bin
    particle%status = status_from_ohhelp_preside(oh_particle_in%preside, oh_particle_in%status)
  end subroutine restore_dust_particle_payload_from_ohhelp

  pure function ohhelp_cell_for_position(field_grid, position) result(cell)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: position(3)
    integer :: cell(3)
    real(dp) :: coordinate(3)

    coordinate = ohhelp_grid_coordinate(field_grid, position)
    cell = ohhelp_cell_for_coordinate(field_grid, coordinate)
  end function ohhelp_cell_for_position

  pure function ohhelp_cell_for_coordinate(field_grid, coordinate) result(cell)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: coordinate(3)
    integer :: cell(3)
    integer :: axis

    do axis = 1, 3
      if (field_grid%shape(axis) <= 1) then
        cell(axis) = 1
      else
        cell(axis) = int(floor(coordinate(axis))) + 1
        cell(axis) = max(1, min(field_grid%shape(axis), cell(axis)))
      end if
    end do
  end function ohhelp_cell_for_coordinate

  pure function ohhelp_units(field_grid, dt) result(units)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in), optional :: dt
    type(t_InternalUnitSystem) :: units
    real(dp) :: step_time

    step_time = 1.0_dp
    if (present(dt)) step_time = dt
    units = configure_grid_step_units(field_grid, step_time)
  end function ohhelp_units

  pure function bounded_grid_coordinate(field_grid, coordinate) result(bounded)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: coordinate(3)
    real(dp) :: bounded(3)
    integer :: axis
    real(dp) :: upper_open

    bounded = coordinate
    do axis = 1, 3
      if (field_grid%shape(axis) <= 1) then
        bounded(axis) = 0.0_dp
      else
        upper_open = real(field_grid%shape(axis), dp) - epsilon(1.0_dp)
        bounded(axis) = max(0.0_dp, min(upper_open, bounded(axis)))
      end if
    end do
  end function bounded_grid_coordinate

  pure integer function status_from_ohhelp_preside(preside, fallback_status) result(status)
    integer, intent(in) :: preside
    integer, intent(in) :: fallback_status

    if (preside == OH_PCL_ALIVE) then
      status = 0
    else
      status = fallback_status
    end if
  end function status_from_ohhelp_preside
end module drift_ohhelp_particle_codec
