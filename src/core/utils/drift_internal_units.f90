module drift_internal_units
  use drift_kinds, only: dp
  use drift_simulation_types, only: t_FieldGrid
  implicit none
  private

  public :: t_InternalUnitSystem
  public :: configure_grid_step_units
  public :: grid_displacement_to_si_displacement
  public :: grid_coordinate_to_si_position
  public :: si_acceleration_to_step_acceleration
  public :: si_displacement_to_grid_displacement
  public :: si_position_to_grid_coordinate
  public :: si_velocity_to_step_velocity
  public :: step_acceleration_to_si_acceleration
  public :: step_velocity_to_si_velocity

  type :: t_InternalUnitSystem
    logical :: enabled = .false.
    real(dp) :: origin(3) = 0.0_dp
    real(dp) :: length(3) = 1.0_dp
    real(dp) :: time = 1.0_dp
  end type t_InternalUnitSystem

contains

  pure function configure_grid_step_units(field_grid, dt) result(units)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: dt
    type(t_InternalUnitSystem) :: units

    units%enabled = field_grid%enabled
    units%origin = field_grid%lower
    units%length = field_grid%spacing
    where (units%length <= 0.0_dp) units%length = 1.0_dp
    units%time = dt
    if (units%time <= 0.0_dp) units%time = 1.0_dp
  end function configure_grid_step_units

  pure function si_position_to_grid_coordinate(units, position) result(coordinate)
    type(t_InternalUnitSystem), intent(in) :: units
    real(dp), intent(in) :: position(3)
    real(dp) :: coordinate(3)

    coordinate = (position - units%origin) / units%length
  end function si_position_to_grid_coordinate

  pure function si_displacement_to_grid_displacement(units, displacement) result(grid_displacement)
    type(t_InternalUnitSystem), intent(in) :: units
    real(dp), intent(in) :: displacement(3)
    real(dp) :: grid_displacement(3)

    grid_displacement = displacement / units%length
  end function si_displacement_to_grid_displacement

  pure function grid_coordinate_to_si_position(units, coordinate) result(position)
    type(t_InternalUnitSystem), intent(in) :: units
    real(dp), intent(in) :: coordinate(3)
    real(dp) :: position(3)

    position = units%origin + coordinate * units%length
  end function grid_coordinate_to_si_position

  pure function grid_displacement_to_si_displacement(units, grid_displacement) result(displacement)
    type(t_InternalUnitSystem), intent(in) :: units
    real(dp), intent(in) :: grid_displacement(3)
    real(dp) :: displacement(3)

    displacement = grid_displacement * units%length
  end function grid_displacement_to_si_displacement

  pure function si_velocity_to_step_velocity(units, velocity) result(step_velocity)
    type(t_InternalUnitSystem), intent(in) :: units
    real(dp), intent(in) :: velocity(3)
    real(dp) :: step_velocity(3)

    step_velocity = velocity * units%time / units%length
  end function si_velocity_to_step_velocity

  pure function si_acceleration_to_step_acceleration(units, acceleration) result(step_acceleration)
    type(t_InternalUnitSystem), intent(in) :: units
    real(dp), intent(in) :: acceleration(3)
    real(dp) :: step_acceleration(3)

    step_acceleration = acceleration * units%time * units%time / units%length
  end function si_acceleration_to_step_acceleration

  pure function step_velocity_to_si_velocity(units, step_velocity) result(velocity)
    type(t_InternalUnitSystem), intent(in) :: units
    real(dp), intent(in) :: step_velocity(3)
    real(dp) :: velocity(3)

    velocity = step_velocity * units%length / units%time
  end function step_velocity_to_si_velocity

  pure function step_acceleration_to_si_acceleration(units, step_acceleration) result(acceleration)
    type(t_InternalUnitSystem), intent(in) :: units
    real(dp), intent(in) :: step_acceleration(3)
    real(dp) :: acceleration(3)

    acceleration = step_acceleration * units%length / (units%time * units%time)
  end function step_acceleration_to_si_acceleration

end module drift_internal_units
