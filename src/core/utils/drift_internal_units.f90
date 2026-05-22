module drift_internal_units
  use drift_kinds, only: dp
  use drift_simulation_types, only: t_FieldGrid
  implicit none
  private

  public :: t_InternalUnitSystem
  public :: configure_grid_step_units
  public :: grid_coordinate_to_si_position
  public :: si_position_to_grid_coordinate
  public :: si_velocity_to_step_velocity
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

  pure function grid_coordinate_to_si_position(units, coordinate) result(position)
    type(t_InternalUnitSystem), intent(in) :: units
    real(dp), intent(in) :: coordinate(3)
    real(dp) :: position(3)

    position = units%origin + coordinate * units%length
  end function grid_coordinate_to_si_position

  pure function si_velocity_to_step_velocity(units, velocity) result(step_velocity)
    type(t_InternalUnitSystem), intent(in) :: units
    real(dp), intent(in) :: velocity(3)
    real(dp) :: step_velocity(3)

    step_velocity = velocity * units%time / units%length
  end function si_velocity_to_step_velocity

  pure function step_velocity_to_si_velocity(units, step_velocity) result(velocity)
    type(t_InternalUnitSystem), intent(in) :: units
    real(dp), intent(in) :: step_velocity(3)
    real(dp) :: velocity(3)

    velocity = step_velocity * units%length / units%time
  end function step_velocity_to_si_velocity

end module drift_internal_units
