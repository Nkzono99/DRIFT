program test_internal_units
  use drift_internal_units, only: configure_grid_step_units, grid_coordinate_to_si_position, &
    grid_displacement_to_si_displacement, si_acceleration_to_step_acceleration, si_displacement_to_grid_displacement, &
    si_position_to_grid_coordinate, si_velocity_to_step_velocity, step_acceleration_to_si_acceleration, &
    step_velocity_to_si_velocity, t_InternalUnitSystem
  use drift_kinds, only: dp
  use drift_simulation_types, only: t_FieldGrid
  use test_helpers, only: assert_close_vec, assert_true
  implicit none

  call test_grid_step_roundtrip()

  print *, "test_internal_units: all tests passed."

contains

  subroutine test_grid_step_roundtrip()
    type(t_FieldGrid) :: field_grid
    type(t_InternalUnitSystem) :: units
    real(dp) :: position(3)
    real(dp) :: velocity(3)
    real(dp) :: acceleration(3)
    real(dp) :: displacement(3)
    real(dp) :: coordinate(3)
    real(dp) :: step_velocity(3)
    real(dp) :: step_acceleration(3)
    real(dp) :: grid_displacement(3)

    field_grid%enabled = .true.
    field_grid%lower = [10.0_dp, -2.0_dp, 4.0_dp]
    field_grid%spacing = [2.0_dp, 0.5_dp, 4.0_dp]
    units = configure_grid_step_units(field_grid, dt=0.25_dp)

    position = [13.0_dp, -1.0_dp, 12.0_dp]
    velocity = [8.0_dp, 4.0_dp, -16.0_dp]
    acceleration = [16.0_dp, -8.0_dp, 32.0_dp]
    displacement = [4.0_dp, 1.0_dp, -8.0_dp]
    coordinate = si_position_to_grid_coordinate(units, position)
    step_velocity = si_velocity_to_step_velocity(units, velocity)
    step_acceleration = si_acceleration_to_step_acceleration(units, acceleration)
    grid_displacement = si_displacement_to_grid_displacement(units, displacement)

    call assert_true("internal units enabled", units%enabled)
    call assert_close_vec("grid coordinate", coordinate, [1.5_dp, 2.0_dp, 2.0_dp])
    call assert_close_vec("grid displacement", grid_displacement, [2.0_dp, 2.0_dp, -2.0_dp])
    call assert_close_vec("step velocity", step_velocity, [1.0_dp, 2.0_dp, -1.0_dp])
    call assert_close_vec("step acceleration", step_acceleration, [0.5_dp, -1.0_dp, 0.5_dp])
    call assert_close_vec("position roundtrip", grid_coordinate_to_si_position(units, coordinate), position)
    call assert_close_vec("displacement roundtrip", grid_displacement_to_si_displacement(units, grid_displacement), displacement)
    call assert_close_vec("velocity roundtrip", step_velocity_to_si_velocity(units, step_velocity), velocity)
    call assert_close_vec("acceleration roundtrip", &
      step_acceleration_to_si_acceleration(units, step_acceleration), acceleration)
  end subroutine test_grid_step_roundtrip

end program test_internal_units
