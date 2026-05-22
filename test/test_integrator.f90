program test_integrator
  use drift_integrator, only: advance_uniform, boris_leapfrog_velocity_update, cross_product
  use drift_kinds, only: dp
  use test_helpers, only: assert_close, assert_close_vec
  implicit none

  call test_cross_product()
  call test_uniform_electric_step()
  call test_boris_magnetic_rotation()

  print *, "test_integrator: all tests passed."

contains

  subroutine test_cross_product()
    real(dp) :: x_axis(3)
    real(dp) :: y_axis(3)
    real(dp) :: result(3)

    x_axis = [1.0_dp, 0.0_dp, 0.0_dp]
    y_axis = [0.0_dp, 1.0_dp, 0.0_dp]
    result = cross_product(x_axis, y_axis)
    call assert_close_vec("cross product", result, [0.0_dp, 0.0_dp, 1.0_dp])
  end subroutine test_cross_product

  subroutine test_uniform_electric_step()
    real(dp) :: position(3)
    real(dp) :: velocity(3)
    real(dp) :: electric_field(3)
    real(dp) :: magnetic_field(3)

    position = [0.0_dp, 0.0_dp, 0.0_dp]
    velocity = [0.0_dp, 0.0_dp, 0.0_dp]
    electric_field = [1.0_dp, 0.0_dp, 0.0_dp]
    magnetic_field = [0.0_dp, 0.0_dp, 0.0_dp]

    call advance_uniform( &
      position, &
      velocity, &
      charge=2.0_dp, &
      mass=4.0_dp, &
      electric_field=electric_field, &
      magnetic_field=magnetic_field, &
      dt=0.5_dp &
    )

    call assert_close_vec("velocity", velocity, [0.25_dp, 0.0_dp, 0.0_dp])
    call assert_close_vec("position", position, [0.0_dp, 0.0_dp, 0.0_dp])
  end subroutine test_uniform_electric_step

  subroutine test_boris_magnetic_rotation()
    real(dp) :: initial_velocity(3)
    real(dp) :: electric_field(3)
    real(dp) :: magnetic_field(3)
    real(dp) :: extra_acceleration(3)
    real(dp) :: velocity(3)
    real(dp) :: expected(3)
    real(dp) :: speed

    initial_velocity = [1.0_dp, 0.0_dp, 0.0_dp]
    electric_field = [0.0_dp, 0.0_dp, 0.0_dp]
    magnetic_field = [0.0_dp, 0.0_dp, 1.0_dp]
    extra_acceleration = [0.0_dp, 0.0_dp, 0.0_dp]
    velocity = boris_leapfrog_velocity_update( &
      velocity_half=initial_velocity, &
      charge=1.0_dp, &
      mass=1.0_dp, &
      electric_field=electric_field, &
      magnetic_field=magnetic_field, &
      extra_acceleration=extra_acceleration, &
      dt=0.2_dp &
    )
    expected = [0.9801980198019802_dp, -0.19801980198019803_dp, 0.0_dp]
    speed = sqrt(sum(velocity * velocity))

    call assert_close_vec("boris magnetic rotation", velocity, expected)
    call assert_close("boris speed conservation", speed, 1.0_dp)
  end subroutine test_boris_magnetic_rotation
end program test_integrator
