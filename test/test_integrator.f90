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
    real(dp) :: result(3)

    result = cross_product([1.0_dp, 0.0_dp, 0.0_dp], [0.0_dp, 1.0_dp, 0.0_dp])
    call assert_close_vec("cross product", result, [0.0_dp, 0.0_dp, 1.0_dp])
  end subroutine test_cross_product

  subroutine test_uniform_electric_step()
    real(dp) :: position(3)
    real(dp) :: velocity(3)

    position = [0.0_dp, 0.0_dp, 0.0_dp]
    velocity = [0.0_dp, 0.0_dp, 0.0_dp]

    call advance_uniform( &
      position, &
      velocity, &
      charge=2.0_dp, &
      mass=4.0_dp, &
      electric_field=[1.0_dp, 0.0_dp, 0.0_dp], &
      magnetic_field=[0.0_dp, 0.0_dp, 0.0_dp], &
      dt=0.5_dp &
    )

    call assert_close_vec("velocity", velocity, [0.25_dp, 0.0_dp, 0.0_dp])
    call assert_close_vec("position", position, [0.125_dp, 0.0_dp, 0.0_dp])
  end subroutine test_uniform_electric_step

  subroutine test_boris_magnetic_rotation()
    real(dp) :: velocity(3)
    real(dp) :: expected(3)
    real(dp) :: speed

    velocity = boris_leapfrog_velocity_update( &
      velocity_half=[1.0_dp, 0.0_dp, 0.0_dp], &
      charge=1.0_dp, &
      mass=1.0_dp, &
      electric_field=[0.0_dp, 0.0_dp, 0.0_dp], &
      magnetic_field=[0.0_dp, 0.0_dp, 1.0_dp], &
      extra_acceleration=[0.0_dp, 0.0_dp, 0.0_dp], &
      dt=0.2_dp &
    )
    expected = [0.9801980198019802_dp, -0.19801980198019803_dp, 0.0_dp]
    speed = sqrt(sum(velocity * velocity))

    call assert_close_vec("boris magnetic rotation", velocity, expected)
    call assert_close("boris speed conservation", speed, 1.0_dp)
  end subroutine test_boris_magnetic_rotation
end program test_integrator
