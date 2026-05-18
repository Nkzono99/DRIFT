program test_integrator
  use drift_integrator, only: advance_uniform, cross_product
  use drift_kinds, only: dp
  use test_helpers, only: assert_close_vec
  implicit none

  call test_cross_product()
  call test_uniform_electric_step()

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
end program test_integrator

