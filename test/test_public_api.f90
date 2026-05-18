program test_public_api
  use drift
  use drift_c_api, only: drift_advance_uniform_c
  use drift_kinds, only: dp
  use test_helpers, only: assert_true
  implicit none

  real(dp) :: position(3)
  real(dp) :: velocity(3)

  position = [0.0_dp, 0.0_dp, 0.0_dp]
  velocity = [0.0_dp, 0.0_dp, 0.0_dp]

  call drift_advance_uniform_c( &
    position, &
    velocity, &
    charge=1.0_dp, &
    mass=1.0_dp, &
    electric_field=[0.0_dp, 0.0_dp, 0.0_dp], &
    magnetic_field=[0.0_dp, 0.0_dp, 0.0_dp], &
    dt=1.0_dp &
  )

  call assert_true("public API import and C entry point call", all(position == [0.0_dp, 0.0_dp, 0.0_dp]))

  print *, "test_public_api: all tests passed."
end program test_public_api

