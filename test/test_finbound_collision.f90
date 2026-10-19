program test_finbound_collision
  use drift_finbound_collision, only: t_FinboundCollisionGeometry, configure_finbound_geometry, &
    copy_finbound_geometry, destroy_finbound_geometry, first_finbound_intersection
  use drift_kinds, only: dp
  use test_helpers, only: assert_close, assert_close_vec, assert_equal_int, assert_true
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  type(t_FinboundCollisionGeometry) :: geometry, copied
  real(dp) :: params(2, 12)
  real(dp) :: start(3), finish(3)
  integer :: kind

  ! An unconfigured geometry must preserve the no-hit sentinel.
  call check_intersection("disabled", geometry, [0.0_dp, 0.0_dp, 1.0_dp], &
    [0.0_dp, 0.0_dp, -1.0_dp], 0, 1.0_dp)

  ! Exercise the canonical primitive codes and all three axial constructors.
  do kind = 1, 22
    params = 0.0_dp
    start = [0.0_dp, 0.0_dp, 2.0_dp]
    finish = [0.0_dp, 0.0_dp, -2.0_dp]
    select case (kind)
    case (1:3)
      start = 0.0_dp
      start(kind) = 2.0_dp
      finish = -start
    case (4:9)
      params(1, 4:5) = 2.0_dp
      start = 0.0_dp
      start(mod(kind - 4, 3) + 1) = 2.0_dp
      finish = -start
    case (10:12)
      params(1, 4:5) = [1.0_dp, 2.0_dp]
      start = 0.0_dp
      start(mod(kind - 9, 3) + 1) = 2.0_dp
      finish = 0.0_dp
    case (13:18)
      params(1, 4:5) = [2.0_dp, 1.0_dp]
      if (kind >= 16) params(1, 4) = 1.0_dp
      start = 0.0_dp
      start(mod(kind - 13, 3) + 1) = 2.0_dp
      start(mod(kind - 12, 3) + 1) = 1.5_dp
      finish = start
      finish(mod(kind - 13, 3) + 1) = -2.0_dp
    case (19)
      params(1, 4) = 1.0_dp
      finish = 0.0_dp
    case (20)
      params(1, 4:6) = [sqrt(2.0_dp), 1.0_dp, 2.0_dp]
      start = [2.0_dp, 0.0_dp, 0.0_dp]
      finish = 0.0_dp
    case (21)
      params(1, 4:6) = [0.5_dp, 1.0_dp, 2.0_dp]
      start = [2.0_dp, 0.0_dp, 0.0_dp]
      finish = 0.0_dp
    case (22)
      params(1, 1:9) = [-1.0_dp, -1.0_dp, 0.0_dp, 1.0_dp, -1.0_dp, 0.0_dp, &
        0.0_dp, 1.0_dp, 0.0_dp]
    end select
    call configure_finbound_geometry(geometry, [kind], [kind + 10], params(1:1, :))
    call assert_equal_int("primitive count", geometry%nprimitive, 1)
    call check_intersection("canonical primitive", geometry, start, finish, kind + 11, 0.5_dp)
    call check_intersection("stationary primitive", geometry, start, start, 0, 1.0_dp)
  end do

  ! The cylinder's first root is below its finite height; the second root hits.
  params = 0.0_dp
  params(1, 4:5) = [1.0_dp, 1.0_dp]
  call configure_finbound_geometry(geometry, [12], [7], params(1:1, :))
  call check_intersection("cylinder second root", geometry, [-2.0_dp, 0.0_dp, -1.0_dp], &
    [2.0_dp, 0.0_dp, 1.0_dp], 8, 0.75_dp)
  call check_intersection("cylinder axial motion", geometry, [0.0_dp, 0.0_dp, -1.0_dp], &
    [0.0_dp, 0.0_dp, 1.0_dp], 0, 1.0_dp)

  ! The nearly linear quadratic must not lose the finite forward root.
  params(1, 4:6) = [sqrt(2.0_dp), 1.0_dp, 2.0_dp]
  call configure_finbound_geometry(geometry, [20], [7], params(1:1, :))
  call check_intersection("hyperboloid near asymptote", geometry, [0.5_dp, 0.0_dp, 0.0_dp], &
    [1.5_dp, 0.0_dp, 1.0_dp], 8, 0.75_dp)

  params = 0.0_dp
  params(1, 4) = 1.0_dp
  call configure_finbound_geometry(geometry, [19], [7], params(1:1, :))
  call check_intersection("sphere short segment", geometry, [1.0_dp + 1.0e-8_dp, 0.0_dp, 0.0_dp], &
    [1.0_dp - 1.0e-8_dp, 0.0_dp, 0.0_dp], 8, 0.5_dp, 1.0e-8_dp)
  call check_intersection("sphere tangent", geometry, [-2.0_dp, 1.0_dp, 0.0_dp], &
    [2.0_dp, 1.0_dp, 0.0_dp], 8, 0.5_dp)
  call check_intersection("sphere interior start", geometry, [0.0_dp, 0.0_dp, 0.0_dp], &
    [2.0_dp, 0.0_dp, 0.0_dp], 8, 0.5_dp)
  call check_intersection("segment ends at boundary", geometry, [2.0_dp, 0.0_dp, 0.0_dp], &
    [1.0_dp, 0.0_dp, 0.0_dp], 8, 1.0_dp)
  call check_intersection("release starts at boundary", geometry, [1.0_dp, 0.0_dp, 0.0_dp], &
    [2.0_dp, 0.0_dp, 0.0_dp], 0, 1.0_dp)
  call check_intersection("boundary beyond segment", geometry, [2.0_dp, 0.0_dp, 0.0_dp], &
    [1.5_dp, 0.0_dp, 0.0_dp], 0, 1.0_dp)

  ! Both surfaces hit x=1. The later primitive has higher priority, regardless of kind.
  params = 0.0_dp
  params(1, 1) = 1.0_dp
  params(2, 4) = 1.0_dp
  start = [2.0_dp, 0.0_dp, 0.0_dp]
  finish = [0.0_dp, 0.0_dp, 0.0_dp]
  call configure_finbound_geometry(geometry, [1, 19], [3, 7], params)
  call check_intersection("sphere priority", geometry, start, finish, 8, 0.5_dp)
  call configure_finbound_geometry(geometry, [19, 1], [7, 3], params(2:1:-1, :))
  call check_intersection("plane priority", geometry, start, finish, 4, 0.5_dp)

  ! Distance wins over priority, and a copied region owns independent boundaries.
  params(1, 1) = 1.5_dp
  call configure_finbound_geometry(geometry, [1, 19], [3, 7], params)
  call check_intersection("nearest surface", geometry, start, finish, 4, 0.25_dp)
  call copy_finbound_geometry(geometry, copied)
  call destroy_finbound_geometry(geometry)
  call check_intersection("copy survives source destruction", copied, start, finish, 4, 0.25_dp)
  call copy_finbound_geometry(geometry, copied)
  call assert_true("disabled source clears copy", .not. copied%enabled)
  call check_intersection("cleared copy", copied, start, finish, 0, 1.0_dp)
  call destroy_finbound_geometry(copied)

  print *, "test_finbound_collision: all tests passed."

contains

  subroutine check_intersection(label, geometry, start, finish, expected_tag, expected_fraction, tolerance)
    character(len=*), intent(in) :: label
    type(t_FinboundCollisionGeometry), intent(in) :: geometry
    real(dp), intent(in) :: start(3), finish(3), expected_fraction
    integer, intent(in) :: expected_tag
    real(dp), intent(in), optional :: tolerance
    real(dp) :: position(3), fraction
    integer :: tag

    call first_finbound_intersection(geometry, start, finish, tag, position, fraction)
    call assert_equal_int(label//" tag", tag, expected_tag)
    call assert_true(label//" finite", ieee_is_finite(fraction) .and. all(ieee_is_finite(position)))
    call assert_close(label//" fraction", fraction, expected_fraction, tolerance)
    call assert_close_vec(label//" position", position, start + expected_fraction * (finish - start), tolerance)
  end subroutine check_intersection

end program test_finbound_collision
