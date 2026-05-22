program test_random
  use drift_kinds, only: dp
  use drift_random, only: initialize_random_seed, random_uniform
  use test_helpers, only: assert_close, assert_true
  implicit none

  real(dp) :: sequence_a(3)
  real(dp) :: sequence_b(3)
  real(dp) :: sequence_rank1(3)
  real(dp) :: sequence_seed2(3)
  integer :: i

  call initialize_random_seed(12345, 0)
  do i = 1, size(sequence_a)
    sequence_a(i) = random_uniform()
  end do

  call initialize_random_seed(12345, 0)
  do i = 1, size(sequence_b)
    sequence_b(i) = random_uniform()
  end do

  call initialize_random_seed(12345, 1)
  do i = 1, size(sequence_rank1)
    sequence_rank1(i) = random_uniform()
  end do

  call initialize_random_seed(67890, 0)
  do i = 1, size(sequence_seed2)
    sequence_seed2(i) = random_uniform()
  end do

  do i = 1, size(sequence_a)
    call assert_true("PCG64 random value range", sequence_a(i) >= 0.0_dp .and. sequence_a(i) < 1.0_dp)
    call assert_close("PCG64 seed/rank reproducibility", sequence_a(i), sequence_b(i), 0.0_dp)
  end do
  call assert_true("PCG64 rank stream differs", any(sequence_a /= sequence_rank1))
  call assert_true("PCG64 seed stream differs", any(sequence_a /= sequence_seed2))

  print *, "test_random: all tests passed."
end program test_random
