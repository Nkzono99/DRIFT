module drift_random
  use iso_c_binding, only: c_associated, c_int64_t, c_null_ptr, c_ptr
  use drift_kinds, only: dp
  use m_pcg64_bind, only: pcg64_create, pcg64_destroy, pcg64_random_double53
  use stdlib_hash_64bit, only: int_hash, spooky_hash
#ifdef _OPENMP
  use omp_lib, only: omp_get_thread_num
#endif
  implicit none
  private
  public :: initialize_random_seed
  public :: random_uniform

  type(c_ptr) :: rng = c_null_ptr
  integer(c_int64_t) :: rng_seed = 0_c_int64_t
  integer(c_int64_t) :: rng_rank = 0_c_int64_t
  integer(c_int64_t) :: active_seed = huge(0_c_int64_t)
  integer(c_int64_t) :: active_rank = huge(0_c_int64_t)

!$omp threadprivate(rng, active_seed, active_rank)

contains

  subroutine initialize_random_seed(seed, rank)
    integer, intent(in) :: seed
    integer, intent(in) :: rank

    rng_seed = int(seed, c_int64_t)
    rng_rank = int(rank, c_int64_t)
    call initialize_thread_rng()
  end subroutine initialize_random_seed

  real(dp) function random_uniform() result(value)
    call ensure_thread_rng()
    value = real(pcg64_random_double53(rng), dp)
  end function random_uniform

  subroutine ensure_thread_rng()
    if (.not. c_associated(rng) .or. active_seed /= rng_seed .or. active_rank /= rng_rank) then
      call initialize_thread_rng()
    end if
  end subroutine ensure_thread_rng

  subroutine initialize_thread_rng()
    integer(c_int64_t) :: thread_id

#ifdef _OPENMP
    thread_id = int(omp_get_thread_num(), c_int64_t)
#else
    thread_id = 0_c_int64_t
#endif

    if (c_associated(rng)) call pcg64_destroy(rng)
    rng = pcg64_create(rng_seed, make_stream_id(rng_seed, rng_rank, thread_id))
    if (.not. c_associated(rng)) error stop "failed to initialize PCG64 random generator"
    active_seed = rng_seed
    active_rank = rng_rank
  end subroutine initialize_thread_rng

  function make_stream_id(seed, rank, thread_id) result(stream_id)
    integer(c_int64_t), intent(in) :: seed
    integer(c_int64_t), intent(in) :: rank
    integer(c_int64_t), intent(in) :: thread_id
    integer(c_int64_t) :: stream_id
    integer(c_int64_t) :: hash_code(2)
    integer(c_int64_t) :: stream_key(2)
    integer(int_hash) :: hash_seed(2)

    stream_key = [seed, ieor(shiftl(rank, 32), thread_id)]
    hash_seed = [0_int_hash, 0_int_hash]
    hash_code = spooky_hash(stream_key, hash_seed)
    stream_id = hash_code(1)
  end function make_stream_id

end module drift_random
