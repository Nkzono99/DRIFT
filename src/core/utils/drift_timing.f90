module drift_timing
  use drift_kinds, only: dp
  use iso_fortran_env, only: int64
  use mpi, only: MPI_SUCCESS, MPI_Finalized, MPI_Initialized, MPI_Wtime
  implicit none
  private

  public :: wall_time_seconds

contains

  real(dp) function wall_time_seconds() result(seconds)
    logical :: finalized
    logical :: initialized
    integer :: ierr
    integer(int64) :: count
    integer(int64) :: rate
    integer(int64) :: count_max

    initialized = .false.
    finalized = .false.
    call MPI_Initialized(initialized, ierr)
    if (ierr == MPI_SUCCESS .and. initialized) call MPI_Finalized(finalized, ierr)
    if (ierr == MPI_SUCCESS .and. initialized .and. .not. finalized) then
      seconds = real(MPI_Wtime(), dp)
      return
    end if

    call system_clock(count=count, count_rate=rate, count_max=count_max)
    if (rate > 0_int64) then
      seconds = real(count, dp) / real(rate, dp)
    else
      seconds = 0.0_dp
    end if
  end function wall_time_seconds

end module drift_timing
