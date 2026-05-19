module drift_mpi_runtime
#ifdef DRIFT_ENABLE_MPI_RUNTIME
  use mpi
#endif
  implicit none
  private

  public :: finalize_mpi_runtime
  public :: mpi_runtime_is_active
  public :: mpi_runtime_is_enabled
  public :: start_mpi_runtime

#ifdef DRIFT_ENABLE_MPI_RUNTIME
  logical :: runtime_started_by_drift = .false.
  logical :: runtime_active = .false.
#endif

contains

  logical function mpi_runtime_is_enabled() result(enabled)
#ifdef DRIFT_ENABLE_MPI_RUNTIME
    enabled = .true.
#else
    enabled = .false.
#endif
  end function mpi_runtime_is_enabled

  logical function mpi_runtime_is_active() result(active)
#ifdef DRIFT_ENABLE_MPI_RUNTIME
    active = runtime_active
#else
    active = .false.
#endif
  end function mpi_runtime_is_active

  subroutine start_mpi_runtime(requested, rank, world_size, active)
    logical, intent(in) :: requested
    integer, intent(inout) :: rank
    integer, intent(inout) :: world_size
    logical, intent(out) :: active
#ifdef DRIFT_ENABLE_MPI_RUNTIME
    logical :: initialized
    logical :: finalized
    integer :: ierr

    active = .false.
    if (.not. requested) return
    call MPI_Finalized(finalized, ierr)
    if (ierr /= MPI_SUCCESS .or. finalized) return
    call MPI_Initialized(initialized, ierr)
    if (ierr /= MPI_SUCCESS) return
    if (.not. initialized) then
      call MPI_Init(ierr)
      if (ierr /= MPI_SUCCESS) return
      runtime_started_by_drift = .true.
    end if
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    if (ierr /= MPI_SUCCESS) return
    call MPI_Comm_size(MPI_COMM_WORLD, world_size, ierr)
    if (ierr /= MPI_SUCCESS) return
    runtime_active = .true.
    active = .true.
#else
    active = .false.
#endif
  end subroutine start_mpi_runtime

  subroutine finalize_mpi_runtime()
#ifdef DRIFT_ENABLE_MPI_RUNTIME
    logical :: finalized
    integer :: ierr

    if (.not. runtime_started_by_drift) return
    call MPI_Finalized(finalized, ierr)
    if (ierr == MPI_SUCCESS .and. .not. finalized) call MPI_Finalize(ierr)
    runtime_started_by_drift = .false.
    runtime_active = .false.
#endif
  end subroutine finalize_mpi_runtime

end module drift_mpi_runtime
