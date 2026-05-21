#define OH_LIB_LEVEL 3
#include "ohhelp_f.h"

!> DRIFT-local OhHelp boundary.
!>
!> Keep direct OhHelp imports behind this module so the simulator can evolve a
!> DRIFT-specific spatial decomposition layer without spreading `ohhelp_f.h`
!> includes across physics and I/O modules.
module drift_ohhelp
  use iso_c_binding, only: c_double, c_int
  use mpi, only: MPI_DOUBLE_PRECISION, MPI_SUM
  use ohhelp1, only: oh1_reduce
  use ohhelp2, only: oh2_max_local_particles
  use oh_type, only: oh_mycomm, oh_particle, OH_PCL_ALIVE
  implicit none
  private
  public :: OH_PCL_ALIVE
  public :: oh_mycomm
  public :: oh_particle
  public :: oh3_init
  public :: oh3_transbound
  public :: ohhelp_max_local_particles
  public :: ohhelp_reduce_real_sum

  interface
    subroutine oh3_init(sdid, nspec, maxfrac, nphgram, totalp, &
                        pbuf, pbase, maxlocalp, mycomm, nbor, pcoord, &
                        sdoms, scoord, nbound, bcond, bounds, ftypes, &
                        cfields, ctypes, fsizes, &
                        stats, repiter, verbose) bind(C, name="oh3_init_")
      import :: c_int, oh_mycomm, oh_particle
      integer(c_int), intent(out) :: sdid(*)
      integer(c_int), intent(in) :: nspec
      integer(c_int), intent(in) :: maxfrac
      integer(c_int), intent(inout) :: nphgram(*)
      integer(c_int), intent(out) :: totalp(*)
      type(oh_particle), intent(inout) :: pbuf(*)
      integer(c_int), intent(out) :: pbase(*)
      integer(c_int), intent(in) :: maxlocalp
      type(oh_mycomm), intent(out) :: mycomm
      integer(c_int), intent(inout) :: nbor(*)
      integer(c_int), intent(in) :: pcoord(*)
      integer(c_int), intent(inout) :: sdoms(*)
      integer(c_int), intent(in) :: scoord(*)
      integer(c_int), intent(in) :: nbound
      integer(c_int), intent(in) :: bcond(*)
      integer(c_int), intent(inout) :: bounds(*)
      integer(c_int), intent(in) :: ftypes(*)
      integer(c_int), intent(in) :: cfields(*)
      integer(c_int), intent(in) :: ctypes(*)
      integer(c_int), intent(out) :: fsizes(*)
      integer(c_int), intent(in) :: stats
      integer(c_int), intent(in) :: repiter
      integer(c_int), intent(in) :: verbose
    end subroutine oh3_init

    integer(c_int) function oh3_transbound(currmode, stats) bind(C, name="oh3_transbound_")
      import :: c_int
      integer(c_int), intent(in) :: currmode
      integer(c_int), intent(in) :: stats
    end function oh3_transbound
  end interface

contains

  integer function ohhelp_max_local_particles(global_particle_limit, maxfrac, minmargin) result(maxlocalp)
    integer(kind=8), intent(in) :: global_particle_limit
    integer, intent(in) :: maxfrac
    integer, intent(in) :: minmargin

    maxlocalp = oh2_max_local_particles(max(1_8, global_particle_limit), max(1, maxfrac), max(1, minmargin))
  end function ohhelp_max_local_particles

  subroutine ohhelp_reduce_real_sum(primary, secondary)
    real(c_double), intent(inout) :: primary(:)
    real(c_double), intent(in) :: secondary(:)
    real(c_double) :: primary_dummy(1)
    real(c_double) :: secondary_dummy(1)

    primary_dummy = 0.0_c_double
    secondary_dummy = 0.0_c_double
    if (size(primary) > 0 .and. size(secondary) > 0) then
      call oh1_reduce( &
        primary(1), secondary(1), size(primary), size(secondary), MPI_DOUBLE_PRECISION, MPI_DOUBLE_PRECISION, &
        MPI_SUM, MPI_SUM &
      )
    else if (size(primary) > 0) then
      call oh1_reduce( &
        primary(1), secondary_dummy(1), size(primary), 0, MPI_DOUBLE_PRECISION, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_SUM &
      )
    else if (size(secondary) > 0) then
      call oh1_reduce( &
        primary_dummy(1), secondary(1), 0, size(secondary), MPI_DOUBLE_PRECISION, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_SUM &
      )
    end if
  end subroutine ohhelp_reduce_real_sum
end module drift_ohhelp
