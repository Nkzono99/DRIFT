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
  use ohhelp1, only: oh1_all_reduce, oh1_broadcast, oh1_reduce
  use oh_type, only: oh_mycomm, oh_particle, OH_PCL_ALIVE, OH_PCL_INJECTED, OH_PCL_TO_BE_ACCUMULATED, &
    OH_PCL_TO_BE_ACCUMULATED_AS_ANTIPCL, OH_PCL_TO_BE_ACCUMULATED_TO_COND, &
    OH_PCL_TO_BE_ACCUMULATED_TO_COND_AS_ANTIPCL
  implicit none
  private
  public :: OH_PCL_ALIVE
  public :: OH_PCL_INJECTED
  public :: OH_PCL_TO_BE_ACCUMULATED
  public :: OH_PCL_TO_BE_ACCUMULATED_AS_ANTIPCL
  public :: OH_PCL_TO_BE_ACCUMULATED_TO_COND
  public :: OH_PCL_TO_BE_ACCUMULATED_TO_COND_AS_ANTIPCL
  public :: oh_mycomm
  public :: oh_particle
  public :: oh2_set_total_particles
  public :: oh3_init
  public :: oh3_map_particle_to_neighbor
  public :: oh3_transbound
  public :: ohhelp_allreduce_real_sum
  public :: ohhelp_broadcast_real
  public :: ohhelp_reduce_real_sum

  interface
    subroutine oh2_set_total_particles() bind(C, name="oh2_set_total_particles_")
    end subroutine oh2_set_total_particles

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

    integer(c_int) function oh3_map_particle_to_neighbor(x, y, z, ps) bind(C, name="oh3_map_particle_to_neighbor_")
      import :: c_double, c_int
      real(c_double), intent(inout) :: x
      real(c_double), intent(inout) :: y
      real(c_double), intent(inout) :: z
      integer(c_int), intent(in) :: ps
    end function oh3_map_particle_to_neighbor
  end interface

contains

  subroutine ohhelp_broadcast_real(primary, secondary)
    real(c_double), intent(inout) :: primary(:)
    real(c_double), intent(inout) :: secondary(:)
    real(c_double) :: primary_dummy(1)
    real(c_double) :: secondary_dummy(1)

    primary_dummy = 0.0_c_double
    secondary_dummy = 0.0_c_double
    if (size(primary) > 0 .and. size(secondary) > 0) then
      call oh1_broadcast(primary(1), secondary(1), size(primary), size(secondary), MPI_DOUBLE_PRECISION, MPI_DOUBLE_PRECISION)
    else if (size(primary) > 0) then
      call oh1_broadcast(primary(1), secondary_dummy(1), size(primary), 0, MPI_DOUBLE_PRECISION, MPI_DOUBLE_PRECISION)
    else if (size(secondary) > 0) then
      call oh1_broadcast(primary_dummy(1), secondary(1), 0, size(secondary), MPI_DOUBLE_PRECISION, MPI_DOUBLE_PRECISION)
    end if
  end subroutine ohhelp_broadcast_real

  subroutine ohhelp_allreduce_real_sum(primary, secondary)
    real(c_double), intent(inout) :: primary(:)
    real(c_double), intent(inout) :: secondary(:)
    real(c_double) :: primary_dummy(1)
    real(c_double) :: secondary_dummy(1)

    primary_dummy = 0.0_c_double
    secondary_dummy = 0.0_c_double
    if (size(primary) > 0 .and. size(secondary) > 0) then
      call oh1_all_reduce( &
        primary(1), secondary(1), size(primary), size(secondary), MPI_DOUBLE_PRECISION, MPI_DOUBLE_PRECISION, &
        MPI_SUM, MPI_SUM &
      )
    else if (size(primary) > 0) then
      call oh1_all_reduce( &
        primary(1), secondary_dummy(1), size(primary), 0, MPI_DOUBLE_PRECISION, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_SUM &
      )
    else if (size(secondary) > 0) then
      call oh1_all_reduce( &
        primary_dummy(1), secondary(1), 0, size(secondary), MPI_DOUBLE_PRECISION, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_SUM &
      )
    end if
  end subroutine ohhelp_allreduce_real_sum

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
