!  File: oh_type.F90
!  Version 1.1.1 (2015/10/23)
!  Copyright (C) 2009-2015  Hiroshi Nakashima <h.nakashima@media.kyoto-u.ac.jp>
!                           (ACCMS, Kyoto University)
!  This program can be freely used, redistributed and modified for non-
!  commercial purpose providing that the copyright notice above remains
!  unchanged.
#include "oh_config.h"
module oh_type
    use iso_c_binding, only: c_double, c_int, c_long_long
    implicit none

    type, bind(C) :: oh_mycomm
        integer(c_int) :: prime, sec, rank, root, black
    end type oh_mycomm

    type, bind(C) :: oh_particle
        real(c_double) :: x, y, z, vx, vy, vz
        real(c_double) :: radius, mass, charge, weight
        real(c_double) :: source_time, flight_time, flight_distance, source_area
        integer(c_int) :: pid
        integer(c_int) :: preside
        integer(c_long_long) :: trace_id  ! Unique particle tracking ID

#ifdef OH_BIG_SPACE
        integer(c_long_long) :: nid
#else
        integer(c_int) :: nid
#endif

        integer(c_int) :: spec
        integer(c_int) :: source_face, size_bin, status
    end type

    !> preside
    integer(c_int), parameter :: OH_PCL_ALIVE = 0
    integer(c_int), parameter :: OH_PCL_INJECTED = 1
    integer(c_int), parameter :: OH_PCL_TO_BE_ACCUMULATED = -1
    integer(c_int), parameter :: OH_PCL_TO_BE_ACCUMULATED_AS_ANTIPCL = -2
    integer(c_int), parameter :: OH_PCL_TO_BE_ACCUMULATED_TO_COND = -3
    integer(c_int), parameter :: OH_PCL_TO_BE_ACCUMULATED_TO_COND_AS_ANTIPCL = -4
end module
