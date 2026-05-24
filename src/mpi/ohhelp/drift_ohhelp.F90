!> DRIFT-local OhHelp boundary.
!>
!> Keep direct OhHelp imports behind this module so the simulator can evolve a
!> DRIFT-specific spatial decomposition layer without spreading OhHelp imports
!> across physics and I/O modules.
module drift_ohhelp
  use iso_c_binding, only: c_double, c_int, c_long_long, c_loc, c_ptr, c_sizeof, c_size_t
  use mpi, only: MPI_COMM_WORLD, MPI_DOUBLE_PRECISION, MPI_SUCCESS, MPI_SUM, MPI_Comm_rank
  use ohhelp_v2, only: &
    OH_PARTICLES_BORROWED, &
    OH_MODE_NORMAL_PRIMARY, OH_MODE_NORMAL_SECONDARY, OH_MODE_REBALANCE_SECONDARY, &
    OH_MODE_ANY_PRIMARY, OH_MODE_ANY_SECONDARY, oh_context_associated, oh_context_bcast_field, &
    oh_context_bind_particle_accounting, oh_context_bind_particles, oh_context_bind_region_ids, oh_context_broadcast, &
    oh_context_configure_level3, oh_context_configure_particles, oh_context_create, &
    oh_context_get_region_ids, oh_context_handle, oh_context_inject_particle, &
    oh_context_reduce, oh_context_set_particle_adapter, &
    oh_context_set_region_weights, oh_context_set_total_particles, oh_context_transbound3, oh_mycomm => oh_mycomm_v2, &
    oh_particle_adapter_associated, &
    oh_particle_adapter_create_byte, oh_particle_adapter_handle, oh_particle_adapter_use_integer_fields, &
    oh_particle_adapter_use_level3_position_fields, oh_particle_field_offset
  implicit none
  private
  public :: OH_MODE_ANY_PRIMARY
  public :: OH_MODE_ANY_SECONDARY
  public :: OH_MODE_NORMAL_PRIMARY
  public :: OH_MODE_NORMAL_SECONDARY
  public :: OH_MODE_REBALANCE_SECONDARY
  public :: OH_PCL_ALIVE
  public :: oh_context_handle
  public :: oh_mycomm
  public :: oh_particle
  public :: oh_particle_adapter_handle
  public :: oh2_inject_particle
  public :: oh2_set_total_particles
  public :: oh3_bcast_field
  public :: oh3_get_region_ids
  public :: oh3_init
  public :: oh3_transbound
  public :: ohhelp_set_region_weights
  public :: ohhelp_broadcast_real
  public :: ohhelp_reduce_real_sum

  integer(c_int), parameter :: OH_PCL_ALIVE = 0_c_int
  integer(c_int), parameter :: OH_PCL_INJECTED = 1_c_int
  integer(c_int), parameter :: OH_PCL_TO_BE_ACCUMULATED = -1_c_int
  integer(c_int), parameter :: OH_PCL_TO_BE_ACCUMULATED_AS_ANTIPCL = -2_c_int
  integer(c_int), parameter :: OH_PCL_TO_BE_ACCUMULATED_TO_COND = -3_c_int
  integer(c_int), parameter :: OH_PCL_TO_BE_ACCUMULATED_TO_COND_AS_ANTIPCL = -4_c_int

  type, bind(C) :: oh_particle
    real(c_double) :: x, y, z, vx, vy, vz
    real(c_double) :: radius, mass, charge, weight
    real(c_double) :: source_time, flight_time, flight_distance, source_area
    integer(c_int) :: pid
    integer(c_int) :: preside
    integer(c_long_long) :: trace_id
    integer(c_int) :: nid
    integer(c_int) :: spec
    integer(c_int) :: source_face, size_bin, status
  end type oh_particle

  type(oh_particle_adapter_handle), save :: drift_particle_adapter
  type(oh_context_handle), save :: drift_ohhelp_context
  logical, save :: drift_particle_adapter_ready = .false.
  logical, save :: drift_ohhelp_context_ready = .false.

contains

  subroutine ensure_ohhelp_context()
    integer(c_int) :: ierr

    if (drift_ohhelp_context_ready .and. oh_context_associated(drift_ohhelp_context)) return

    call oh_context_create(drift_ohhelp_context, MPI_COMM_WORLD, ierr)
    if (ierr /= MPI_SUCCESS) error stop "failed to create OhHelp v2 context"
    drift_ohhelp_context_ready = .true.
  end subroutine ensure_ohhelp_context

  subroutine ensure_drift_particle_adapter()
    type(oh_particle), target :: particle
    integer(c_int) :: ierr
    integer(c_size_t) :: nid_offset
    integer(c_size_t) :: spec_offset
    integer(c_size_t) :: x_offset
    integer(c_size_t) :: y_offset
    integer(c_size_t) :: z_offset

    if (drift_particle_adapter_ready .and. oh_particle_adapter_associated(drift_particle_adapter)) return

    call oh_particle_adapter_create_byte(drift_particle_adapter, c_sizeof(particle), ierr)
    if (ierr /= 0_c_int) error stop "failed to create OhHelp v2 particle adapter"

    nid_offset = oh_particle_field_offset(c_loc(particle), c_loc(particle%nid))
    spec_offset = oh_particle_field_offset(c_loc(particle), c_loc(particle%spec))
    x_offset = oh_particle_field_offset(c_loc(particle), c_loc(particle%x))
    y_offset = oh_particle_field_offset(c_loc(particle), c_loc(particle%y))
    z_offset = oh_particle_field_offset(c_loc(particle), c_loc(particle%z))

    call oh_particle_adapter_use_integer_fields( &
      drift_particle_adapter, nid_offset, c_sizeof(particle%nid), spec_offset, c_sizeof(particle%spec) &
    )
    call oh_particle_adapter_use_level3_position_fields(drift_particle_adapter, x_offset, y_offset, z_offset)
    drift_particle_adapter_ready = .true.
  end subroutine ensure_drift_particle_adapter

  subroutine oh3_init(sdid, nspec, maxfrac, nphgram, totalp, &
                      pbuf, pbase, maxlocalp, mycomm, nbor, pcoord, &
                      sdoms, scoord, nbound, bcond, bounds, ftypes, &
                      cfields, ctypes, fsizes, &
                      stats, repiter, verbose)
    integer(c_int), target, intent(out) :: sdid(2)
    integer(c_int), intent(in) :: nspec
    integer(c_int), intent(in) :: maxfrac
    integer(c_int), target, intent(inout) :: nphgram(:, :, :)
    integer(c_int), target, intent(out) :: totalp(:, :)
    type(oh_particle), target, intent(inout) :: pbuf(:)
    integer(c_int), target, intent(out) :: pbase(3)
    integer(c_int), intent(in) :: maxlocalp
    type(oh_mycomm), target, intent(out) :: mycomm
    integer(c_int), target, intent(inout) :: nbor(3, 3, 3)
    integer(c_int), target, intent(in) :: pcoord(3)
    integer(c_int), target, intent(inout) :: sdoms(:, :, :)
    integer(c_int), target, intent(in) :: scoord(2, 3)
    integer(c_int), intent(in) :: nbound
    integer(c_int), target, intent(in) :: bcond(2, 3)
    integer(c_int), target, intent(inout) :: bounds(:, :, :)
    integer(c_int), target, intent(in) :: ftypes(:, :)
    integer(c_int), target, intent(in) :: cfields(:)
    integer(c_int), target, intent(in) :: ctypes(:, :, :, :)
    integer(c_int), target, intent(out) :: fsizes(:, :, :)
    integer(c_int), intent(in) :: stats
    integer(c_int), intent(in) :: repiter
    integer(c_int), intent(in) :: verbose
    integer(c_int), allocatable, target :: context_bcond(:, :)
    integer(c_int), allocatable, target :: context_bounds(:, :, :)
    type(c_ptr) :: pbuf_ptr
    type(c_ptr) :: sdid_ptr
    type(c_ptr) :: nphgram_ptr
    type(c_ptr) :: pbase_ptr
    type(c_ptr) :: totalp_ptr
    integer(c_int) :: ierr
    integer(c_int) :: rank

    call ensure_ohhelp_context()
    call ensure_drift_particle_adapter()

    ierr = MPI_SUCCESS
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    if (ierr /= MPI_SUCCESS) error stop "failed to query MPI rank for OhHelp context"

    sdid = [rank, -1_c_int]
    totalp = 0_c_int
    pbase = 0_c_int
    pbuf_ptr = c_loc(pbuf(1))
    sdid_ptr = c_loc(sdid(1))
    nphgram_ptr = c_loc(nphgram(1, 1, 1))
    totalp_ptr = c_loc(totalp(1, 1))
    pbase_ptr = c_loc(pbase(1))

    if (sdoms(1, 1, 1) > sdoms(2, 1, 1)) call fill_regular_decomposition(sdoms, bounds, pcoord, scoord, bcond)
    allocate (context_bcond(size(bcond, 1), size(bcond, 2)))
    allocate (context_bounds(size(bounds, 1), size(bounds, 2), size(bounds, 3)))
    context_bcond = max(0_c_int, bcond - 1_c_int)
    context_bounds = max(0_c_int, bounds - 1_c_int)

    call oh_context_set_particle_adapter(drift_ohhelp_context, drift_particle_adapter)
    call oh_context_configure_particles(drift_ohhelp_context, nspec, maxfrac)
    call oh_context_bind_region_ids(drift_ohhelp_context, sdid_ptr, OH_PARTICLES_BORROWED)
    call oh_context_bind_particle_accounting( &
      drift_ohhelp_context, nphgram_ptr, totalp_ptr, pbase_ptr, OH_PARTICLES_BORROWED &
    )
    call oh_context_bind_particles(drift_ohhelp_context, pbuf_ptr, maxlocalp, OH_PARTICLES_BORROWED)
    call oh_context_configure_level3( &
      drift_ohhelp_context, c_loc(pcoord(1)), c_loc(sdoms(1, 1, 1)), c_loc(scoord(1, 1)), nbound, &
      c_loc(context_bcond(1, 1)), c_loc(context_bounds(1, 1, 1)), c_loc(ftypes(1, 1)), c_loc(cfields(1)), &
      c_loc(ctypes(1, 1, 1, 1)), c_loc(fsizes(1, 1, 1)) &
    )
    mycomm%prime = 0_c_int
    mycomm%sec = 0_c_int
    mycomm%rank = rank
    mycomm%root = -1_c_int
    mycomm%black = 0_c_int
  end subroutine oh3_init

  subroutine fill_regular_decomposition(sdoms, bounds, pcoord, scoord, bcond)
    integer(c_int), intent(out) :: sdoms(:, :, :)
    integer(c_int), intent(out) :: bounds(:, :, :)
    integer(c_int), intent(in) :: pcoord(3)
    integer(c_int), intent(in) :: scoord(2, 3)
    integer(c_int), intent(in) :: bcond(2, 3)
    integer(c_int) :: axis
    integer(c_int) :: chunk
    integer(c_int) :: coord(3)
    integer(c_int) :: light_count
    integer(c_int) :: light_size
    integer(c_int) :: node
    integer(c_int) :: remainder
    integer(c_int) :: size_axis

    if (any(pcoord <= 0_c_int)) error stop "OhHelp pcoord entries must be positive"
    if (size(sdoms, 3) /= product(pcoord)) error stop "OhHelp sdoms node count does not match pcoord"

    sdoms = 0_c_int
    bounds = 1_c_int
    do node = 0_c_int, product(pcoord) - 1_c_int
      coord(1) = mod(node, pcoord(1))
      coord(2) = mod(node / pcoord(1), pcoord(2))
      coord(3) = node / (pcoord(1) * pcoord(2))
      do axis = 1_c_int, 3_c_int
        size_axis = scoord(2, axis) - scoord(1, axis)
        if (size_axis <= 0_c_int) error stop "OhHelp coordinate upper bound must exceed lower bound"
        light_size = size_axis / pcoord(axis)
        remainder = mod(size_axis, pcoord(axis))
        light_count = pcoord(axis) - remainder
        if (coord(axis) < light_count) then
          chunk = light_size
          sdoms(1, axis, node + 1_c_int) = scoord(1, axis) + coord(axis) * light_size
        else
          chunk = light_size + 1_c_int
          sdoms(1, axis, node + 1_c_int) = &
            scoord(1, axis) + light_count * light_size + (coord(axis) - light_count) * chunk
        end if
        sdoms(2, axis, node + 1_c_int) = sdoms(1, axis, node + 1_c_int) + chunk
        if (coord(axis) == 0_c_int) bounds(1, axis, node + 1_c_int) = bcond(1, axis)
        if (coord(axis) == pcoord(axis) - 1_c_int) bounds(2, axis, node + 1_c_int) = bcond(2, axis)
      end do
    end do
  end subroutine fill_regular_decomposition

  integer(c_int) function oh3_transbound(currmode, stats) result(newmode)
    integer(c_int), intent(in) :: currmode
    integer(c_int), intent(in) :: stats

    call ensure_ohhelp_context()
    newmode = oh_context_transbound3(drift_ohhelp_context, currmode, stats)
  end function oh3_transbound

  subroutine oh3_get_region_ids(sdid)
    integer(c_int), target, intent(out) :: sdid(2)

    call ensure_ohhelp_context()
    call oh_context_get_region_ids(drift_ohhelp_context, c_loc(sdid(1)))
  end subroutine oh3_get_region_ids

  subroutine oh2_inject_particle(particle)
    type(oh_particle), target, intent(in) :: particle

    call ensure_ohhelp_context()
    call oh_context_inject_particle(drift_ohhelp_context, c_loc(particle))
  end subroutine oh2_inject_particle

  subroutine oh2_set_total_particles()

    call ensure_ohhelp_context()
    call oh_context_set_total_particles(drift_ohhelp_context)
  end subroutine oh2_set_total_particles

  subroutine oh3_bcast_field(pfld, sfld, ftype)
    real(c_double), target, intent(in) :: pfld
    real(c_double), target, intent(out) :: sfld
    integer(c_int), intent(in) :: ftype
    integer(c_int) :: context_ftype

    call ensure_ohhelp_context()
    if (ftype <= 0_c_int) error stop "OhHelp field type id must be one-based"
    context_ftype = ftype - 1_c_int
    call oh_context_bcast_field(drift_ohhelp_context, c_loc(pfld), c_loc(sfld), context_ftype)
  end subroutine oh3_bcast_field

  subroutine ohhelp_set_region_weights(weights)
    real(c_double), target, intent(in) :: weights(:)

    call ensure_ohhelp_context()
    if (size(weights) <= 0) error stop "OhHelp region weights must not be empty"
    call oh_context_set_region_weights(drift_ohhelp_context, weights)
  end subroutine ohhelp_set_region_weights

  subroutine ohhelp_broadcast_real(primary, secondary)
    real(c_double), target, intent(inout) :: primary(:)
    real(c_double), target, intent(inout) :: secondary(:)
    real(c_double), target :: primary_dummy(1)
    real(c_double), target :: secondary_dummy(1)

    primary_dummy = 0.0_c_double
    secondary_dummy = 0.0_c_double
    call ensure_ohhelp_context()
    if (size(primary) > 0 .and. size(secondary) > 0) then
      call oh_context_broadcast(drift_ohhelp_context, c_loc(primary(1)), c_loc(secondary(1)), size(primary), size(secondary), &
        MPI_DOUBLE_PRECISION, MPI_DOUBLE_PRECISION)
    else if (size(primary) > 0) then
      call oh_context_broadcast(drift_ohhelp_context, c_loc(primary(1)), c_loc(secondary_dummy(1)), size(primary), 0, &
        MPI_DOUBLE_PRECISION, MPI_DOUBLE_PRECISION)
    else if (size(secondary) > 0) then
      call oh_context_broadcast(drift_ohhelp_context, c_loc(primary_dummy(1)), c_loc(secondary(1)), 0, size(secondary), &
        MPI_DOUBLE_PRECISION, MPI_DOUBLE_PRECISION)
    end if
  end subroutine ohhelp_broadcast_real

  subroutine ohhelp_reduce_real_sum(primary, secondary)
    real(c_double), target, intent(inout) :: primary(:)
    real(c_double), target, intent(in) :: secondary(:)
    real(c_double), target :: primary_dummy(1)
    real(c_double), target :: secondary_dummy(1)

    primary_dummy = 0.0_c_double
    secondary_dummy = 0.0_c_double
    call ensure_ohhelp_context()
    if (size(primary) > 0 .and. size(secondary) > 0) then
      call oh_context_reduce( &
        drift_ohhelp_context, c_loc(primary(1)), c_loc(secondary(1)), size(primary), size(secondary), &
        MPI_DOUBLE_PRECISION, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_SUM &
      )
    else if (size(primary) > 0) then
      call oh_context_reduce( &
        drift_ohhelp_context, c_loc(primary(1)), c_loc(secondary_dummy(1)), size(primary), 0, &
        MPI_DOUBLE_PRECISION, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_SUM &
      )
    else if (size(secondary) > 0) then
      call oh_context_reduce( &
        drift_ohhelp_context, c_loc(primary_dummy(1)), c_loc(secondary(1)), 0, size(secondary), &
        MPI_DOUBLE_PRECISION, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_SUM &
      )
    end if
  end subroutine ohhelp_reduce_real_sum
end module drift_ohhelp
