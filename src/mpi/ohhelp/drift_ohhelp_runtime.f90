module drift_ohhelp_runtime
  use drift_ohhelp, only: oh_mycomm, oh_particle, ohhelp_get_region_ids, ohhelp_initialize_context, &
    ohhelp_set_total_particles, ohhelp_transbound
  use drift_ohhelp_constants, only: OHHELP_PRIMARY, OHHELP_REGION_COUNT, OHHELP_SECONDARY, OHH_PRIMARY_MODE, &
    OHH_REQUIRES_BCAST, OHH_SECONDARY_MODE
  implicit none
  private

  integer, parameter :: OHHELP_MAXFRAC_DEFAULT = 10
  integer, parameter :: OHHELP_CAPACITY_PERCENT_DEFAULT = 10
  integer, parameter :: OHHELP_PERIODIC_BOUNDARY = 1
  integer, parameter :: OHHELP_OPEN_BOUNDARY = 2
  integer, parameter :: OHHELP_BOUNDARY_KIND_COUNT = 2
  integer, parameter :: OHHELP_FIELD_ELECTRIC = 1
  integer, parameter :: OHHELP_FIELD_CHARGING = 2
  integer, parameter :: OHHELP_FIELD_COUNT = 2
  integer, parameter :: OHHELP_FTYPE_ENTRY_COUNT = 7

  type :: t_OhhelpRuntimeState
    logical :: configured = .false.
    logical :: initialized = .false.
    integer :: nspec = 1
    integer :: maxfrac = OHHELP_MAXFRAC_DEFAULT
    integer :: capacity_percent = OHHELP_CAPACITY_PERCENT_DEFAULT
    integer :: maxlocalp = 0
    integer :: sdid(OHHELP_REGION_COUNT) = [-1, -1]
    integer :: pbase(3) = [0, 0, 0]
    integer :: pcoord(3) = [1, 1, 1]
    integer :: scoord(2, 3) = 0
    integer :: nbound = OHHELP_BOUNDARY_KIND_COUNT
    integer :: bcond(2, 3) = OHHELP_OPEN_BOUNDARY
    integer :: nbor(3, 3, 3) = 0
    type(oh_mycomm) :: mycomm
    type(oh_particle), allocatable :: pbuf(:)
    integer, allocatable :: nphgram(:, :, :)
    integer, allocatable :: totalp(:, :)
    integer, allocatable :: sdoms(:, :, :)
    integer, allocatable :: bounds(:, :, :)
    integer, allocatable :: ftypes(:, :)
    integer, allocatable :: cfields(:)
    integer, allocatable :: ctypes(:, :, :, :)
    integer, allocatable :: fsizes(:, :, :)
  end type t_OhhelpRuntimeState

  public :: OHHELP_MAXFRAC_DEFAULT
  public :: OHHELP_CAPACITY_PERCENT_DEFAULT
  public :: OHHELP_FIELD_CHARGING
  public :: OHHELP_FIELD_COUNT
  public :: OHHELP_FIELD_ELECTRIC
  public :: t_OhhelpRuntimeState
  public :: clear_ohhelp_runtime_state
  public :: configure_ohhelp_runtime_state
  public :: count_ohhelp_particle_buffer
  public :: initialize_ohhelp_runtime_state
  public :: transbound_ohhelp_runtime_state
  public :: update_ohhelp_particle_counts

contains

  subroutine configure_ohhelp_runtime_state( &
    state, global_shape, nodes, periodic_axes, max_particles, nspec, maxfrac, capacity_percent, global_particle_limit, &
    min_particle_margin &
  )
    type(t_OhhelpRuntimeState), intent(inout) :: state
    integer, intent(in) :: global_shape(3)
    integer, intent(in) :: nodes(3)
    logical, intent(in) :: periodic_axes(3)
    integer, intent(in) :: max_particles
    integer, intent(in), optional :: nspec
    integer, intent(in), optional :: maxfrac
    integer, intent(in), optional :: capacity_percent
    integer(kind=8), intent(in), optional :: global_particle_limit
    integer, intent(in), optional :: min_particle_margin
    integer :: nnode
    integer :: axis
    integer :: min_margin

    if (any(global_shape <= 0)) error stop "OhHelp global_shape entries must be positive"
    if (any(nodes <= 0)) error stop "OhHelp nodes entries must be positive"
    if (max_particles <= 0) error stop "OhHelp max_particles must be positive"

    call clear_ohhelp_runtime_state(state)
    state%configured = .true.
    state%nspec = 1
    if (present(nspec)) state%nspec = max(1, nspec)
    state%maxfrac = OHHELP_MAXFRAC_DEFAULT
    if (present(maxfrac)) state%maxfrac = max(1, min(100, maxfrac))
    state%capacity_percent = OHHELP_CAPACITY_PERCENT_DEFAULT
    if (present(capacity_percent)) state%capacity_percent = max(0, capacity_percent)
    min_margin = 0
    if (present(min_particle_margin)) min_margin = max(0, min_particle_margin)
    state%maxlocalp = max_particles + min_margin
    if (present(global_particle_limit)) then
      state%maxlocalp = max( &
        state%maxlocalp, &
        ohhelp_initial_max_local_particles(global_particle_limit, product(nodes), state%capacity_percent, max(1, min_margin)) &
      )
    end if
    state%pcoord = nodes
    state%pbase = [0, 0, 0]
    state%nbound = OHHELP_BOUNDARY_KIND_COUNT

    do axis = 1, 3
      state%scoord(:, axis) = [0, global_shape(axis)]
      state%bcond(:, axis) = OHHELP_OPEN_BOUNDARY
      if (periodic_axes(axis)) state%bcond(:, axis) = OHHELP_PERIODIC_BOUNDARY
    end do

    nnode = product(nodes)
    allocate (state%pbuf(state%maxlocalp))
    allocate (state%nphgram(nnode, state%nspec, OHHELP_REGION_COUNT))
    allocate (state%totalp(state%nspec, OHHELP_REGION_COUNT))
    allocate (state%sdoms(2, 3, nnode))
    allocate (state%bounds(2, 3, nnode))
    allocate (state%ftypes(OHHELP_FTYPE_ENTRY_COUNT, OHHELP_FIELD_COUNT + 1))
    allocate (state%cfields(1))
    allocate (state%ctypes(3, 2, state%nbound, 1))
    allocate (state%fsizes(2, 3, OHHELP_FIELD_COUNT))

    state%nphgram = 0
    state%totalp = 0
    state%bounds = 1
    state%ftypes = 0
    state%cfields = -1
    state%ctypes = 0
    state%fsizes = 0
    call configure_ohhelp_field_types(state%ftypes, state%nspec)
    state%nbor = 0
    state%nbor(1, 1, 1) = -1
    call set_active_sdom_sentinel(state%sdoms)
  end subroutine configure_ohhelp_runtime_state

  subroutine configure_ohhelp_field_types(ftypes, nspec)
    integer, intent(out) :: ftypes(:, :)
    integer, intent(in) :: nspec

    if (size(ftypes, 1) /= OHHELP_FTYPE_ENTRY_COUNT) error stop "OhHelp ftype entry count mismatch"
    if (size(ftypes, 2) < OHHELP_FIELD_COUNT + 1) error stop "OhHelp ftype table is too small"
    if (nspec <= 0) error stop "OhHelp field type nspec must be positive"

    ftypes = 0
    ! [element-size, extent-lower, extent-upper, bcast-lower, bcast-upper, reduce-lower, reduce-upper]
    ! The electric field packs Ex/Ey/Ez together and follows the MPIEMSES3D FEB
    ! descriptor shape so secondary field refresh can use OhHelp bcast directly
    ! on the persistent fsizes-aware region buffers.
    ftypes(:, OHHELP_FIELD_ELECTRIC) = [3, -1, 2, -1, 2, 0, 0]
    ftypes(:, OHHELP_FIELD_CHARGING) = [2 * nspec, 0, 0, -1, 2, 0, 0]
    ftypes(1, OHHELP_FIELD_COUNT + 1) = 0
  end subroutine configure_ohhelp_field_types

  subroutine clear_ohhelp_runtime_state(state)
    type(t_OhhelpRuntimeState), intent(inout) :: state

    state%configured = .false.
    state%initialized = .false.
    state%nspec = 1
    state%maxfrac = OHHELP_MAXFRAC_DEFAULT
    state%capacity_percent = OHHELP_CAPACITY_PERCENT_DEFAULT
    state%maxlocalp = 0
    state%sdid = [-1, -1]
    state%pbase = [0, 0, 0]
    state%pcoord = [1, 1, 1]
    state%scoord = 0
    state%nbound = OHHELP_BOUNDARY_KIND_COUNT
    state%bcond = OHHELP_OPEN_BOUNDARY
    state%nbor = 0
    if (allocated(state%pbuf)) deallocate (state%pbuf)
    if (allocated(state%nphgram)) deallocate (state%nphgram)
    if (allocated(state%totalp)) deallocate (state%totalp)
    if (allocated(state%sdoms)) deallocate (state%sdoms)
    if (allocated(state%bounds)) deallocate (state%bounds)
    if (allocated(state%ftypes)) deallocate (state%ftypes)
    if (allocated(state%cfields)) deallocate (state%cfields)
    if (allocated(state%ctypes)) deallocate (state%ctypes)
    if (allocated(state%fsizes)) deallocate (state%fsizes)
  end subroutine clear_ohhelp_runtime_state

  subroutine update_ohhelp_particle_counts(state)
    type(t_OhhelpRuntimeState), intent(inout) :: state

    if (.not. state%configured) error stop "OhHelp runtime state is not configured"
    call count_ohhelp_particle_buffer(state%pbuf, state%pbase, state%nspec, size(state%nphgram, 1), &
      state%totalp, state%nphgram)
  end subroutine update_ohhelp_particle_counts

  subroutine initialize_ohhelp_runtime_state(state, stats, repiter, verbose)
    type(t_OhhelpRuntimeState), intent(inout) :: state
    integer, intent(in), optional :: stats
    integer, intent(in), optional :: repiter
    integer, intent(in), optional :: verbose
    integer :: stats_value
    integer :: repiter_value
    integer :: verbose_value

    if (.not. state%configured) error stop "OhHelp runtime state is not configured"
    if (.not. allocated(state%pbuf)) error stop "OhHelp particle buffer is not allocated"
    stats_value = 0
    repiter_value = 0
    verbose_value = 0
    if (present(stats)) stats_value = stats
    if (present(repiter)) repiter_value = repiter
    if (present(verbose)) verbose_value = verbose

    call ohhelp_initialize_context( &
      state%sdid, state%nspec, state%maxfrac, state%nphgram, state%totalp, &
      state%pbuf, state%pbase, state%maxlocalp, state%mycomm, state%nbor, &
      state%pcoord, state%sdoms, state%scoord, state%nbound, state%bcond, &
      state%bounds, state%ftypes, state%cfields, state%ctypes, state%fsizes, &
      stats_value, repiter_value, verbose_value &
    )
    call ohhelp_set_total_particles()
    state%initialized = .true.
  end subroutine initialize_ohhelp_runtime_state

  integer function ohhelp_initial_max_local_particles( &
      global_particle_limit, node_count, capacity_percent, minmargin) result(maxlocalp)
    integer(kind=8), intent(in) :: global_particle_limit
    integer, intent(in) :: node_count
    integer, intent(in) :: capacity_percent
    integer, intent(in) :: minmargin
    integer(kind=8) :: base_per_rank
    integer(kind=8) :: capacity_margin
    integer(kind=8) :: capacity

    if (global_particle_limit <= 0) error stop "OhHelp global particle limit must be positive"
    if (node_count <= 0) error stop "OhHelp node count must be positive"
    if (capacity_percent < 0) error stop "OhHelp capacity_percent must be non-negative"
    base_per_rank = (global_particle_limit - 1_8) / int(node_count, kind=8) + 1_8
    if (capacity_percent == 0) then
      capacity_margin = 0_8
    else
      capacity_margin = (base_per_rank * int(capacity_percent, kind=8) - 1_8) / 100_8 + 1_8
    end if
    capacity = base_per_rank + max(capacity_margin, int(max(0, minmargin), kind=8))
    if (capacity > int(huge(maxlocalp), kind=8)) error stop "OhHelp particle capacity exceeds integer range"
    maxlocalp = int(capacity)
  end function ohhelp_initial_max_local_particles

  integer function transbound_ohhelp_runtime_state(state, currmode, stats) result(newmode)
    type(t_OhhelpRuntimeState), intent(inout) :: state
    integer, intent(in) :: currmode
    integer, intent(in), optional :: stats
    integer :: stats_value

    if (.not. state%initialized) error stop "OhHelp runtime state is not initialized"
    stats_value = 0
    if (present(stats)) stats_value = stats

    newmode = ohhelp_transbound(currmode, stats_value)
    call ohhelp_get_region_ids(state%sdid)
    call mark_local_counts_after_transbound(state)
  end function transbound_ohhelp_runtime_state

  subroutine count_ohhelp_particle_buffer(pbuf, pbase, nspec, nnode, totalp, nphgram)
    type(oh_particle), intent(in) :: pbuf(:)
    integer, intent(in) :: pbase(3)
    integer, intent(in) :: nspec
    integer, intent(in) :: nnode
    integer, intent(out) :: totalp(nspec, OHHELP_REGION_COUNT)
    integer, intent(out) :: nphgram(nnode, nspec, OHHELP_REGION_COUNT)
    integer :: ps
    integer :: first
    integer :: last
    integer :: iparticle
    integer :: node
    integer :: spec

    if (nspec <= 0) error stop "OhHelp nspec must be positive"
    if (nnode <= 0) error stop "OhHelp nnode must be positive"
    if (any(pbase < 0) .or. pbase(2) > pbase(3)) error stop "invalid OhHelp particle bases"
    if (pbase(3) > size(pbuf)) error stop "OhHelp particle count outside buffer"

    totalp = 0
    nphgram = 0
    do ps = OHHELP_PRIMARY, OHHELP_SECONDARY
      call ohhelp_particle_range_for_region(ps, pbase, first, last)
      if (last < first) cycle
      do iparticle = first, last
        spec = max(1, min(nspec, pbuf(iparticle)%spec))
        node = pbuf(iparticle)%nid + 1
        if (node <= 0) cycle
        if (node < 1 .or. node > nnode) error stop "OhHelp particle nid outside node range"
        totalp(spec, ps) = totalp(spec, ps) + 1
        nphgram(node, spec, ps) = nphgram(node, spec, ps) + 1
      end do
    end do
  end subroutine count_ohhelp_particle_buffer

  subroutine mark_local_counts_after_transbound(state)
    type(t_OhhelpRuntimeState), intent(inout) :: state
    integer :: ps
    integer :: subdomain_id

    state%nphgram = 0
    do ps = 1, OHHELP_REGION_COUNT
      subdomain_id = state%sdid(ps)
      if (subdomain_id < 0) cycle
      if (subdomain_id + 1 > size(state%nphgram, 1)) error stop "OhHelp sdid outside nphgram"
      state%nphgram(subdomain_id + 1, 1:state%nspec, ps) = state%totalp(1:state%nspec, ps)
    end do
  end subroutine mark_local_counts_after_transbound

  subroutine set_active_sdom_sentinel(sdoms)
    integer, intent(out) :: sdoms(:, :, :)

    if (size(sdoms, 1) < 2 .or. size(sdoms, 2) < 3 .or. size(sdoms, 3) < 1) &
      error stop "OhHelp sdoms must have shape (2,3,nnode)"

    sdoms = 0
    sdoms(1, 1, 1) = 1
    sdoms(2, 1, 1) = 0
  end subroutine set_active_sdom_sentinel

  subroutine ohhelp_particle_range_for_region(ps, pbase, first, last)
    integer, intent(in) :: ps
    integer, intent(in) :: pbase(3)
    integer, intent(out) :: first
    integer, intent(out) :: last

    if (ps == OHHELP_PRIMARY) then
      first = 1
      last = pbase(2)
    else if (ps == OHHELP_SECONDARY) then
      first = pbase(2) + 1
      last = pbase(3)
    else
      error stop "OhHelp particle region must be 1 or 2"
    end if
  end subroutine ohhelp_particle_range_for_region

end module drift_ohhelp_runtime
