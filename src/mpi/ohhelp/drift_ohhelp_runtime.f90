module drift_ohhelp_runtime
  use drift_domain_decomposition, only: split_axis_range
  use drift_ohhelp, only: oh_mycomm, oh_particle, oh3_init
  implicit none
  private

  integer, parameter :: OHHELP_REGION_COUNT = 2
  integer, parameter :: OHHELP_MAXFRAC_DEFAULT = 10

  type :: t_OhhelpRuntimeState
    logical :: configured = .false.
    logical :: initialized = .false.
    integer :: nspec = 1
    integer :: maxfrac = OHHELP_MAXFRAC_DEFAULT
    integer :: maxlocalp = 0
    integer :: sdid(OHHELP_REGION_COUNT) = [-1, -1]
    integer :: pbase(3) = [0, 0, 0]
    integer :: pcoord(3) = [1, 1, 1]
    integer :: scoord(2, 3) = 0
    integer :: nbound = 0
    integer :: bcond(2, 3) = 2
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
  public :: OHHELP_REGION_COUNT
  public :: t_OhhelpRuntimeState
  public :: clear_ohhelp_runtime_state
  public :: configure_ohhelp_runtime_state
  public :: count_ohhelp_particle_buffer
  public :: initialize_ohhelp_runtime_state
  public :: update_ohhelp_particle_counts

contains

  subroutine configure_ohhelp_runtime_state( &
    state, global_shape, nodes, periodic_axes, max_particles, nspec, maxfrac &
  )
    type(t_OhhelpRuntimeState), intent(inout) :: state
    integer, intent(in) :: global_shape(3)
    integer, intent(in) :: nodes(3)
    logical, intent(in) :: periodic_axes(3)
    integer, intent(in) :: max_particles
    integer, intent(in), optional :: nspec
    integer, intent(in), optional :: maxfrac
    integer :: nnode
    integer :: axis

    if (any(global_shape <= 0)) error stop "OhHelp global_shape entries must be positive"
    if (any(nodes <= 0)) error stop "OhHelp nodes entries must be positive"
    if (max_particles <= 0) error stop "OhHelp max_particles must be positive"

    call clear_ohhelp_runtime_state(state)
    state%configured = .true.
    state%nspec = 1
    if (present(nspec)) state%nspec = max(1, nspec)
    state%maxfrac = OHHELP_MAXFRAC_DEFAULT
    if (present(maxfrac)) state%maxfrac = max(0, maxfrac)
    state%maxlocalp = max_particles
    state%pcoord = nodes
    state%pbase = [0, 0, 0]

    do axis = 1, 3
      state%scoord(:, axis) = [0, global_shape(axis)]
      if (periodic_axes(axis)) then
        state%bcond(:, axis) = 1
      else
        state%bcond(:, axis) = 2
      end if
    end do

    nnode = product(nodes)
    allocate (state%pbuf(state%maxlocalp))
    allocate (state%nphgram(nnode, state%nspec, OHHELP_REGION_COUNT))
    allocate (state%totalp(state%nspec, OHHELP_REGION_COUNT))
    allocate (state%sdoms(2, 3, nnode))
    allocate (state%bounds(2, 3, 1))
    allocate (state%ftypes(7, 1))
    allocate (state%cfields(1))
    allocate (state%ctypes(3, 2, 1, 1))
    allocate (state%fsizes(2, 3, 1))

    state%nphgram = 0
    state%totalp = 0
    state%bounds = 0
    state%ftypes = 0
    state%cfields = -1
    state%ctypes = 0
    state%fsizes = 0
    state%nbor = 0
    call populate_static_sdoms(state%sdoms, global_shape, nodes)
  end subroutine configure_ohhelp_runtime_state

  subroutine clear_ohhelp_runtime_state(state)
    type(t_OhhelpRuntimeState), intent(inout) :: state

    state%configured = .false.
    state%initialized = .false.
    state%nspec = 1
    state%maxfrac = OHHELP_MAXFRAC_DEFAULT
    state%maxlocalp = 0
    state%sdid = [-1, -1]
    state%pbase = [0, 0, 0]
    state%pcoord = [1, 1, 1]
    state%scoord = 0
    state%nbound = 0
    state%bcond = 2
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

    call oh3_init( &
      state%sdid, state%nspec, state%maxfrac, state%nphgram, state%totalp, &
      state%pbuf, state%pbase, state%maxlocalp, state%mycomm, state%nbor, &
      state%pcoord, state%sdoms, state%scoord, state%nbound, state%bcond, &
      state%bounds, state%ftypes, state%cfields, state%ctypes, state%fsizes, &
      stats_value, repiter_value, verbose_value &
    )
    state%initialized = .true.
  end subroutine initialize_ohhelp_runtime_state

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
    do ps = 1, OHHELP_REGION_COUNT
      call particle_range_for_region(ps, pbase, first, last)
      if (last < first) cycle
      do iparticle = first, last
        spec = max(1, min(nspec, pbuf(iparticle)%spec))
        node = pbuf(iparticle)%nid + 1
        if (node < 1 .or. node > nnode) error stop "OhHelp particle nid outside node range"
        totalp(spec, ps) = totalp(spec, ps) + 1
        nphgram(node, spec, ps) = nphgram(node, spec, ps) + 1
      end do
    end do
  end subroutine count_ohhelp_particle_buffer

  subroutine populate_static_sdoms(sdoms, global_shape, nodes)
    integer, intent(out) :: sdoms(:, :, :)
    integer, intent(in) :: global_shape(3)
    integer, intent(in) :: nodes(3)
    integer :: rank
    integer :: coord(3)
    integer :: lower
    integer :: upper
    integer :: axis

    if (size(sdoms, 1) < 2 .or. size(sdoms, 2) < 3 .or. size(sdoms, 3) < product(nodes)) then
      error stop "OhHelp sdoms must have shape (2,3,product(nodes))"
    end if

    sdoms = 0
    do rank = 0, product(nodes) - 1
      coord = rank_to_coord(rank, nodes)
      do axis = 1, 3
        call split_axis_range(global_shape(axis), nodes(axis), coord(axis), lower, upper)
        sdoms(1, axis, rank + 1) = lower - 1
        sdoms(2, axis, rank + 1) = upper
      end do
    end do
  end subroutine populate_static_sdoms

  subroutine particle_range_for_region(ps, pbase, first, last)
    integer, intent(in) :: ps
    integer, intent(in) :: pbase(3)
    integer, intent(out) :: first
    integer, intent(out) :: last

    if (ps == 1) then
      first = 1
      last = pbase(2)
    else if (ps == 2) then
      first = pbase(2) + 1
      last = pbase(3)
    else
      error stop "OhHelp particle region must be 1 or 2"
    end if
  end subroutine particle_range_for_region

  pure function rank_to_coord(rank, nodes) result(coord)
    integer, intent(in) :: rank
    integer, intent(in) :: nodes(3)
    integer :: coord(3)
    integer :: xy

    coord = 0
    coord(1) = mod(rank, nodes(1))
    xy = rank / nodes(1)
    coord(2) = mod(xy, nodes(2))
    coord(3) = xy / nodes(2)
  end function rank_to_coord
end module drift_ohhelp_runtime
