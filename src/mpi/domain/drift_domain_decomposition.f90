module drift_domain_decomposition
  implicit none
  private

  public :: t_SpatialDecomposition
  public :: initialize_spatial_decomposition
  public :: owner_rank_from_cell
  public :: split_axis_range

  type :: t_SpatialDecomposition
    integer :: rank = 0
    integer :: world_size = 1
    integer :: nodes(3) = [1, 1, 1]
    integer :: coord(3) = [0, 0, 0]
    integer :: global_shape(3) = [1, 1, 1]
    integer :: lower(3) = [1, 1, 1]
    integer :: upper(3) = [1, 1, 1]
    integer :: ghost_lower(3) = [1, 1, 1]
    integer :: ghost_upper(3) = [1, 1, 1]
  end type t_SpatialDecomposition

contains

  subroutine initialize_spatial_decomposition(global_shape, nodes, rank, decomp, ghost_width)
    integer, intent(in) :: global_shape(3)
    integer, intent(in) :: nodes(3)
    integer, intent(in) :: rank
    type(t_SpatialDecomposition), intent(out) :: decomp
    integer, intent(in), optional :: ghost_width
    integer :: width
    integer :: axis

    if (any(global_shape <= 0)) error stop "spatial decomposition global_shape entries must be positive"
    if (any(nodes <= 0)) error stop "spatial decomposition nodes entries must be positive"
    decomp%world_size = product(nodes)
    if (rank < 0 .or. rank >= decomp%world_size) error stop "spatial decomposition rank outside node product"
    width = 1
    if (present(ghost_width)) width = max(0, ghost_width)

    decomp%rank = rank
    decomp%nodes = nodes
    decomp%global_shape = global_shape
    decomp%coord = rank_to_coord(rank, nodes)
    do axis = 1, 3
      call split_axis_range(global_shape(axis), nodes(axis), decomp%coord(axis), decomp%lower(axis), decomp%upper(axis))
      decomp%ghost_lower(axis) = max(1, decomp%lower(axis) - width)
      decomp%ghost_upper(axis) = min(global_shape(axis), decomp%upper(axis) + width)
    end do
  end subroutine initialize_spatial_decomposition

  subroutine split_axis_range(count, parts, coord, lower, upper)
    integer, intent(in) :: count
    integer, intent(in) :: parts
    integer, intent(in) :: coord
    integer, intent(out) :: lower
    integer, intent(out) :: upper
    integer :: base
    integer :: extra
    integer :: local_count

    if (count <= 0) error stop "split_axis_range count must be positive"
    if (parts <= 0) error stop "split_axis_range parts must be positive"
    if (coord < 0 .or. coord >= parts) error stop "split_axis_range coord outside parts"
    base = count / parts
    extra = mod(count, parts)
    local_count = base
    if (coord < extra) local_count = local_count + 1
    lower = coord * base + min(coord, extra) + 1
    upper = lower + local_count - 1
    if (local_count <= 0) then
      lower = 1
      upper = 0
    end if
  end subroutine split_axis_range

  integer function owner_rank_from_cell(cell, global_shape, nodes) result(owner)
    integer, intent(in) :: cell(3)
    integer, intent(in) :: global_shape(3)
    integer, intent(in) :: nodes(3)
    integer :: coord(3)
    integer :: axis

    if (any(cell < 1) .or. any(cell > global_shape)) error stop "owner cell outside global shape"
    if (any(nodes <= 0)) error stop "owner nodes entries must be positive"
    do axis = 1, 3
      coord(axis) = owner_axis_coord(cell(axis), global_shape(axis), nodes(axis))
    end do
    owner = coord(1) + coord(2) * nodes(1) + coord(3) * nodes(1) * nodes(2)
  end function owner_rank_from_cell

  integer function owner_axis_coord(index, count, parts) result(coord)
    integer, intent(in) :: index
    integer, intent(in) :: count
    integer, intent(in) :: parts
    integer :: lower
    integer :: upper

    do coord = 0, parts - 1
      call split_axis_range(count, parts, coord, lower, upper)
      if (index >= lower .and. index <= upper) return
    end do
    error stop "failed to map cell index to spatial owner"
  end function owner_axis_coord

  pure function rank_to_coord(rank, nodes) result(coord)
    integer, intent(in) :: rank
    integer, intent(in) :: nodes(3)
    integer :: coord(3)

    coord(1) = mod(rank, nodes(1))
    coord(2) = mod(rank / nodes(1), nodes(2))
    coord(3) = rank / (nodes(1) * nodes(2))
  end function rank_to_coord
end module drift_domain_decomposition
