module drift_domain_decomposition
  implicit none
  private

  public :: t_SpatialDecomposition
  public :: cell_from_linear_index
  public :: cell_is_local
  public :: initialize_spatial_decomposition
  public :: initialize_spatial_decomposition_from_bounds
  public :: global_cell_from_local_index
  public :: local_linear_cell_index
  public :: linear_cell_index
  public :: local_cell_count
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

  subroutine initialize_spatial_decomposition_from_bounds(global_shape, nodes, rank, lower, upper, decomp, ghost_width)
    integer, intent(in) :: global_shape(3)
    integer, intent(in) :: nodes(3)
    integer, intent(in) :: rank
    integer, intent(in) :: lower(3)
    integer, intent(in) :: upper(3)
    type(t_SpatialDecomposition), intent(out) :: decomp
    integer, intent(in), optional :: ghost_width
    integer :: width

    if (any(global_shape <= 0)) error stop "spatial decomposition global_shape entries must be positive"
    if (any(nodes <= 0)) error stop "spatial decomposition nodes entries must be positive"
    if (rank < 0 .or. rank >= product(nodes)) error stop "spatial decomposition rank outside node product"
    if (any(lower < 1) .or. any(upper < lower) .or. any(upper > global_shape)) then
      error stop "spatial decomposition bounds outside global shape"
    end if
    width = 1
    if (present(ghost_width)) width = max(0, ghost_width)

    decomp%rank = rank
    decomp%world_size = product(nodes)
    decomp%nodes = nodes
    decomp%global_shape = global_shape
    decomp%coord = rank_to_coord(rank, nodes)
    decomp%lower = lower
    decomp%upper = upper
    decomp%ghost_lower = max(1, lower - width)
    decomp%ghost_upper = min(global_shape, upper + width)
  end subroutine initialize_spatial_decomposition_from_bounds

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

  pure integer function linear_cell_index(cell, global_shape) result(index)
    integer, intent(in) :: cell(3)
    integer, intent(in) :: global_shape(3)

    if (any(global_shape <= 0) .or. any(cell < 1) .or. any(cell > global_shape)) then
      index = 0
      return
    end if
    index = cell(1) + (cell(2) - 1) * global_shape(1) + &
      (cell(3) - 1) * global_shape(1) * global_shape(2)
  end function linear_cell_index

  pure function cell_from_linear_index(index, global_shape) result(cell)
    integer, intent(in) :: index
    integer, intent(in) :: global_shape(3)
    integer :: cell(3)
    integer :: zero_based
    integer :: plane

    cell = 0
    if (any(global_shape <= 0) .or. index < 1 .or. index > product(global_shape)) return
    zero_based = index - 1
    plane = global_shape(1) * global_shape(2)
    cell(3) = zero_based / plane + 1
    zero_based = mod(zero_based, plane)
    cell(2) = zero_based / global_shape(1) + 1
    cell(1) = mod(zero_based, global_shape(1)) + 1
  end function cell_from_linear_index

  pure logical function cell_is_local(cell, decomp, include_ghost) result(is_local)
    integer, intent(in) :: cell(3)
    type(t_SpatialDecomposition), intent(in) :: decomp
    logical, intent(in), optional :: include_ghost
    logical :: with_ghost

    with_ghost = .false.
    if (present(include_ghost)) with_ghost = include_ghost
    if (with_ghost) then
      is_local = all(cell >= decomp%ghost_lower) .and. all(cell <= decomp%ghost_upper)
    else
      is_local = all(cell >= decomp%lower) .and. all(cell <= decomp%upper)
    end if
  end function cell_is_local

  pure integer function local_cell_count(decomp, include_ghost) result(count)
    type(t_SpatialDecomposition), intent(in) :: decomp
    logical, intent(in), optional :: include_ghost
    integer :: extent(3)
    logical :: with_ghost

    with_ghost = .false.
    if (present(include_ghost)) with_ghost = include_ghost
    if (with_ghost) then
      extent = max(0, decomp%ghost_upper - decomp%ghost_lower + 1)
    else
      extent = max(0, decomp%upper - decomp%lower + 1)
    end if
    count = product(extent)
  end function local_cell_count

  pure integer function local_linear_cell_index(cell, decomp, include_ghost) result(index)
    integer, intent(in) :: cell(3)
    type(t_SpatialDecomposition), intent(in) :: decomp
    logical, intent(in), optional :: include_ghost
    integer :: lower(3)
    integer :: upper(3)
    integer :: extent(3)
    logical :: with_ghost

    with_ghost = .false.
    if (present(include_ghost)) with_ghost = include_ghost
    if (with_ghost) then
      lower = decomp%ghost_lower
      upper = decomp%ghost_upper
    else
      lower = decomp%lower
      upper = decomp%upper
    end if
    if (any(cell < lower) .or. any(cell > upper)) then
      index = 0
      return
    end if
    extent = max(0, upper - lower + 1)
    if (any(extent <= 0)) then
      index = 0
      return
    end if
    index = (cell(1) - lower(1) + 1) + (cell(2) - lower(2)) * extent(1) + &
      (cell(3) - lower(3)) * extent(1) * extent(2)
  end function local_linear_cell_index

  pure function global_cell_from_local_index(index, decomp, include_ghost) result(cell)
    integer, intent(in) :: index
    type(t_SpatialDecomposition), intent(in) :: decomp
    logical, intent(in), optional :: include_ghost
    integer :: cell(3)
    integer :: lower(3)
    integer :: upper(3)
    integer :: extent(3)
    integer :: zero_based
    integer :: plane
    logical :: with_ghost

    cell = 0
    with_ghost = .false.
    if (present(include_ghost)) with_ghost = include_ghost
    if (with_ghost) then
      lower = decomp%ghost_lower
      upper = decomp%ghost_upper
    else
      lower = decomp%lower
      upper = decomp%upper
    end if
    extent = max(0, upper - lower + 1)
    if (any(extent <= 0) .or. index < 1 .or. index > product(extent)) return
    zero_based = index - 1
    plane = extent(1) * extent(2)
    cell(3) = lower(3) + zero_based / plane
    zero_based = mod(zero_based, plane)
    cell(2) = lower(2) + zero_based / extent(1)
    cell(1) = lower(1) + mod(zero_based, extent(1))
  end function global_cell_from_local_index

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
