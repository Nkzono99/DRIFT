program test_domain_decomposition
  use drift_domain_decomposition, only: cell_from_linear_index, cell_is_local, initialize_spatial_decomposition, &
                                        initialize_spatial_decomposition_from_bounds, &
                                        global_cell_from_local_index, linear_cell_index, local_cell_count, &
                                        local_linear_cell_index, owner_rank_from_cell, split_axis_range, t_SpatialDecomposition
  use test_helpers, only: assert_equal_int, assert_true
  implicit none

  type(t_SpatialDecomposition) :: decomp
  integer :: cell(3)
  integer :: lower
  integer :: upper

  call split_axis_range(10, 3, 0, lower, upper)
  call assert_equal_int("axis split first lower", lower, 1)
  call assert_equal_int("axis split first upper", upper, 4)
  call split_axis_range(10, 3, 1, lower, upper)
  call assert_equal_int("axis split middle lower", lower, 5)
  call assert_equal_int("axis split middle upper", upper, 7)
  call split_axis_range(10, 3, 2, lower, upper)
  call assert_equal_int("axis split last lower", lower, 8)
  call assert_equal_int("axis split last upper", upper, 10)

  call initialize_spatial_decomposition([10, 8, 6], [2, 2, 1], 2, decomp, ghost_width=1)
  call assert_equal_int("decomp world", decomp%world_size, 4)
  call assert_equal_int("decomp coord x", decomp%coord(1), 0)
  call assert_equal_int("decomp coord y", decomp%coord(2), 1)
  call assert_equal_int("decomp coord z", decomp%coord(3), 0)
  call assert_equal_int("decomp lower x", decomp%lower(1), 1)
  call assert_equal_int("decomp upper x", decomp%upper(1), 5)
  call assert_equal_int("decomp lower y", decomp%lower(2), 5)
  call assert_equal_int("decomp upper y", decomp%upper(2), 8)
  call assert_equal_int("decomp ghost lower y", decomp%ghost_lower(2), 4)
  call assert_equal_int("decomp ghost upper y", decomp%ghost_upper(2), 8)

  call assert_equal_int("owner lower", owner_rank_from_cell([1, 1, 1], [10, 8, 6], [2, 2, 1]), 0)
  call assert_equal_int("owner x upper", owner_rank_from_cell([10, 1, 1], [10, 8, 6], [2, 2, 1]), 1)
  call assert_equal_int("owner y upper", owner_rank_from_cell([1, 8, 1], [10, 8, 6], [2, 2, 1]), 2)
  call assert_equal_int("owner xy upper", owner_rank_from_cell([10, 8, 6], [10, 8, 6], [2, 2, 1]), 3)
  call assert_equal_int("local cell count", local_cell_count(decomp), 120)
  call assert_equal_int("local ghost cell count", local_cell_count(decomp, include_ghost=.true.), 180)
  call assert_true("owned cell is local", cell_is_local([3, 6, 2], decomp))
  call assert_true("ghost cell is not owned", .not. cell_is_local([3, 4, 2], decomp))
  call assert_true("ghost cell is in ghost extent", cell_is_local([3, 4, 2], decomp, include_ghost=.true.))
  call assert_equal_int("linear cell x-fast", linear_cell_index([2, 3, 4], [5, 6, 7]), 102)
  cell = cell_from_linear_index(102, [5, 6, 7])
  call assert_equal_int("linear inverse x", cell(1), 2)
  call assert_equal_int("linear inverse y", cell(2), 3)
  call assert_equal_int("linear inverse z", cell(3), 4)
  call assert_equal_int("local linear x-fast", local_linear_cell_index([2, 6, 2], decomp), 27)
  call assert_equal_int("local linear outside owned", local_linear_cell_index([3, 4, 2], decomp), 0)
  call assert_equal_int("local ghost linear x-fast", local_linear_cell_index([3, 4, 2], decomp, include_ghost=.true.), 33)
  cell = global_cell_from_local_index(27, decomp)
  call assert_equal_int("local inverse x", cell(1), 2)
  call assert_equal_int("local inverse y", cell(2), 6)
  call assert_equal_int("local inverse z", cell(3), 2)
  cell = global_cell_from_local_index(33, decomp, include_ghost=.true.)
  call assert_equal_int("local ghost inverse x", cell(1), 3)
  call assert_equal_int("local ghost inverse y", cell(2), 4)
  call assert_equal_int("local ghost inverse z", cell(3), 2)

  call initialize_spatial_decomposition_from_bounds([10, 8, 6], [2, 2, 1], 3, [6, 5, 1], [10, 8, 6], decomp, ghost_width=2)
  call assert_equal_int("bounds decomp rank", decomp%rank, 3)
  call assert_equal_int("bounds decomp coord x", decomp%coord(1), 1)
  call assert_equal_int("bounds decomp coord y", decomp%coord(2), 1)
  call assert_equal_int("bounds decomp lower x", decomp%lower(1), 6)
  call assert_equal_int("bounds decomp upper z", decomp%upper(3), 6)
  call assert_equal_int("bounds decomp ghost lower x", decomp%ghost_lower(1), 4)
  call assert_equal_int("bounds decomp ghost upper y", decomp%ghost_upper(2), 8)

  print *, "test_domain_decomposition: all tests passed."
end program test_domain_decomposition
