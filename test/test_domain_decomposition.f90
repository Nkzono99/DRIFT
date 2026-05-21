program test_domain_decomposition
  use drift_domain_decomposition, only: initialize_spatial_decomposition, owner_rank_from_cell, split_axis_range, &
                                        t_SpatialDecomposition
  use test_helpers, only: assert_equal_int
  implicit none

  type(t_SpatialDecomposition) :: decomp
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

  print *, "test_domain_decomposition: all tests passed."
end program test_domain_decomposition
