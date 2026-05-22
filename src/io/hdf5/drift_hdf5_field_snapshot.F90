module drift_hdf5_field_snapshot
  use drift_domain_decomposition, only: t_SpatialDecomposition
  use drift_hdf5_common, only: read_optional_real64_attribute, read_real64_1d_dataset, read_real64_3d_dataset, &
    require_nonnegative, require_ok
  use drift_kinds, only: dp
  use drift_simulation_types, only: t_FieldGrid
  implicit none
  private

  public :: read_field_snapshot_hdf5
  public :: read_field_snapshot_hdf5_spatial
  public :: read_field_snapshot_metadata_hdf5

contains

  subroutine reset_field_grid(field_grid)
    type(t_FieldGrid), intent(inout) :: field_grid

    field_grid%enabled = .false.
    field_grid%shape = [0, 0, 0]
    field_grid%lower = 0.0_dp
    field_grid%spacing = 1.0_dp
    field_grid%electric_x_offset = 0.0_dp
    field_grid%electric_y_offset = 0.0_dp
    field_grid%electric_z_offset = 0.0_dp
    field_grid%ohhelp_layout = .false.
    field_grid%ohhelp_lower = [0, 0, 0]
    field_grid%ohhelp_upper = [-1, -1, -1]
    if (allocated(field_grid%electric_x)) deallocate (field_grid%electric_x)
    if (allocated(field_grid%electric_y)) deallocate (field_grid%electric_y)
    if (allocated(field_grid%electric_z)) deallocate (field_grid%electric_z)
    if (allocated(field_grid%electric_ohhelp)) deallocate (field_grid%electric_ohhelp)
  end subroutine reset_field_grid

  subroutine read_field_snapshot_hdf5(path, field_grid)
    use HDF5
    character(len=*), intent(in) :: path
    type(t_FieldGrid), intent(inout) :: field_grid
    integer(HID_T) :: file_id
    integer :: hdferr
    real(dp), allocatable :: x(:)
    real(dp), allocatable :: y(:)
    real(dp), allocatable :: z(:)
    real(dp), allocatable :: ex(:, :, :)
    real(dp), allocatable :: ey(:, :, :)
    real(dp), allocatable :: ez(:, :, :)
    real(dp) :: ex_offset(3)
    real(dp) :: ey_offset(3)
    real(dp) :: ez_offset(3)

    call reset_field_grid(field_grid)
    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5fopen_f(trim(path), H5F_ACC_RDONLY_F, file_id, hdferr)
    call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
    call read_field_grid_axes_and_offsets(file_id, x, y, z, ex_offset, ey_offset, ez_offset)
    call read_real64_3d_dataset(file_id, "/grid/Ex", ex)
    call read_real64_3d_dataset(file_id, "/grid/Ey", ey)
    call read_real64_3d_dataset(file_id, "/grid/Ez", ez)
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")

    call assign_field_grid(x, y, z, ex, ey, ez, ex_offset, ey_offset, ez_offset, field_grid)
  end subroutine read_field_snapshot_hdf5

  subroutine read_field_snapshot_metadata_hdf5(path, field_grid)
    use HDF5
    character(len=*), intent(in) :: path
    type(t_FieldGrid), intent(inout) :: field_grid
    integer(HID_T) :: file_id
    integer :: hdferr
    real(dp), allocatable :: x(:)
    real(dp), allocatable :: y(:)
    real(dp), allocatable :: z(:)
    real(dp) :: ex_offset(3)
    real(dp) :: ey_offset(3)
    real(dp) :: ez_offset(3)

    call reset_field_grid(field_grid)
    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5fopen_f(trim(path), H5F_ACC_RDONLY_F, file_id, hdferr)
    call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
    call read_field_grid_axes_and_offsets(file_id, x, y, z, ex_offset, ey_offset, ez_offset)
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")

    call assign_field_grid_metadata(x, y, z, ex_offset, ey_offset, ez_offset, field_grid)
  end subroutine read_field_snapshot_metadata_hdf5

  subroutine read_field_snapshot_hdf5_spatial(path, decomp, field_grid, include_ghost)
    use HDF5
    character(len=*), intent(in) :: path
    type(t_SpatialDecomposition), intent(in) :: decomp
    type(t_FieldGrid), intent(inout) :: field_grid
    logical, intent(in), optional :: include_ghost
    integer(HID_T) :: file_id
    integer :: hdferr
    real(dp), allocatable :: x(:)
    real(dp), allocatable :: y(:)
    real(dp), allocatable :: z(:)
    real(dp), allocatable :: ex(:, :, :)
    real(dp), allocatable :: ey(:, :, :)
    real(dp), allocatable :: ez(:, :, :)
    real(dp) :: ex_offset(3)
    real(dp) :: ey_offset(3)
    real(dp) :: ez_offset(3)
    integer :: lower(3)
    integer :: upper(3)
    integer :: extent(3)
    logical :: with_ghost

    call reset_field_grid(field_grid)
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
    if (any(extent <= 0)) return

    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5fopen_f(trim(path), H5F_ACC_RDONLY_F, file_id, hdferr)
    call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
    call read_field_grid_axes_and_offsets(file_id, x, y, z, ex_offset, ey_offset, ez_offset)
    if (any(decomp%global_shape /= [size(x), size(y), size(z)])) then
      error stop "field_snapshot axes do not match spatial decomposition"
    end if
    call read_real64_3d_hyperslab_dataset(file_id, "/grid/Ex", lower, extent, ex)
    call read_real64_3d_hyperslab_dataset(file_id, "/grid/Ey", lower, extent, ey)
    call read_real64_3d_hyperslab_dataset(file_id, "/grid/Ez", lower, extent, ez)
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")

    call assign_field_grid( &
      x(lower(1):upper(1)), y(lower(2):upper(2)), z(lower(3):upper(3)), &
      ex, ey, ez, ex_offset, ey_offset, ez_offset, field_grid &
    )
  end subroutine read_field_snapshot_hdf5_spatial

  subroutine read_field_grid_axes_and_offsets(file_id, x, y, z, ex_offset, ey_offset, ez_offset)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    real(dp), allocatable, intent(out) :: x(:)
    real(dp), allocatable, intent(out) :: y(:)
    real(dp), allocatable, intent(out) :: z(:)
    real(dp), intent(out) :: ex_offset(3)
    real(dp), intent(out) :: ey_offset(3)
    real(dp), intent(out) :: ez_offset(3)
    integer(HID_T) :: grid_id
    integer :: hdferr

    call read_real64_1d_dataset(file_id, "/grid/x", x)
    call read_real64_1d_dataset(file_id, "/grid/y", y)
    call read_real64_1d_dataset(file_id, "/grid/z", z)
    call h5gopen_f(file_id, "/grid", grid_id, hdferr)
    call require_ok(hdferr, "h5gopen_f(/grid)")
    call read_optional_real64_attribute(grid_id, "Ex_offset", [0.0_dp, 0.0_dp, 0.0_dp], ex_offset)
    call read_optional_real64_attribute(grid_id, "Ey_offset", [0.0_dp, 0.0_dp, 0.0_dp], ey_offset)
    call read_optional_real64_attribute(grid_id, "Ez_offset", [0.0_dp, 0.0_dp, 0.0_dp], ez_offset)
    call h5gclose_f(grid_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/grid)")
  end subroutine read_field_grid_axes_and_offsets

  subroutine read_real64_3d_hyperslab_dataset(file_id, dataset, lower, extent, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    integer, intent(in) :: lower(3)
    integer, intent(in) :: extent(3)
    real(dp), allocatable, intent(out) :: data(:, :, :)
    real(dp), allocatable :: raw(:, :, :)
    integer(HID_T) :: dataset_id
    integer(HID_T) :: file_space_id
    integer(HID_T) :: mem_space_id
    integer(HSIZE_T) :: dims(3)
    integer(HSIZE_T) :: maxdims(3)
    integer(HSIZE_T) :: start(3)
    integer(HSIZE_T) :: count(3)
    integer :: hdferr
    integer :: rank
    integer :: i
    integer :: j
    integer :: k

    if (any(lower < 1) .or. any(extent <= 0)) error stop "invalid HDF5 field hyperslab bounds"
    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    call require_ok(hdferr, "h5dopen_f("//trim(dataset)//")")
    call h5dget_space_f(dataset_id, file_space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(file_space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    if (rank /= 3) error stop "HDF5 dataset rank mismatch for 3D hyperslab read"
    call h5sget_simple_extent_dims_f(file_space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
    if (lower(3) + extent(3) - 1 > int(dims(1)) .or. &
        lower(2) + extent(2) - 1 > int(dims(2)) .or. &
        lower(1) + extent(1) - 1 > int(dims(3))) then
      error stop "HDF5 field hyperslab outside dataset"
    end if

    start = [int(lower(3) - 1, HSIZE_T), int(lower(2) - 1, HSIZE_T), int(lower(1) - 1, HSIZE_T)]
    count = [int(extent(3), HSIZE_T), int(extent(2), HSIZE_T), int(extent(1), HSIZE_T)]
    allocate (raw(extent(3), extent(2), extent(1)))
    allocate (data(extent(1), extent(2), extent(3)))
    call h5screate_simple_f(3, count, mem_space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f(mem "//trim(dataset)//")")
    call h5sselect_hyperslab_f(file_space_id, H5S_SELECT_SET_F, start, count, hdferr)
    call require_ok(hdferr, "h5sselect_hyperslab_f("//trim(dataset)//")")
    call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, raw, count, hdferr, &
      file_space_id=file_space_id, mem_space_id=mem_space_id)
    call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    do k = 1, size(data, 3)
      do j = 1, size(data, 2)
        do i = 1, size(data, 1)
          data(i, j, k) = raw(k, j, i)
        end do
      end do
    end do
    call h5sclose_f(mem_space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(mem)")
    call h5sclose_f(file_space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(file)")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_real64_3d_hyperslab_dataset

  subroutine assign_field_grid_metadata(x, y, z, ex_offset, ey_offset, ez_offset, field_grid)
    real(dp), intent(in) :: x(:)
    real(dp), intent(in) :: y(:)
    real(dp), intent(in) :: z(:)
    real(dp), intent(in) :: ex_offset(3)
    real(dp), intent(in) :: ey_offset(3)
    real(dp), intent(in) :: ez_offset(3)
    type(t_FieldGrid), intent(inout) :: field_grid

    if (size(x) < 1 .or. size(y) < 1 .or. size(z) < 1) then
      error stop "field_snapshot axes must be non-empty"
    end if
    call reset_field_grid(field_grid)
    field_grid%shape = [size(x), size(y), size(z)]
    field_grid%lower = [x(1), y(1), z(1)]
    field_grid%spacing = 1.0_dp
    if (size(x) > 1) field_grid%spacing(1) = x(2) - x(1)
    if (size(y) > 1) field_grid%spacing(2) = y(2) - y(1)
    if (size(z) > 1) field_grid%spacing(3) = z(2) - z(1)
    field_grid%electric_x_offset = ex_offset
    field_grid%electric_y_offset = ey_offset
    field_grid%electric_z_offset = ez_offset
    field_grid%enabled = .true.
  end subroutine assign_field_grid_metadata

  subroutine assign_field_grid(x, y, z, ex, ey, ez, ex_offset, ey_offset, ez_offset, field_grid)
    real(dp), intent(in) :: x(:)
    real(dp), intent(in) :: y(:)
    real(dp), intent(in) :: z(:)
    real(dp), intent(in) :: ex(:, :, :)
    real(dp), intent(in) :: ey(:, :, :)
    real(dp), intent(in) :: ez(:, :, :)
    real(dp), intent(in) :: ex_offset(3)
    real(dp), intent(in) :: ey_offset(3)
    real(dp), intent(in) :: ez_offset(3)
    type(t_FieldGrid), intent(inout) :: field_grid
    integer :: i
    integer :: j
    integer :: k
    integer :: cell

    if (size(ex, 1) /= size(x) .or. size(ex, 2) /= size(y) .or. size(ex, 3) /= size(z)) then
      error stop "field_snapshot Ex shape does not match grid axes"
    end if
    if (any(shape(ey) /= shape(ex)) .or. any(shape(ez) /= shape(ex))) then
      error stop "field_snapshot E component shapes differ"
    end if
    call assign_field_grid_metadata(x, y, z, ex_offset, ey_offset, ez_offset, field_grid)
    allocate ( &
      field_grid%electric_x(product(field_grid%shape)), &
      field_grid%electric_y(product(field_grid%shape)), &
      field_grid%electric_z(product(field_grid%shape)) &
    )
    do k = 1, field_grid%shape(3)
      do j = 1, field_grid%shape(2)
        do i = 1, field_grid%shape(1)
          cell = i + (j - 1) * field_grid%shape(1) + (k - 1) * field_grid%shape(1) * field_grid%shape(2)
          field_grid%electric_x(cell) = ex(i, j, k)
          field_grid%electric_y(cell) = ey(i, j, k)
          field_grid%electric_z(cell) = ez(i, j, k)
        end do
      end do
    end do
  end subroutine assign_field_grid

end module drift_hdf5_field_snapshot
