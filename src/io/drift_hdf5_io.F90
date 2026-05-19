module drift_hdf5_io
  use drift_kinds, only: dp
  use drift_simulation_types, only: t_FieldGrid
  implicit none
  private
  public :: hdf5_is_enabled
  public :: read_field_snapshot_hdf5
  public :: read_real64_vector_hdf5
  public :: write_real64_vector_hdf5

contains

  logical function hdf5_is_enabled() result(enabled)
#ifdef DRIFT_ENABLE_HDF5
    enabled = .true.
#else
    enabled = .false.
#endif
  end function hdf5_is_enabled

  subroutine reset_field_grid(field_grid)
    type(t_FieldGrid), intent(inout) :: field_grid

    field_grid%enabled = .false.
    field_grid%shape = [0, 0, 0]
    field_grid%lower = 0.0_dp
    field_grid%spacing = 1.0_dp
    if (allocated(field_grid%electric_x)) deallocate (field_grid%electric_x)
    if (allocated(field_grid%electric_y)) deallocate (field_grid%electric_y)
    if (allocated(field_grid%electric_z)) deallocate (field_grid%electric_z)
  end subroutine reset_field_grid

#ifdef DRIFT_ENABLE_HDF5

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

    call reset_field_grid(field_grid)
    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5fopen_f(trim(path), H5F_ACC_RDONLY_F, file_id, hdferr)
    call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
    call read_real64_1d_dataset(file_id, "/grid/x", x)
    call read_real64_1d_dataset(file_id, "/grid/y", y)
    call read_real64_1d_dataset(file_id, "/grid/z", z)
    call read_real64_3d_dataset(file_id, "/grid/Ex", ex)
    call read_real64_3d_dataset(file_id, "/grid/Ey", ey)
    call read_real64_3d_dataset(file_id, "/grid/Ez", ez)
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")

    call assign_field_grid(x, y, z, ex, ey, ez, field_grid)
  end subroutine read_field_snapshot_hdf5

  subroutine read_real64_vector_hdf5(path, dataset, data)
    use HDF5
    character(len=*), intent(in) :: path
    character(len=*), intent(in) :: dataset
    real(dp), allocatable, intent(out) :: data(:)
    integer(HID_T) :: file_id
    integer :: hdferr

    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5fopen_f(trim(path), H5F_ACC_RDONLY_F, file_id, hdferr)
    call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
    call read_real64_1d_dataset(file_id, trim(dataset), data)
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")
  end subroutine read_real64_vector_hdf5

  subroutine write_real64_vector_hdf5(path, dataset, data)
    use HDF5
    character(len=*), intent(in) :: path
    character(len=*), intent(in) :: dataset
    real(dp), intent(in) :: data(:)
    integer(HID_T) :: file_id
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr

    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr)
    call require_ok(hdferr, "h5fcreate_f("//trim(path)//")")
    dims = [int(size(data), HSIZE_T)]
    call h5screate_simple_f(1, dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f")
    call h5dcreate_f(file_id, trim(dataset), H5T_NATIVE_DOUBLE, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(dataset)//")")
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, data, dims, hdferr)
    call require_ok(hdferr, "h5dwrite_f("//trim(dataset)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")
  end subroutine write_real64_vector_hdf5

  subroutine read_real64_1d_dataset(file_id, dataset, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    real(dp), allocatable, intent(out) :: data(:)
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(1)
    integer(HSIZE_T) :: maxdims(1)
    integer :: hdferr
    integer :: rank

    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    call require_ok(hdferr, "h5dopen_f("//trim(dataset)//")")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    if (rank /= 1) error stop "HDF5 dataset rank mismatch for 1D read"
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
    allocate (data(int(dims(1))))
    call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, data, dims, hdferr)
    call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_real64_1d_dataset

  subroutine read_real64_3d_dataset(file_id, dataset, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    real(dp), allocatable, intent(out) :: data(:, :, :)
    real(dp), allocatable :: raw(:, :, :)
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(3)
    integer(HSIZE_T) :: maxdims(3)
    integer :: hdferr
    integer :: rank
    integer :: i
    integer :: j
    integer :: k

    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    call require_ok(hdferr, "h5dopen_f("//trim(dataset)//")")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    if (rank /= 3) error stop "HDF5 dataset rank mismatch for 3D read"
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
    allocate (raw(int(dims(1)), int(dims(2)), int(dims(3))))
    call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, raw, dims, hdferr)
    call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    allocate (data(int(dims(3)), int(dims(2)), int(dims(1))))
    do k = 1, size(data, 3)
      do j = 1, size(data, 2)
        do i = 1, size(data, 1)
          data(i, j, k) = raw(k, j, i)
        end do
      end do
    end do
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_real64_3d_dataset

  subroutine assign_field_grid(x, y, z, ex, ey, ez, field_grid)
    real(dp), intent(in) :: x(:)
    real(dp), intent(in) :: y(:)
    real(dp), intent(in) :: z(:)
    real(dp), intent(in) :: ex(:, :, :)
    real(dp), intent(in) :: ey(:, :, :)
    real(dp), intent(in) :: ez(:, :, :)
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
    call reset_field_grid(field_grid)
    field_grid%shape = [size(x), size(y), size(z)]
    field_grid%lower = [x(1), y(1), z(1)]
    field_grid%spacing = 1.0_dp
    if (size(x) > 1) field_grid%spacing(1) = x(2) - x(1)
    if (size(y) > 1) field_grid%spacing(2) = y(2) - y(1)
    if (size(z) > 1) field_grid%spacing(3) = z(2) - z(1)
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
    field_grid%enabled = .true.
  end subroutine assign_field_grid

  subroutine require_ok(status, context)
    integer, intent(in) :: status
    character(len=*), intent(in) :: context

    if (status /= 0) then
      write (0, "(A,A)") "HDF5 error: ", trim(context)
      error stop "HDF5 operation failed"
    end if
  end subroutine require_ok

  subroutine require_nonnegative(status, context)
    integer, intent(in) :: status
    character(len=*), intent(in) :: context

    if (status < 0) then
      write (0, "(A,A)") "HDF5 error: ", trim(context)
      error stop "HDF5 operation failed"
    end if
  end subroutine require_nonnegative

#else

  subroutine read_field_snapshot_hdf5(path, field_grid)
    character(len=*), intent(in) :: path
    type(t_FieldGrid), intent(inout) :: field_grid

    call reset_field_grid(field_grid)
  end subroutine read_field_snapshot_hdf5

  subroutine read_real64_vector_hdf5(path, dataset, data)
    character(len=*), intent(in) :: path
    character(len=*), intent(in) :: dataset
    real(dp), allocatable, intent(out) :: data(:)

    error stop "DRIFT was built without HDF5 support"
  end subroutine read_real64_vector_hdf5

  subroutine write_real64_vector_hdf5(path, dataset, data)
    character(len=*), intent(in) :: path
    character(len=*), intent(in) :: dataset
    real(dp), intent(in) :: data(:)

    error stop "DRIFT was built without HDF5 support"
  end subroutine write_real64_vector_hdf5

#endif

end module drift_hdf5_io
