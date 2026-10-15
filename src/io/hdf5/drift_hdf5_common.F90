module drift_hdf5_common
  use drift_kinds, only: dp
  implicit none
  private
  public :: dataset_rank
  public :: link_exists
  public :: read_int32_1d_dataset
  public :: read_int32_2d_dataset
  public :: read_node_size_dataset
  public :: read_node_size_row_block_dataset
  public :: read_node_size_row_blocks_dataset
  public :: read_optional_real64_attribute
  public :: read_optional_string_attribute
  public :: read_real64_1d_dataset
  public :: read_real64_1d_row_block_dataset
  public :: read_real64_1d_row_blocks_dataset
  public :: read_real64_2d_dataset
  public :: read_real64_2d_row_block_dataset
  public :: read_real64_2d_row_blocks_dataset
  public :: read_real64_3d_dataset
  public :: require_nonnegative
  public :: require_ok
  public :: write_int32_1d_dataset
  public :: write_real64_1d_output_dataset
  public :: write_real64_scalar_dataset
  public :: write_string_1d_dataset
  public :: write_string_attribute

contains

  subroutine read_optional_string_attribute(object_id, name, default_value, value)
    use HDF5
    use iso_c_binding, only: c_ptr, c_loc, c_f_pointer, c_char, c_int
    integer(HID_T), intent(in) :: object_id
    character(len=*), intent(in) :: name, default_value
    character(len=*), intent(out) :: value
    integer(HID_T) :: attr_id, type_id
    integer(SIZE_T) :: width
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr, i
    logical :: exists, variable
    type(c_ptr), target :: pointer
    character(kind=c_char), pointer :: chars(:)
    character(len=:), allocatable :: buffer
    interface
      function read_attribute_c(attribute, datatype, address) bind(C, name="H5Aread") result(status)
        import :: HID_T, c_ptr, c_int
        integer(HID_T), value :: attribute, datatype
        type(c_ptr), value :: address
        integer(c_int) :: status
      end function read_attribute_c
      function free_memory_c(address) bind(C, name="H5free_memory") result(status)
        import :: c_ptr, c_int
        type(c_ptr), value :: address
        integer(c_int) :: status
      end function free_memory_c
    end interface

    value = default_value
    call h5aexists_f(object_id, name, exists, hdferr)
    call require_ok(hdferr, "h5aexists_f(string)")
    if (.not. exists) return
    call h5aopen_f(object_id, name, attr_id, hdferr)
    call require_ok(hdferr, "h5aopen_f(string)")
    call h5aget_type_f(attr_id, type_id, hdferr)
    call require_ok(hdferr, "h5aget_type_f(string)")
    call h5tis_variable_str_f(type_id, variable, hdferr)
    call require_ok(hdferr, "h5tis_variable_str_f")
    if (variable) then
      hdferr = read_attribute_c(attr_id, type_id, c_loc(pointer))
      call require_ok(hdferr, "H5Aread(variable string)")
      call c_f_pointer(pointer, chars, [len(value) + 1])
      value = ""
      do i = 1, len(value)
        if (iachar(chars(i)) == 0) exit
        value(i:i) = chars(i)
      end do
      hdferr = free_memory_c(pointer)
      call require_ok(hdferr, "H5free_memory")
    else
      call h5tget_size_f(type_id, width, hdferr)
      call require_ok(hdferr, "h5tget_size_f(string)")
      allocate (character(len=int(width)) :: buffer)
      dims = [1_HSIZE_T]
      call h5aread_f(attr_id, type_id, buffer, dims, hdferr)
      call require_ok(hdferr, "h5aread_f(string)")
      value = buffer
    end if
    call h5tclose_f(type_id, hdferr)
    call require_ok(hdferr, "h5tclose_f(string)")
    call h5aclose_f(attr_id, hdferr)
    call require_ok(hdferr, "h5aclose_f(string)")
  end subroutine read_optional_string_attribute

  subroutine write_string_attribute(object_id, name, value)
    use HDF5
    integer(HID_T), intent(in) :: object_id
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: value
    integer(HID_T) :: type_id
    integer(HID_T) :: space_id
    integer(HID_T) :: attr_id
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr

    dims = [1_HSIZE_T]
    call h5screate_f(H5S_SCALAR_F, space_id, hdferr)
    call require_ok(hdferr, "h5screate_f(attribute)")
    call h5tcopy_f(H5T_FORTRAN_S1, type_id, hdferr)
    call require_ok(hdferr, "h5tcopy_f(attribute)")
    call h5tset_size_f(type_id, int(max(1, len_trim(value)), SIZE_T), hdferr)
    call require_ok(hdferr, "h5tset_size_f(attribute)")
    call h5acreate_f(object_id, trim(name), type_id, space_id, attr_id, hdferr)
    call require_ok(hdferr, "h5acreate_f("//trim(name)//")")
    call h5awrite_f(attr_id, type_id, trim(value), dims, hdferr)
    call require_ok(hdferr, "h5awrite_f("//trim(name)//")")
    call h5aclose_f(attr_id, hdferr)
    call require_ok(hdferr, "h5aclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5tclose_f(type_id, hdferr)
    call require_ok(hdferr, "h5tclose_f")
  end subroutine write_string_attribute

  subroutine write_real64_scalar_dataset(group_id, name, value)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: value
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr

    dims = [1_HSIZE_T]
    call h5screate_f(H5S_SCALAR_F, space_id, hdferr)
    call require_ok(hdferr, "h5screate_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_DOUBLE, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, value, dims, hdferr)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
  end subroutine write_real64_scalar_dataset

  subroutine write_real64_1d_output_dataset(group_id, name, data)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: data(:)
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr

    dims = [int(size(data), HSIZE_T)]
    call h5screate_simple_f(1, dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_DOUBLE, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, data, dims, hdferr)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
  end subroutine write_real64_1d_output_dataset

  subroutine write_int32_1d_dataset(group_id, name, data)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    integer, intent(in) :: data(:)
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr

    dims = [int(size(data), HSIZE_T)]
    call h5screate_simple_f(1, dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_INTEGER, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5dwrite_f(dataset_id, H5T_NATIVE_INTEGER, data, dims, hdferr)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
  end subroutine write_int32_1d_dataset

  subroutine write_string_1d_dataset(group_id, name, data)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: data(:)
    integer(HID_T) :: type_id
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr

    dims = [int(size(data), HSIZE_T)]
    call h5screate_simple_f(1, dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5tcopy_f(H5T_FORTRAN_S1, type_id, hdferr)
    call require_ok(hdferr, "h5tcopy_f("//trim(name)//")")
    call h5tset_size_f(type_id, int(len(data), SIZE_T), hdferr)
    call require_ok(hdferr, "h5tset_size_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), type_id, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5dwrite_f(dataset_id, type_id, data, dims, hdferr)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5tclose_f(type_id, hdferr)
    call require_ok(hdferr, "h5tclose_f")
  end subroutine write_string_1d_dataset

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
    if (dims(1) > 0_HSIZE_T) then
      call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, data, dims, hdferr)
      call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    end if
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
    allocate (data(int(dims(3)), int(dims(2)), int(dims(1))))
    if (all(dims > 0_HSIZE_T)) then
      call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, raw, dims, hdferr)
      call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    end if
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

  subroutine read_real64_2d_dataset(file_id, dataset, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    real(dp), allocatable, intent(out) :: data(:, :)
    real(dp), allocatable :: raw(:, :)
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(2)
    integer(HSIZE_T) :: maxdims(2)
    integer :: hdferr
    integer :: rank
    integer :: i
    integer :: j

    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    call require_ok(hdferr, "h5dopen_f("//trim(dataset)//")")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    if (rank /= 2) error stop "HDF5 dataset rank mismatch for 2D read"
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
    allocate (raw(int(dims(1)), int(dims(2))))
    allocate (data(int(dims(2)), int(dims(1))))
    if (all(dims > 0_HSIZE_T)) then
      call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, raw, dims, hdferr)
      call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    end if
    do j = 1, size(data, 2)
      do i = 1, size(data, 1)
        data(i, j) = raw(j, i)
      end do
    end do
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_real64_2d_dataset

  subroutine read_real64_1d_row_block_dataset(file_id, dataset, first_row, row_count, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    integer, intent(in) :: first_row
    integer, intent(in) :: row_count
    real(dp), allocatable, intent(out) :: data(:)
    integer(HID_T) :: dataset_id
    integer(HID_T) :: file_space_id
    integer(HID_T) :: mem_space_id
    integer(HSIZE_T) :: dims(1)
    integer(HSIZE_T) :: maxdims(1)
    integer(HSIZE_T) :: start(1)
    integer(HSIZE_T) :: count(1)
    integer :: hdferr
    integer :: rank

    if (first_row < 1 .or. row_count < 0) error stop "invalid HDF5 1D row block bounds"
    allocate (data(row_count))
    if (row_count == 0) return
    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    call require_ok(hdferr, "h5dopen_f("//trim(dataset)//")")
    call h5dget_space_f(dataset_id, file_space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(file_space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    if (rank /= 1) error stop "HDF5 dataset rank mismatch for 1D row block read"
    call h5sget_simple_extent_dims_f(file_space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
    if (first_row + row_count - 1 > int(dims(1))) error stop "HDF5 1D row block outside dataset"
    start = [int(first_row - 1, HSIZE_T)]
    count = [int(row_count, HSIZE_T)]
    call h5screate_simple_f(1, count, mem_space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f(mem "//trim(dataset)//")")
    call h5sselect_hyperslab_f(file_space_id, H5S_SELECT_SET_F, start, count, hdferr)
    call require_ok(hdferr, "h5sselect_hyperslab_f("//trim(dataset)//")")
    call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, data, count, hdferr, &
      file_space_id=file_space_id, mem_space_id=mem_space_id)
    call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    call h5sclose_f(mem_space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(mem)")
    call h5sclose_f(file_space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(file)")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_real64_1d_row_block_dataset

  subroutine read_real64_1d_row_blocks_dataset(file_id, dataset, first_row, block_rows, block_count, row_stride, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    integer, intent(in) :: first_row
    integer, intent(in) :: block_rows
    integer, intent(in) :: block_count
    integer, intent(in) :: row_stride
    real(dp), allocatable, intent(out) :: data(:)
    integer(HID_T) :: dataset_id
    integer(HID_T) :: file_space_id
    integer(HID_T) :: mem_space_id
    integer(HSIZE_T) :: dims(1)
    integer(HSIZE_T) :: maxdims(1)
    integer(HSIZE_T) :: start(1)
    integer(HSIZE_T) :: count(1)
    integer(HSIZE_T) :: stride(1)
    integer(HSIZE_T) :: block(1)
    integer(HSIZE_T) :: mem_dims(1)
    integer :: hdferr
    integer :: rank
    integer :: total_rows

    if (first_row < 1 .or. block_rows < 0 .or. block_count < 0 .or. row_stride <= 0) then
      error stop "invalid HDF5 1D row-blocks bounds"
    end if
    if (block_count > 1 .and. row_stride < block_rows) error stop "overlapping HDF5 1D row blocks are not supported"
    total_rows = block_rows * block_count
    allocate (data(total_rows))
    if (total_rows == 0) return
    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    call require_ok(hdferr, "h5dopen_f("//trim(dataset)//")")
    call h5dget_space_f(dataset_id, file_space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(file_space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    if (rank /= 1) error stop "HDF5 dataset rank mismatch for 1D row-blocks read"
    call h5sget_simple_extent_dims_f(file_space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
    if (first_row + (block_count - 1) * row_stride + block_rows - 1 > int(dims(1))) then
      error stop "HDF5 1D row blocks outside dataset"
    end if
    start = [int(first_row - 1, HSIZE_T)]
    count = [int(block_count, HSIZE_T)]
    stride = [int(row_stride, HSIZE_T)]
    block = [int(block_rows, HSIZE_T)]
    mem_dims = [int(total_rows, HSIZE_T)]
    call h5screate_simple_f(1, mem_dims, mem_space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f(mem "//trim(dataset)//")")
    call h5sselect_hyperslab_f(file_space_id, H5S_SELECT_SET_F, start, count, hdferr, stride, block)
    call require_ok(hdferr, "h5sselect_hyperslab_f("//trim(dataset)//")")
    call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, data, mem_dims, hdferr, &
      file_space_id=file_space_id, mem_space_id=mem_space_id)
    call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    call h5sclose_f(mem_space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(mem)")
    call h5sclose_f(file_space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(file)")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_real64_1d_row_blocks_dataset

  subroutine read_real64_2d_row_block_dataset(file_id, dataset, first_row, row_count, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    integer, intent(in) :: first_row
    integer, intent(in) :: row_count
    real(dp), allocatable, intent(out) :: data(:, :)
    real(dp), allocatable :: raw(:, :)
    integer(HID_T) :: dataset_id
    integer(HID_T) :: file_space_id
    integer(HID_T) :: mem_space_id
    integer(HSIZE_T) :: dims(2)
    integer(HSIZE_T) :: maxdims(2)
    integer(HSIZE_T) :: start(2)
    integer(HSIZE_T) :: count(2)
    integer :: hdferr
    integer :: rank
    integer :: i
    integer :: j

    if (first_row < 1 .or. row_count < 0) error stop "invalid HDF5 2D row block bounds"
    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    call require_ok(hdferr, "h5dopen_f("//trim(dataset)//")")
    call h5dget_space_f(dataset_id, file_space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(file_space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    if (rank /= 2) error stop "HDF5 dataset rank mismatch for 2D row block read"
    call h5sget_simple_extent_dims_f(file_space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
    if (first_row + row_count - 1 > int(dims(2))) error stop "HDF5 2D row block outside dataset"
    allocate (raw(int(dims(1)), row_count))
    allocate (data(row_count, int(dims(1))))
    if (row_count == 0) then
      call h5sclose_f(file_space_id, hdferr)
      call require_ok(hdferr, "h5sclose_f(file)")
      call h5dclose_f(dataset_id, hdferr)
      call require_ok(hdferr, "h5dclose_f")
      return
    end if
    start = [0_HSIZE_T, int(first_row - 1, HSIZE_T)]
    count = [dims(1), int(row_count, HSIZE_T)]
    call h5screate_simple_f(2, count, mem_space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f(mem "//trim(dataset)//")")
    call h5sselect_hyperslab_f(file_space_id, H5S_SELECT_SET_F, start, count, hdferr)
    call require_ok(hdferr, "h5sselect_hyperslab_f("//trim(dataset)//")")
    call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, raw, count, hdferr, &
      file_space_id=file_space_id, mem_space_id=mem_space_id)
    call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    do j = 1, size(data, 2)
      do i = 1, size(data, 1)
        data(i, j) = raw(j, i)
      end do
    end do
    call h5sclose_f(mem_space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(mem)")
    call h5sclose_f(file_space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(file)")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_real64_2d_row_block_dataset

  subroutine read_real64_2d_row_blocks_dataset(file_id, dataset, first_row, block_rows, block_count, row_stride, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    integer, intent(in) :: first_row
    integer, intent(in) :: block_rows
    integer, intent(in) :: block_count
    integer, intent(in) :: row_stride
    real(dp), allocatable, intent(out) :: data(:, :)
    real(dp), allocatable :: raw(:, :)
    integer(HID_T) :: dataset_id
    integer(HID_T) :: file_space_id
    integer(HID_T) :: mem_space_id
    integer(HSIZE_T) :: dims(2)
    integer(HSIZE_T) :: maxdims(2)
    integer(HSIZE_T) :: start(2)
    integer(HSIZE_T) :: count(2)
    integer(HSIZE_T) :: stride(2)
    integer(HSIZE_T) :: block(2)
    integer(HSIZE_T) :: mem_dims(2)
    integer :: hdferr
    integer :: rank
    integer :: i
    integer :: j
    integer :: total_rows

    if (first_row < 1 .or. block_rows < 0 .or. block_count < 0 .or. row_stride <= 0) then
      error stop "invalid HDF5 2D row-blocks bounds"
    end if
    if (block_count > 1 .and. row_stride < block_rows) error stop "overlapping HDF5 2D row blocks are not supported"
    total_rows = block_rows * block_count
    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    call require_ok(hdferr, "h5dopen_f("//trim(dataset)//")")
    call h5dget_space_f(dataset_id, file_space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(file_space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    if (rank /= 2) error stop "HDF5 dataset rank mismatch for 2D row-blocks read"
    call h5sget_simple_extent_dims_f(file_space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
    allocate (raw(int(dims(1)), total_rows))
    allocate (data(total_rows, int(dims(1))))
    if (total_rows == 0) then
      call h5sclose_f(file_space_id, hdferr)
      call require_ok(hdferr, "h5sclose_f(file)")
      call h5dclose_f(dataset_id, hdferr)
      call require_ok(hdferr, "h5dclose_f")
      return
    end if
    if (first_row + (block_count - 1) * row_stride + block_rows - 1 > int(dims(2))) then
      error stop "HDF5 2D row blocks outside dataset"
    end if
    start = [0_HSIZE_T, int(first_row - 1, HSIZE_T)]
    count = [dims(1), int(block_count, HSIZE_T)]
    stride = [1_HSIZE_T, int(row_stride, HSIZE_T)]
    block = [1_HSIZE_T, int(block_rows, HSIZE_T)]
    mem_dims = [dims(1), int(total_rows, HSIZE_T)]
    call h5screate_simple_f(2, mem_dims, mem_space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f(mem "//trim(dataset)//")")
    call h5sselect_hyperslab_f(file_space_id, H5S_SELECT_SET_F, start, count, hdferr, stride, block)
    call require_ok(hdferr, "h5sselect_hyperslab_f("//trim(dataset)//")")
    call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, raw, mem_dims, hdferr, &
      file_space_id=file_space_id, mem_space_id=mem_space_id)
    call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    do j = 1, size(data, 2)
      do i = 1, size(data, 1)
        data(i, j) = raw(j, i)
      end do
    end do
    call h5sclose_f(mem_space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(mem)")
    call h5sclose_f(file_space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(file)")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_real64_2d_row_blocks_dataset

  subroutine read_int32_1d_dataset(file_id, dataset, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    integer, allocatable, intent(out) :: data(:)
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
    if (rank /= 1) error stop "HDF5 dataset rank mismatch for 1D integer read"
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
    allocate (data(int(dims(1))))
    if (dims(1) > 0_HSIZE_T) then
      call h5dread_f(dataset_id, H5T_NATIVE_INTEGER, data, dims, hdferr)
      call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    end if
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_int32_1d_dataset

  subroutine read_int32_2d_dataset(file_id, dataset, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    integer, allocatable, intent(out) :: data(:, :)
    integer, allocatable :: raw(:, :)
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(2)
    integer(HSIZE_T) :: maxdims(2)
    integer :: hdferr
    integer :: rank
    integer :: i
    integer :: j

    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    call require_ok(hdferr, "h5dopen_f("//trim(dataset)//")")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    if (rank /= 2) error stop "HDF5 dataset rank mismatch for 2D integer read"
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
    allocate (raw(int(dims(1)), int(dims(2))))
    allocate (data(int(dims(2)), int(dims(1))))
    if (all(dims > 0_HSIZE_T)) then
      call h5dread_f(dataset_id, H5T_NATIVE_INTEGER, raw, dims, hdferr)
      call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    end if
    do j = 1, size(data, 2)
      do i = 1, size(data, 1)
        data(i, j) = raw(j, i)
      end do
    end do
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_int32_2d_dataset

  subroutine read_node_size_dataset(file_id, dataset, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    real(dp), allocatable, intent(out) :: data(:, :)
    real(dp), allocatable :: vector(:)

    if (dataset_rank(file_id, dataset) == 1) then
      call read_real64_1d_dataset(file_id, dataset, vector)
      allocate (data(size(vector), 1))
      data(:, 1) = vector
    else
      call read_real64_2d_dataset(file_id, dataset, data)
    end if
  end subroutine read_node_size_dataset

  subroutine read_node_size_row_block_dataset(file_id, dataset, first_row, row_count, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    integer, intent(in) :: first_row
    integer, intent(in) :: row_count
    real(dp), allocatable, intent(out) :: data(:, :)
    real(dp), allocatable :: vector(:)

    if (dataset_rank(file_id, dataset) == 1) then
      call read_real64_1d_row_block_dataset(file_id, dataset, first_row, row_count, vector)
      allocate (data(size(vector), 1))
      data(:, 1) = vector
    else
      call read_real64_2d_row_block_dataset(file_id, dataset, first_row, row_count, data)
    end if
  end subroutine read_node_size_row_block_dataset

  subroutine read_node_size_row_blocks_dataset(file_id, dataset, first_row, block_rows, block_count, row_stride, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    integer, intent(in) :: first_row
    integer, intent(in) :: block_rows
    integer, intent(in) :: block_count
    integer, intent(in) :: row_stride
    real(dp), allocatable, intent(out) :: data(:, :)
    real(dp), allocatable :: vector(:)

    if (dataset_rank(file_id, dataset) == 1) then
      call read_real64_1d_row_blocks_dataset(file_id, dataset, first_row, block_rows, block_count, row_stride, vector)
      allocate (data(size(vector), 1))
      data(:, 1) = vector
    else
      call read_real64_2d_row_blocks_dataset(file_id, dataset, first_row, block_rows, block_count, row_stride, data)
    end if
  end subroutine read_node_size_row_blocks_dataset

  subroutine read_optional_real64_attribute(object_id, name, default_value, value)
    use HDF5
    integer(HID_T), intent(in) :: object_id
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: default_value(:)
    real(dp), intent(out) :: value(:)
    integer(HID_T) :: attr_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(1)
    integer(HSIZE_T) :: maxdims(1)
    integer :: hdferr
    integer :: rank
    logical :: exists

    if (size(value) /= size(default_value)) error stop "HDF5 attribute default size mismatch"
    value = default_value
    call h5aexists_f(object_id, trim(name), exists, hdferr)
    call require_ok(hdferr, "h5aexists_f("//trim(name)//")")
    if (.not. exists) return

    call h5aopen_f(object_id, trim(name), attr_id, hdferr)
    call require_ok(hdferr, "h5aopen_f("//trim(name)//")")
    call h5aget_space_f(attr_id, space_id, hdferr)
    call require_ok(hdferr, "h5aget_space_f("//trim(name)//")")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(name)//")")
    if (rank /= 1) error stop "HDF5 attribute rank mismatch"
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(name)//")")
    if (int(dims(1)) /= size(value)) error stop "HDF5 attribute length mismatch"
    call h5aread_f(attr_id, H5T_NATIVE_DOUBLE, value, dims, hdferr)
    call require_ok(hdferr, "h5aread_f("//trim(name)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(attribute)")
    call h5aclose_f(attr_id, hdferr)
    call require_ok(hdferr, "h5aclose_f")
  end subroutine read_optional_real64_attribute

  integer function dataset_rank(file_id, dataset) result(rank)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer :: hdferr

    rank = -1
    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    if (hdferr /= 0) return
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end function dataset_rank

  logical function link_exists(file_id, link_name) result(exists)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: link_name
    integer :: hdferr

    call h5eset_auto_f(0, hdferr)
    call h5lexists_f(file_id, trim(link_name), exists, hdferr)
    call h5eset_auto_f(1, hdferr)
    if (hdferr /= 0) exists = .false.
  end function link_exists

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

end module drift_hdf5_common
