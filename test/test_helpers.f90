module test_helpers
  use drift_kinds, only: dp
  implicit none
  private

  public :: assert_close
  public :: assert_close_vec
  public :: assert_equal_int
  public :: assert_true
  public :: ensure_directory
  public :: require_hdf5_ok
  public :: write_field_snapshot_file
  public :: write_minimal_charging_lut
  public :: write_minimal_field_snapshot
  public :: write_minimal_release_kernel

contains

  subroutine assert_close(label, actual, expected, tolerance)
    character(len=*), intent(in) :: label
    real(dp), intent(in) :: actual
    real(dp), intent(in) :: expected
    real(dp), intent(in), optional :: tolerance
    real(dp) :: tol

    tol = 1.0e-12_dp
    if (present(tolerance)) tol = tolerance

    if (abs(actual - expected) > tol) then
      print *, "assert_close failed: ", trim(label)
      print *, "  actual:   ", actual
      print *, "  expected: ", expected
      print *, "  tolerance:", tol
      error stop 1
    end if
  end subroutine assert_close

  subroutine assert_close_vec(label, actual, expected, tolerance)
    character(len=*), intent(in) :: label
    real(dp), intent(in) :: actual(:)
    real(dp), intent(in) :: expected(:)
    real(dp), intent(in), optional :: tolerance
    real(dp) :: tol

    tol = 1.0e-12_dp
    if (present(tolerance)) tol = tolerance

    if (size(actual) /= size(expected)) then
      print *, "assert_close_vec size mismatch: ", trim(label)
      error stop 1
    end if

    if (any(abs(actual - expected) > tol)) then
      print *, "assert_close_vec failed: ", trim(label)
      print *, "  actual:   ", actual
      print *, "  expected: ", expected
      print *, "  tolerance:", tol
      error stop 1
    end if
  end subroutine assert_close_vec

  subroutine assert_equal_int(label, actual, expected)
    character(len=*), intent(in) :: label
    integer, intent(in) :: actual
    integer, intent(in) :: expected

    if (actual /= expected) then
      print *, "assert_equal_int failed: ", trim(label)
      print *, "  actual:   ", actual
      print *, "  expected: ", expected
      error stop 1
    end if
  end subroutine assert_equal_int

  subroutine assert_true(label, condition)
    character(len=*), intent(in) :: label
    logical, intent(in) :: condition

    if (.not. condition) then
      print *, "assert_true failed: ", trim(label)
      error stop 1
    end if
  end subroutine assert_true

  subroutine ensure_directory(directory)
    character(len=*), intent(in) :: directory
    character(len=512) :: command
    integer :: exitstat

    if (len_trim(directory) == 0) return
    if (is_windows()) then
      command = 'cmd /c if not exist "'//trim(directory)//'" mkdir "'//trim(directory)//'"'
    else
      command = 'mkdir -p "'//trim(directory)//'"'
    end if
    call execute_command_line(trim(command), exitstat=exitstat)
    if (exitstat /= 0) then
      print *, "failed to create directory: ", trim(directory)
      error stop 1
    end if
  end subroutine ensure_directory

  subroutine write_minimal_release_kernel(path, source_position, source_normal, speed, charge, radius, source_area)
    use HDF5
    character(len=*), intent(in) :: path
    real(dp), intent(in) :: source_position(3)
    real(dp), intent(in) :: source_normal(3)
    real(dp), intent(in) :: speed
    real(dp), intent(in) :: charge
    real(dp), intent(in), optional :: radius
    real(dp), intent(in), optional :: source_area
    integer(HID_T) :: file_id
    integer(HID_T) :: release_id
    integer(HID_T) :: reps_id
    integer(HID_T) :: velocity_id
    integer(HID_T) :: charge_id
    integer(HID_T) :: direction_id
    integer(HID_T) :: assignment_id
    integer :: hdferr
    real(dp) :: position_data(1, 3)
    real(dp) :: normal_data(1, 3)
    real(dp) :: scalar_data(1)
    real(dp) :: matrix_data(1, 1)
    integer :: int_data(1)
    integer :: column

    do column = 1, 3
      position_data(1, column) = source_position(column)
      normal_data(1, column) = source_normal(column)
    end do

    call h5open_f(hdferr)
    call require_hdf5_ok(hdferr, "h5open_f")
    call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr)
    call require_hdf5_ok(hdferr, "h5fcreate_f("//trim(path)//")")

    call h5gcreate_f(file_id, "release", release_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gcreate_f(release)")
    int_data = [0]
    call write_int32_1d_dataset(release_id, "face_id", int_data)
    call write_real64_2d_dataset(release_id, "source_position", position_data)
    call write_real64_2d_dataset(release_id, "source_normal", normal_data)
    scalar_data = [1.0_dp]
    if (present(source_area)) scalar_data = [source_area]
    call write_real64_1d_dataset(release_id, "source_area", scalar_data)
    int_data = [0]
    call write_int32_1d_dataset(release_id, "size_bin", int_data)
    matrix_data = reshape([1.0_dp], [1, 1])
    call write_real64_2d_dataset(release_id, "J_emit", matrix_data)
    call write_real64_2d_dataset(release_id, "source_weight", matrix_data)
    matrix_data = reshape([0.0_dp], [1, 1])
    call write_real64_2d_dataset(release_id, "launch_height", matrix_data)
    scalar_data = [1.0e-6_dp]
    if (present(radius)) scalar_data = [radius]
    call write_real64_1d_dataset(release_id, "radius", scalar_data)
    call h5gclose_f(release_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gclose_f(release)")

    call h5gcreate_f(file_id, "representatives", reps_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gcreate_f(representatives)")
    int_data = [0]
    call write_int32_1d_dataset(reps_id, "representative_id", int_data)
    call write_int32_1d_dataset(reps_id, "face_id", int_data)
    call h5gcreate_f(reps_id, "velocity", velocity_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gcreate_f(velocity)")
    matrix_data = reshape([speed], [1, 1])
    call write_real64_2d_dataset(velocity_id, "value", matrix_data)
    call h5gclose_f(velocity_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gclose_f(velocity)")
    call h5gcreate_f(reps_id, "charge", charge_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gcreate_f(charge)")
    matrix_data = reshape([charge], [1, 1])
    call write_real64_2d_dataset(charge_id, "value", matrix_data)
    call h5gclose_f(charge_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gclose_f(charge)")
    call h5gcreate_f(reps_id, "direction", direction_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gcreate_f(direction)")
    call h5gclose_f(direction_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gclose_f(direction)")
    call h5gclose_f(reps_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gclose_f(representatives)")

    call h5gcreate_f(file_id, "assignment", assignment_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gcreate_f(assignment)")
    int_data = [0]
    call write_int32_1d_dataset(assignment_id, "face_id", int_data)
    call write_int32_1d_dataset(assignment_id, "representative_id", int_data)
    call write_int32_1d_dataset(assignment_id, "rank", int_data)
    scalar_data = [1.0_dp]
    call write_real64_1d_dataset(assignment_id, "weight", scalar_data)
    scalar_data = [0.0_dp]
    call write_real64_1d_dataset(assignment_id, "distance", scalar_data)
    call h5gclose_f(assignment_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gclose_f(assignment)")

    call h5fclose_f(file_id, hdferr)
    call require_hdf5_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_hdf5_ok(hdferr, "h5close_f")
  end subroutine write_minimal_release_kernel

  subroutine write_minimal_charging_lut(path, nnode, transient)
    use HDF5
    character(len=*), intent(in) :: path
    integer, intent(in) :: nnode
    logical, intent(in), optional :: transient
    logical :: use_transient
    integer(HID_T) :: file_id
    integer(HID_T) :: group_id
    integer :: hdferr
    real(dp) :: psi_grid(3)
    real(dp), allocatable :: currents(:, :)
    real(dp), allocatable :: psi_eq(:, :)
    real(dp), allocatable :: tau_q(:, :)
    integer :: node

    use_transient = .false.
    if (present(transient)) use_transient = transient
    if (nnode <= 0) error stop "minimal charging_lut nnode must be positive"
    psi_grid = [-1.0_dp, 0.0_dp, 1.0_dp]
    allocate (currents(nnode, 3), psi_eq(nnode, 1), tau_q(nnode, 1))
    currents = 0.0_dp
    currents(:, 1) = -1.0_dp
    currents(:, 2) = 0.0_dp
    currents(:, 3) = 1.0_dp
    do node = 1, nnode
      psi_eq(node, 1) = real(node, dp)
      tau_q(node, 1) = 1.0_dp
    end do

    call h5open_f(hdferr)
    call require_hdf5_ok(hdferr, "h5open_f")
    call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr)
    call require_hdf5_ok(hdferr, "h5fcreate_f("//trim(path)//")")
    call h5gcreate_f(file_id, "charging_lut", group_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gcreate_f(charging_lut)")
    call write_real64_1d_dataset(group_id, "psi_grid", psi_grid)
    if (use_transient) then
      do node = 1, nnode
        psi_eq(node, 1) = -0.1_dp*real(node, dp)
        currents(node, :) = 1.0e-6_dp*(psi_eq(node, 1)-psi_grid)
      end do
      call write_real64_2d_dataset(group_id, "j_total", currents)
      call write_real64_2d_dataset(group_id, "j_e", -2.0e-6_dp+0.0_dp*currents)
      call write_real64_2d_dataset(group_id, "j_i", 2.0e-6_dp+currents)
    else
      call write_real64_2d_dataset(group_id, "j_e", -currents)
      call write_real64_2d_dataset(group_id, "j_i", currents)
    end if
    call write_real64_2d_dataset(group_id, "psi_eq", psi_eq)
    call write_real64_2d_dataset(group_id, "tau_Q", tau_q)
    call h5gclose_f(group_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gclose_f(charging_lut)")
    call h5fclose_f(file_id, hdferr)
    call require_hdf5_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_hdf5_ok(hdferr, "h5close_f")
  end subroutine write_minimal_charging_lut

  subroutine write_minimal_field_snapshot(path)
    character(len=*), intent(in) :: path
    real(dp) :: x(2)
    real(dp) :: y(1)
    real(dp) :: z(1)
    real(dp) :: values(2, 1, 1)

    x = [0.0_dp, 1.0_dp]
    y = [0.0_dp]
    z = [0.0_dp]
    values = 0.0_dp
    call write_field_snapshot_file(path, x, y, z, values, values, values)
  end subroutine write_minimal_field_snapshot

  subroutine write_field_snapshot_file(path, x, y, z, ex, ey, ez)
    use HDF5
    character(len=*), intent(in) :: path
    real(dp), intent(in) :: x(:)
    real(dp), intent(in) :: y(:)
    real(dp), intent(in) :: z(:)
    real(dp), intent(in) :: ex(:, :, :)
    real(dp), intent(in) :: ey(:, :, :)
    real(dp), intent(in) :: ez(:, :, :)
    integer(HID_T) :: file_id
    integer(HID_T) :: group_id
    integer :: hdferr

    call h5open_f(hdferr)
    call require_hdf5_ok(hdferr, "h5open_f")
    call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr)
    call require_hdf5_ok(hdferr, "h5fcreate_f("//trim(path)//")")
    call h5gcreate_f(file_id, "grid", group_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gcreate_f(grid)")
    call write_real64_1d_dataset(group_id, "x", x)
    call write_real64_1d_dataset(group_id, "y", y)
    call write_real64_1d_dataset(group_id, "z", z)
    call write_real64_3d_dataset(group_id, "Ex", ex)
    call write_real64_3d_dataset(group_id, "Ey", ey)
    call write_real64_3d_dataset(group_id, "Ez", ez)
    call h5gclose_f(group_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gclose_f(grid)")
    call h5fclose_f(file_id, hdferr)
    call require_hdf5_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_hdf5_ok(hdferr, "h5close_f")
  end subroutine write_field_snapshot_file

  subroutine write_real64_1d_dataset(group_id, name, values)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: values(:)
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr

    dims = [int(size(values), HSIZE_T)]
    call h5screate_simple_f(1, dims, space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_DOUBLE, space_id, dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, values, dims, hdferr)
    call require_hdf5_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dclose_f("//trim(name)//")")
    call h5sclose_f(space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5sclose_f("//trim(name)//")")
  end subroutine write_real64_1d_dataset

  subroutine write_real64_2d_dataset(group_id, name, values)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: values(:, :)
    real(dp), allocatable :: raw(:, :)
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(2)
    integer :: hdferr
    integer :: row
    integer :: column

    allocate (raw(size(values, 2), size(values, 1)))
    do column = 1, size(values, 2)
      do row = 1, size(values, 1)
        raw(column, row) = values(row, column)
      end do
    end do
    dims = [int(size(raw, 1), HSIZE_T), int(size(raw, 2), HSIZE_T)]
    call h5screate_simple_f(2, dims, space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_DOUBLE, space_id, dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, raw, dims, hdferr)
    call require_hdf5_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dclose_f("//trim(name)//")")
    call h5sclose_f(space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5sclose_f("//trim(name)//")")
  end subroutine write_real64_2d_dataset

  subroutine write_real64_3d_dataset(group_id, name, values)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: values(:, :, :)
    real(dp), allocatable :: raw(:, :, :)
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(3)
    integer :: hdferr
    integer :: i
    integer :: j
    integer :: k

    allocate (raw(size(values, 3), size(values, 2), size(values, 1)))
    do k = 1, size(values, 3)
      do j = 1, size(values, 2)
        do i = 1, size(values, 1)
          raw(k, j, i) = values(i, j, k)
        end do
      end do
    end do

    dims = [int(size(values, 3), HSIZE_T), int(size(values, 2), HSIZE_T), int(size(values, 1), HSIZE_T)]
    call h5screate_simple_f(3, dims, space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_DOUBLE, space_id, dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, raw, dims, hdferr)
    call require_hdf5_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dclose_f("//trim(name)//")")
    call h5sclose_f(space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5sclose_f("//trim(name)//")")
  end subroutine write_real64_3d_dataset

  subroutine write_int32_1d_dataset(group_id, name, values)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    integer, intent(in) :: values(:)
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr

    dims = [int(size(values), HSIZE_T)]
    call h5screate_simple_f(1, dims, space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_INTEGER, space_id, dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5dwrite_f(dataset_id, H5T_NATIVE_INTEGER, values, dims, hdferr)
    call require_hdf5_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dclose_f("//trim(name)//")")
    call h5sclose_f(space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5sclose_f("//trim(name)//")")
  end subroutine write_int32_1d_dataset

  subroutine require_hdf5_ok(status, context)
    integer, intent(in) :: status
    character(len=*), intent(in) :: context

    if (status /= 0) then
      print *, "HDF5 error: ", trim(context)
      error stop 1
    end if
  end subroutine require_hdf5_ok

  logical function is_windows()
    character(len=64) :: os_name

    os_name = ""
    call get_environment_variable("OS", os_name)
    is_windows = index(os_name, "Windows") > 0 .or. index(os_name, "windows") > 0 .or. &
        index(os_name, "WINDOWS") > 0
  end function is_windows
end module test_helpers
