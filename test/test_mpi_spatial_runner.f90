program test_mpi_spatial_runner
#ifdef DRIFT_ENABLE_MPI_RUNTIME
  use HDF5
  use drift_config, only: read_drift_config, t_DriftConfig
  use drift_kinds, only: dp
  use drift_mpi_runtime, only: finalize_mpi_runtime, start_mpi_runtime
  use drift_simulator, only: run_configured_simulation
  use test_helpers, only: write_minimal_release_kernel
  use mpi
  implicit none

  type(t_DriftConfig) :: config
  integer :: rank
  integer :: world_size
  integer :: ierr
  integer :: failures
  integer :: total_failures
  logical :: mpi_active
  logical :: exists
  real(dp) :: source_position(3)
  real(dp) :: source_normal(3)

  rank = 0
  world_size = 1
  call start_mpi_runtime(.true., rank, world_size, mpi_active)
  if (.not. mpi_active) error stop "MPI runtime did not start"
  if (world_size /= 2) then
    if (rank == 0) print *, "test_mpi_spatial_runner: skipped; run with exactly 2 MPI ranks."
    call finalize_mpi_runtime()
    stop
  end if

  if (rank == 0) then
    call execute_command_line("rm -rf build/test-mpi-spatial-runner")
    call execute_command_line("mkdir -p build/test-mpi-spatial-runner")
    call write_field_snapshot("build/test-mpi-spatial-runner/field_snapshot.h5")
    source_position = [0.0_dp, 0.0_dp, 0.0_dp]
    source_normal = [0.0_dp, 0.0_dp, 1.0_dp]
    call write_minimal_release_kernel("build/test-mpi-spatial-runner/release_kernels.h5", source_position, source_normal, 0.0_dp, 0.0_dp)
    call write_config("build/test-mpi-spatial-runner/drift.toml")
  end if
  call MPI_Barrier(MPI_COMM_WORLD, ierr)
  if (ierr /= MPI_SUCCESS) error stop "MPI_Barrier before runner failed"

  call read_drift_config("build/test-mpi-spatial-runner/drift.toml", config)
  call run_configured_simulation(config)

  failures = 0
  inquire (file=rank_output_path(rank), exist=exists)
  if (.not. exists) failures = failures + 1
  if (rank == 0) failures = failures + shared_record_failures()
  call MPI_Allreduce(failures, total_failures, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
  if (ierr /= MPI_SUCCESS) error stop "MPI_Allreduce failed"
  if (rank == 0) then
    if (total_failures == 0) then
      print *, "test_mpi_spatial_runner: all tests passed."
    else
      write (0, "(A,I0)") "test_mpi_spatial_runner failures=", total_failures
    end if
  end if
  call finalize_mpi_runtime()
  if (total_failures /= 0) error stop "test_mpi_spatial_runner failed"

contains

  subroutine write_config(path)
    character(len=*), intent(in) :: path
    integer :: unit

    open (newunit=unit, file=trim(path), status="replace", action="write")
    write (unit, "(A)") "[time]"
    write (unit, "(A)") "dt = 0.1"
    write (unit, "(A)") "max_steps = 1"
    write (unit, "(A)") "output_interval = 1"
    write (unit, "(A)") "[fields]"
    write (unit, "(A)") "field_snapshot = ""build/test-mpi-spatial-runner/field_snapshot.h5"""
    write (unit, "(A)") "[forces]"
    write (unit, "(A)") "gravity = false"
    write (unit, "(A)") "[dust]"
    write (unit, "(A)") "density = 3000.0"
    write (unit, "(A)") "[source]"
    write (unit, "(A)") "scale = 1.0"
    write (unit, "(A)") "macro_particles_per_step = 2"
    write (unit, "(A)") "release_kernels = ""build/test-mpi-spatial-runner/release_kernels.h5"""
    write (unit, "(A)") "[output]"
    write (unit, "(A)") "directory = ""build/test-mpi-spatial-runner/output"""
    write (unit, "(A)") "[parallel]"
    write (unit, "(A)") "nodes = [2, 1, 1]"
    close (unit)
  end subroutine write_config

  subroutine write_field_snapshot(path)
    character(len=*), intent(in) :: path
    integer(HID_T) :: file_id
    integer(HID_T) :: group_id
    integer :: hdferr
    real(dp) :: x(2)
    real(dp) :: y(1)
    real(dp) :: z(1)
    real(dp) :: values(2, 1, 1)

    x = [0.0_dp, 1.0_dp]
    y = [0.0_dp]
    z = [0.0_dp]
    values = 0.0_dp
    call h5open_f(hdferr)
    call require_hdf5_ok(hdferr, "h5open_f")
    call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr)
    call require_hdf5_ok(hdferr, "h5fcreate_f")
    call h5gcreate_f(file_id, "grid", group_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gcreate_f")
    call write_real64_1d_dataset(group_id, "x", x)
    call write_real64_1d_dataset(group_id, "y", y)
    call write_real64_1d_dataset(group_id, "z", z)
    call write_real64_3d_dataset(group_id, "Ex", values)
    call write_real64_3d_dataset(group_id, "Ey", values)
    call write_real64_3d_dataset(group_id, "Ez", values)
    call h5gclose_f(group_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gclose_f")
    call h5fclose_f(file_id, hdferr)
    call require_hdf5_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_hdf5_ok(hdferr, "h5close_f")
  end subroutine write_field_snapshot

  subroutine write_real64_1d_dataset(group_id, name, values)
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: values(:)
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr

    dims = [int(size(values), HSIZE_T)]
    call h5screate_simple_f(1, dims, space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5screate_simple_f")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_DOUBLE, space_id, dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dcreate_f")
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, values, dims, hdferr)
    call require_hdf5_ok(hdferr, "h5dwrite_f")
    call h5dclose_f(dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5sclose_f")
  end subroutine write_real64_1d_dataset

  subroutine write_real64_3d_dataset(group_id, name, values)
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
    call require_hdf5_ok(hdferr, "h5screate_simple_f")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_DOUBLE, space_id, dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dcreate_f")
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, raw, dims, hdferr)
    call require_hdf5_ok(hdferr, "h5dwrite_f")
    call h5dclose_f(dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5sclose_f")
  end subroutine write_real64_3d_dataset

  subroutine require_hdf5_ok(status, context)
    integer, intent(in) :: status
    character(len=*), intent(in) :: context

    if (status /= 0) then
      write (0, "(A,A)") "HDF5 error: ", trim(context)
      error stop "HDF5 operation failed"
    end if
  end subroutine require_hdf5_ok

  integer function shared_record_failures() result(count)
    integer(HID_T) :: file_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(4)
    integer(HSIZE_T) :: maxdims(4)
    integer :: hdferr
    integer :: rank
    integer :: step_data(1)
    logical :: exists

    count = 0
    inquire (file="build/test-mpi-spatial-runner/output/dust_output.h5", exist=exists)
    if (.not. exists) then
      count = count + 1
      return
    end if
    call h5open_f(hdferr)
    call require_hdf5_ok(hdferr, "h5open_f(shared record)")
    call h5fopen_f("build/test-mpi-spatial-runner/output/dust_output.h5", H5F_ACC_RDONLY_F, file_id, hdferr)
    call require_hdf5_ok(hdferr, "h5fopen_f(shared record)")
    call h5dopen_f(file_id, "/records/record_000000/dust_density/n_d", dataset_id, hdferr)
    if (hdferr /= 0) then
      count = count + 1
      call h5fclose_f(file_id, hdferr)
      call h5close_f(hdferr)
      return
    end if
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dget_space_f(shared record)")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_hdf5_ok(hdferr, "h5sget_simple_extent_ndims_f(shared record)")
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    if (hdferr < 0) then
      count = count + 1
      call h5sclose_f(space_id, hdferr)
      call h5dclose_f(dataset_id, hdferr)
      call h5fclose_f(file_id, hdferr)
      call h5close_f(hdferr)
      return
    end if
    if (rank /= 4) count = count + 1
    if (any(dims /= [1_HSIZE_T, 1_HSIZE_T, 1_HSIZE_T, 2_HSIZE_T])) count = count + 1
    call h5sclose_f(space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5sclose_f(shared record)")
    call h5dclose_f(dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dclose_f(shared record)")
    call h5dopen_f(file_id, "/records/record_000000/step", dataset_id, hdferr)
    if (hdferr /= 0) then
      count = count + 1
      call h5fclose_f(file_id, hdferr)
      call h5close_f(hdferr)
      return
    end if
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dget_space_f(shared record step)")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_hdf5_ok(hdferr, "h5sget_simple_extent_ndims_f(shared record step)")
    dims = 0_HSIZE_T
    maxdims = 0_HSIZE_T
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    if (hdferr < 0) then
      count = count + 1
      call h5sclose_f(space_id, hdferr)
      call h5dclose_f(dataset_id, hdferr)
      call h5fclose_f(file_id, hdferr)
      call h5close_f(hdferr)
      return
    end if
    call h5dread_f(dataset_id, H5T_NATIVE_INTEGER, step_data, dims(1:1), hdferr)
    call require_hdf5_ok(hdferr, "h5dread_f(shared record step)")
    if (rank /= 1) count = count + 1
    if (dims(1) /= 1_HSIZE_T) count = count + 1
    if (step_data(1) /= 0) count = count + 1
    call h5sclose_f(space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5sclose_f(shared record step)")
    call h5dclose_f(dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dclose_f(shared record step)")
    call h5fclose_f(file_id, hdferr)
    call require_hdf5_ok(hdferr, "h5fclose_f(shared record)")
    call h5close_f(hdferr)
    call require_hdf5_ok(hdferr, "h5close_f(shared record)")
  end function shared_record_failures

  function rank_output_path(rank) result(path)
    integer, intent(in) :: rank
    character(len=128) :: path

    write (path, '("build/test-mpi-spatial-runner/output/rank_", I6.6, "/dust_output.h5")') rank
  end function rank_output_path
#else
  implicit none

  print *, "test_mpi_spatial_runner: skipped; DRIFT_ENABLE_MPI_RUNTIME is disabled."
#endif
end program test_mpi_spatial_runner
