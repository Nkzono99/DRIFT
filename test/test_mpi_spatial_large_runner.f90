program test_mpi_spatial_large_runner
#ifdef DRIFT_ENABLE_MPI_RUNTIME
  use HDF5
  use drift_config, only: read_drift_config, t_DriftConfig
  use drift_kinds, only: dp
  use drift_mpi_runtime, only: finalize_mpi_runtime, start_mpi_runtime
  use drift_simulator, only: run_configured_simulation
  use test_helpers, only: require_hdf5_ok, write_field_snapshot_file, write_minimal_charging_lut, &
    write_minimal_release_kernel
  use mpi
  implicit none

  integer, parameter :: nx = 32
  integer, parameter :: ny = 16
  integer, parameter :: nz = 8
  integer, parameter :: macro_per_step = 1000
  integer, parameter :: max_steps = 10
  integer, parameter :: expected_particle_count = macro_per_step * (max_steps + 1)
  integer(HSIZE_T), parameter :: expected_grid_dims(4) = [1_HSIZE_T, 8_HSIZE_T, 16_HSIZE_T, 32_HSIZE_T]
  character(len=*), parameter :: case_dir = "build/test-mpi-spatial-large-runner"
  character(len=*), parameter :: output_h5 = case_dir//"/output/dust_output.h5"
  type(t_DriftConfig) :: config
  integer :: rank
  integer :: world_size
  integer :: ierr
  integer :: failures
  integer :: total_failures
  integer :: local_peak_total
  integer :: max_peak_total
  integer :: local_refresh_count
  integer :: total_refresh_count
  logical :: mpi_active

  rank = 0
  world_size = 1
  call start_mpi_runtime(.true., rank, world_size, mpi_active)
  if (.not. mpi_active) error stop "MPI runtime did not start"
  if (world_size /= 4) then
    if (rank == 0) print *, "test_mpi_spatial_large_runner: skipped; run with exactly 4 MPI ranks."
    call finalize_mpi_runtime()
    stop
  end if

  if (rank == 0) then
    call execute_command_line("rm -rf "//case_dir)
    call execute_command_line("mkdir -p "//case_dir)
    call write_large_inputs()
    call write_config(case_dir//"/drift.toml")
  end if
  call MPI_Barrier(MPI_COMM_WORLD, ierr)
  if (ierr /= MPI_SUCCESS) error stop "MPI_Barrier before large runner failed"

  call read_drift_config(case_dir//"/drift.toml", config)
  call run_configured_simulation(config)

  failures = diagnostics_failures(rank)
  local_peak_total = diagnostic_integer(rank, "ohhelp_peak_total_count=", -1)
  local_refresh_count = diagnostic_integer(rank, "ohhelp_refresh_count=", -1)
  if (local_peak_total < 0) failures = failures + 1
  if (local_refresh_count < 0) failures = failures + 1
  call MPI_Allreduce(max(0, local_peak_total), max_peak_total, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
  if (ierr /= MPI_SUCCESS) error stop "MPI_Allreduce large peak diagnostics failed"
  call MPI_Allreduce(max(0, local_refresh_count), total_refresh_count, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
  if (ierr /= MPI_SUCCESS) error stop "MPI_Allreduce large refresh diagnostics failed"
  if (rank == 0) then
    if (max_peak_total < expected_particle_count / world_size) failures = failures + 1
    if (total_refresh_count <= 0) failures = failures + 1
    failures = failures + shared_output_failures()
  end if
  call MPI_Allreduce(failures, total_failures, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
  if (ierr /= MPI_SUCCESS) error stop "MPI_Allreduce large failures failed"
  if (rank == 0) then
    if (total_failures == 0) then
      print *, "test_mpi_spatial_large_runner: all tests passed."
    else
      write (0, "(A,I0)") "test_mpi_spatial_large_runner failures=", total_failures
    end if
  end if
  call finalize_mpi_runtime()
  if (total_failures /= 0) error stop "test_mpi_spatial_large_runner failed"

contains

  subroutine write_large_inputs()
    real(dp) :: x(nx)
    real(dp) :: y(ny)
    real(dp) :: z(nz)
    real(dp) :: ex(nx, ny, nz)
    real(dp) :: ey(nx, ny, nz)
    real(dp) :: ez(nx, ny, nz)
    real(dp) :: source_position(3)
    real(dp) :: source_normal(3)
    integer :: i
    integer :: j
    integer :: k

    do i = 1, nx
      x(i) = real(i - 1, dp)
    end do
    do j = 1, ny
      y(j) = real(j - 1, dp)
    end do
    do k = 1, nz
      z(k) = real(k - 1, dp)
    end do
    do k = 1, nz
      do j = 1, ny
        do i = 1, nx
          ex(i, j, k) = 0.01_dp * real(i - 1, dp)
          ey(i, j, k) = 0.01_dp * real(j - 1, dp)
          ez(i, j, k) = 0.0_dp
        end do
      end do
    end do

    call write_field_snapshot_file(case_dir//"/field_snapshot.h5", x, y, z, ex, ey, ez)
    source_position = [15.2_dp, 3.0_dp, 3.0_dp]
    source_normal = [1.0_dp, 0.0_dp, 0.0_dp]
    call write_minimal_release_kernel( &
      case_dir//"/release_kernels.h5", source_position, source_normal, 1.0_dp, 0.0_dp, &
      radius=1.0e-6_dp, source_area=1.0_dp &
    )
    call write_minimal_charging_lut(case_dir//"/charging_lut.h5", nx * ny * nz)
  end subroutine write_large_inputs

  subroutine write_config(path)
    character(len=*), intent(in) :: path
    integer :: unit

    open (newunit=unit, file=trim(path), status="replace", action="write")
    write (unit, "(A)") "[time]"
    write (unit, "(A)") "dt = 0.2"
    write (unit, "(A,I0)") "max_steps = ", max_steps
    write (unit, "(A)") "output_interval = 2"
    write (unit, "(A)") "[fields]"
    write (unit, "(A)") "field_snapshot = """//case_dir//"/field_snapshot.h5"""
    write (unit, "(A)") "[forces]"
    write (unit, "(A)") "gravity = false"
    write (unit, "(A)") "[dust]"
    write (unit, "(A)") "density = 3000.0"
    write (unit, "(A)") "[charging]"
    write (unit, "(A)") "mode = ""equilibrium"""
    write (unit, "(A)") "charging_lut = """//case_dir//"/charging_lut.h5"""
    write (unit, "(A)") "[source]"
    write (unit, "(A)") "scale = 1.0"
    write (unit, "(A,I0)") "macro_particles_per_step = ", macro_per_step
    write (unit, "(A)") "release_kernels = """//case_dir//"/release_kernels.h5"""
    write (unit, "(A)") "[output]"
    write (unit, "(A)") "directory = """//case_dir//"/output"""
    write (unit, "(A)") "grid_shape = [32, 16, 8]"
    write (unit, "(A)") "[parallel]"
    write (unit, "(A)") "nodes = [2, 2, 1]"
    close (unit)
  end subroutine write_config

  integer function diagnostics_failures(rank_id) result(count)
    integer, intent(in) :: rank_id
    character(len=512) :: path
    character(len=512) :: line
    integer :: unit
    integer :: ios
    logical :: exists
    logical :: has_capacity_fraction
    logical :: has_peak_total
    logical :: has_refresh_count
    logical :: has_region_particles
    logical :: has_region_weights
    logical :: has_runtime_advance
    logical :: has_runtime_total
    logical :: has_weight_update_count

    count = 0
    write (path, '("'//case_dir//'/output/rank_", I6.6, "/drift_diagnostics.txt")') rank_id
    inquire (file=trim(path), exist=exists)
    if (.not. exists) then
      count = count + 1
      return
    end if

    has_capacity_fraction = .false.
    has_peak_total = .false.
    has_refresh_count = .false.
    has_region_particles = .false.
    has_region_weights = .false.
    has_runtime_advance = .false.
    has_runtime_total = .false.
    has_weight_update_count = .false.
    open (newunit=unit, file=trim(path), status="old", action="read")
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (index(line, "ohhelp_peak_capacity_fraction=") == 1) has_capacity_fraction = .true.
      if (index(line, "ohhelp_peak_total_count=") == 1) has_peak_total = .true.
      if (index(line, "ohhelp_refresh_count=") == 1) has_refresh_count = .true.
      if (index(line, "ohhelp_weight_update_count=") == 1) has_weight_update_count = .true.
      if (index(line, "ohhelp_region_weights=") == 1) has_region_weights = .true.
      if (index(line, "ohhelp_advance_region_particles=") == 1) has_region_particles = .true.
      if (index(line, "runtime_advance_seconds=") == 1) has_runtime_advance = .true.
      if (index(line, "runtime_total_seconds=") == 1) has_runtime_total = .true.
    end do
    close (unit)
    if (.not. has_capacity_fraction) count = count + 1
    if (.not. has_peak_total) count = count + 1
    if (.not. has_refresh_count) count = count + 1
    if (.not. has_weight_update_count) count = count + 1
    if (.not. has_region_weights) count = count + 1
    if (.not. has_region_particles) count = count + 1
    if (.not. has_runtime_advance) count = count + 1
    if (.not. has_runtime_total) count = count + 1
  end function diagnostics_failures

  integer function diagnostic_integer(rank_id, key, missing_value) result(value)
    integer, intent(in) :: rank_id
    character(len=*), intent(in) :: key
    integer, intent(in) :: missing_value
    character(len=512) :: path
    character(len=512) :: line
    integer :: unit
    integer :: ios
    logical :: exists

    value = missing_value
    write (path, '("'//case_dir//'/output/rank_", I6.6, "/drift_diagnostics.txt")') rank_id
    inquire (file=trim(path), exist=exists)
    if (.not. exists) return

    open (newunit=unit, file=trim(path), status="old", action="read")
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (index(line, trim(key)) == 1) then
        read (line(len_trim(key) + 1:), *, iostat=ios) value
        if (ios /= 0) value = missing_value
        exit
      end if
    end do
    close (unit)
  end function diagnostic_integer

  integer function shared_output_failures() result(count)
    count = 0
    count = count + dataset_shape_failures("/dust_density/n_d", expected_grid_dims)
    count = count + dataset_shape_failures("/records/record_000000/dust_density/n_d", expected_grid_dims)
    count = count + dataset_shape_failures("/records/record_000005/dust_density/n_d", expected_grid_dims)
    count = count + step_dataset_failures("/records/record_000005/step", max_steps)
    count = count + particle_count_failures()
    count = count + forbidden_link_failures("/trajectory")
  end function shared_output_failures

  integer function dataset_shape_failures(dataset_path, expected_dims) result(count)
    character(len=*), intent(in) :: dataset_path
    integer(HSIZE_T), intent(in) :: expected_dims(4)
    integer(HID_T) :: file_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(4)
    integer(HSIZE_T) :: maxdims(4)
    integer :: hdferr
    integer :: dataset_rank

    count = 0
    call h5open_f(hdferr)
    call require_hdf5_ok(hdferr, "h5open_f(shape)")
    call h5fopen_f(output_h5, H5F_ACC_RDONLY_F, file_id, hdferr)
    if (hdferr /= 0) then
      count = count + 1
      call h5close_f(hdferr)
      return
    end if
    call h5dopen_f(file_id, trim(dataset_path), dataset_id, hdferr)
    if (hdferr /= 0) then
      count = count + 1
      call h5fclose_f(file_id, hdferr)
      call h5close_f(hdferr)
      return
    end if
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dget_space_f(shape)")
    call h5sget_simple_extent_ndims_f(space_id, dataset_rank, hdferr)
    call require_hdf5_ok(hdferr, "h5sget_simple_extent_ndims_f(shape)")
    dims = 0_HSIZE_T
    maxdims = 0_HSIZE_T
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    if (hdferr < 0) then
      count = count + 1
    else
      if (dataset_rank /= 4) count = count + 1
      if (any(dims /= expected_dims)) count = count + 1
    end if
    call h5sclose_f(space_id, hdferr)
    call h5dclose_f(dataset_id, hdferr)
    call h5fclose_f(file_id, hdferr)
    call h5close_f(hdferr)
  end function dataset_shape_failures

  integer function step_dataset_failures(dataset_path, expected_step) result(count)
    character(len=*), intent(in) :: dataset_path
    integer, intent(in) :: expected_step
    integer(HID_T) :: file_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(1)
    integer(HSIZE_T) :: maxdims(1)
    integer :: hdferr
    integer :: dataset_rank
    integer :: step_data(1)

    count = 0
    call h5open_f(hdferr)
    call require_hdf5_ok(hdferr, "h5open_f(step)")
    call h5fopen_f(output_h5, H5F_ACC_RDONLY_F, file_id, hdferr)
    if (hdferr /= 0) then
      count = count + 1
      call h5close_f(hdferr)
      return
    end if
    call h5dopen_f(file_id, trim(dataset_path), dataset_id, hdferr)
    if (hdferr /= 0) then
      count = count + 1
      call h5fclose_f(file_id, hdferr)
      call h5close_f(hdferr)
      return
    end if
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dget_space_f(step)")
    call h5sget_simple_extent_ndims_f(space_id, dataset_rank, hdferr)
    call require_hdf5_ok(hdferr, "h5sget_simple_extent_ndims_f(step)")
    dims = 0_HSIZE_T
    maxdims = 0_HSIZE_T
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    if (hdferr < 0 .or. dataset_rank /= 1 .or. dims(1) /= 1_HSIZE_T) then
      count = count + 1
    else
      call h5dread_f(dataset_id, H5T_NATIVE_INTEGER, step_data, dims, hdferr)
      if (hdferr /= 0 .or. step_data(1) /= expected_step) count = count + 1
    end if
    call h5sclose_f(space_id, hdferr)
    call h5dclose_f(dataset_id, hdferr)
    call h5fclose_f(file_id, hdferr)
    call h5close_f(hdferr)
  end function step_dataset_failures

  integer function particle_count_failures() result(count)
    integer(HID_T) :: file_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(1)
    integer(HSIZE_T) :: maxdims(1)
    integer :: hdferr
    integer :: dataset_rank

    count = 0
    call h5open_f(hdferr)
    call require_hdf5_ok(hdferr, "h5open_f(particles)")
    call h5fopen_f(output_h5, H5F_ACC_RDONLY_F, file_id, hdferr)
    if (hdferr /= 0) then
      count = count + 1
      call h5close_f(hdferr)
      return
    end if
    call h5dopen_f(file_id, "/particles/particle_id", dataset_id, hdferr)
    if (hdferr /= 0) then
      count = count + 1
      call h5fclose_f(file_id, hdferr)
      call h5close_f(hdferr)
      return
    end if
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dget_space_f(particles)")
    call h5sget_simple_extent_ndims_f(space_id, dataset_rank, hdferr)
    call require_hdf5_ok(hdferr, "h5sget_simple_extent_ndims_f(particles)")
    dims = 0_HSIZE_T
    maxdims = 0_HSIZE_T
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    if (hdferr < 0) then
      count = count + 1
    else
      if (dataset_rank /= 1) count = count + 1
      if (dims(1) /= int(expected_particle_count, HSIZE_T)) count = count + 1
    end if
    call h5sclose_f(space_id, hdferr)
    call h5dclose_f(dataset_id, hdferr)
    call h5fclose_f(file_id, hdferr)
    call h5close_f(hdferr)
  end function particle_count_failures

  integer function forbidden_link_failures(link_path) result(count)
    character(len=*), intent(in) :: link_path
    integer(HID_T) :: file_id
    integer :: hdferr
    logical :: exists

    count = 0
    call h5open_f(hdferr)
    call require_hdf5_ok(hdferr, "h5open_f(link)")
    call h5fopen_f(output_h5, H5F_ACC_RDONLY_F, file_id, hdferr)
    if (hdferr /= 0) then
      count = count + 1
      call h5close_f(hdferr)
      return
    end if
    call h5lexists_f(file_id, trim(link_path), exists, hdferr)
    if (hdferr /= 0 .or. exists) count = count + 1
    call h5fclose_f(file_id, hdferr)
    call h5close_f(hdferr)
  end function forbidden_link_failures

#else
  implicit none

  print *, "test_mpi_spatial_large_runner: skipped; DRIFT_ENABLE_MPI_RUNTIME is disabled."
#endif
end program test_mpi_spatial_large_runner
