program test_mpi_spatial_runner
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

  type(t_DriftConfig) :: config
  integer, parameter :: expected_particle_count = 10
  integer :: rank
  integer :: world_size
  integer :: ierr
  integer :: failures
  integer :: total_failures
  integer :: local_peak_secondary
  integer :: total_peak_secondary
  integer :: local_peak_total
  integer :: max_peak_total
  integer :: local_refresh_count
  integer :: total_refresh_count
  integer :: local_field_storage
  integer :: max_field_storage
  integer :: local_charging_storage
  integer :: max_charging_storage
  integer :: charging_updates, total_charging_updates
  logical :: mpi_active
  real(dp) :: source_position(3)
  real(dp) :: source_normal(3)
  real(dp) :: x(4)
  real(dp) :: y(1)
  real(dp) :: z(1)
  real(dp) :: field_values(4, 1, 1)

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
    x = [0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp]
    y = [0.0_dp]
    z = [0.0_dp]
    field_values = 0.0_dp
    call write_field_snapshot_file("build/test-mpi-spatial-runner/field_snapshot.h5", x, y, z, &
      field_values, field_values, field_values)
    source_position = [0.0_dp, 0.0_dp, 0.0_dp]
    source_normal = [1.0_dp, 0.0_dp, 0.0_dp]
    call write_minimal_release_kernel( &
      "build/test-mpi-spatial-runner/release_kernels.h5", source_position, source_normal, 1.0_dp, 0.0_dp &
    )
    call write_minimal_charging_lut("build/test-mpi-spatial-runner/charging_lut.h5", 4, transient=.true.)
    call write_config("build/test-mpi-spatial-runner/drift.toml")
  end if
  call MPI_Barrier(MPI_COMM_WORLD, ierr)
  if (ierr /= MPI_SUCCESS) error stop "MPI_Barrier before runner failed"

  call read_drift_config("build/test-mpi-spatial-runner/drift.toml", config)
  call run_configured_simulation(config)

  failures = diagnostics_failures(rank)
  failures = failures + transient_charge_failures(rank)
  charging_updates = diagnostic_integer(rank, "charging_updates=", -1)
  if (charging_updates < 0) failures = failures + 1
  call MPI_Allreduce(max(0, charging_updates), total_charging_updates, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
  if (ierr /= MPI_SUCCESS) error stop "MPI_Allreduce charging updates failed"
  if (rank == 0 .and. total_charging_updates <= 0) failures = failures + 1
  local_peak_secondary = diagnostic_integer(rank, "ohhelp_peak_secondary_count=", -1)
  local_peak_total = diagnostic_integer(rank, "ohhelp_peak_total_count=", -1)
  local_refresh_count = diagnostic_integer(rank, "ohhelp_refresh_count=", -1)
  local_field_storage = diagnostic_integer(rank, "ohhelp_field_storage_elements=", -1)
  local_charging_storage = diagnostic_integer(rank, "ohhelp_charging_storage_elements=", -1)
  if (local_peak_secondary < 0) failures = failures + 1
  if (local_peak_total < 0) failures = failures + 1
  if (local_refresh_count < 0) failures = failures + 1
  if (local_field_storage < 0) failures = failures + 1
  if (local_charging_storage < 0) failures = failures + 1
  call MPI_Allreduce(max(0, local_peak_secondary), total_peak_secondary, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
  if (ierr /= MPI_SUCCESS) error stop "MPI_Allreduce secondary diagnostics failed"
  call MPI_Allreduce(max(0, local_peak_total), max_peak_total, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
  if (ierr /= MPI_SUCCESS) error stop "MPI_Allreduce peak diagnostics failed"
  call MPI_Allreduce(max(0, local_refresh_count), total_refresh_count, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
  if (ierr /= MPI_SUCCESS) error stop "MPI_Allreduce refresh diagnostics failed"
  call MPI_Allreduce(max(0, local_field_storage), max_field_storage, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
  if (ierr /= MPI_SUCCESS) error stop "MPI_Allreduce field storage diagnostics failed"
  call MPI_Allreduce(max(0, local_charging_storage), max_charging_storage, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
  if (ierr /= MPI_SUCCESS) error stop "MPI_Allreduce charging storage diagnostics failed"
  if (rank == 0) then
    if (total_peak_secondary <= 0) failures = failures + 1
    if (max_peak_total <= 0) failures = failures + 1
    if (total_refresh_count <= 0) failures = failures + 1
    if (max_field_storage <= 0) failures = failures + 1
    if (max_charging_storage <= 0) failures = failures + 1
  end if
  if (rank == 0) failures = failures + shared_record_failures() + shared_final_failures()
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
    write (unit, "(A)") "dt = 0.6"
    write (unit, "(A)") "max_steps = 4"
    write (unit, "(A)") "output_interval = 10"
    write (unit, "(A)") "[fields]"
    write (unit, "(A)") "field_snapshot = ""field_snapshot.h5"""
    write (unit, "(A)") "[forces]"
    write (unit, "(A)") "gravity = false"
    write (unit, "(A)") "[dust]"
    write (unit, "(A)") "density = 3000.0"
    write (unit, "(A)") "[charging]"
    write (unit, "(A)") "mode = ""current_balance"""
    write (unit, "(A)") "charging_lut = ""charging_lut.h5"""
    write (unit, "(A)") "[source]"
    write (unit, "(A)") "scale = 1.0"
    write (unit, "(A)") "macro_particles_per_step = 2"
    write (unit, "(A)") "release_kernels = ""release_kernels.h5"""
    write (unit, "(A)") "[output]"
    write (unit, "(A)") "directory = ""output"""
    write (unit, "(A)") "grid_shape = [4, 1, 1]"
    write (unit, "(A)") "[parallel]"
    write (unit, "(A)") "nodes = [2, 1, 1]"
    close (unit)
  end subroutine write_config

  integer function diagnostics_failures(rank_id) result(count)
    integer, intent(in) :: rank_id
    character(len=512) :: path
    character(len=512) :: line
    integer :: unit
    integer :: ios
    logical :: exists
    logical :: has_maxlocalp
    logical :: has_pbase
    logical :: has_sdid
    logical :: has_peak_total
    logical :: has_capacity_fraction
    logical :: has_region_weights
    logical :: has_runtime_advance
    logical :: has_runtime_total
    logical :: has_weight_update_count
    logical :: has_field_storage
    logical :: has_charging_storage

    count = 0
    write (path, '("build/test-mpi-spatial-runner/output/rank_", I6.6, "/drift_diagnostics.txt")') rank_id
    inquire (file=trim(path), exist=exists)
    if (.not. exists) then
      count = count + 1
      return
    end if

    has_maxlocalp = .false.
    has_pbase = .false.
    has_sdid = .false.
    has_peak_total = .false.
    has_capacity_fraction = .false.
    has_region_weights = .false.
    has_runtime_advance = .false.
    has_runtime_total = .false.
    has_weight_update_count = .false.
    has_field_storage = .false.
    has_charging_storage = .false.
    open (newunit=unit, file=trim(path), status="old", action="read")
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (index(line, "ohhelp_maxlocalp=") == 1) has_maxlocalp = .true.
      if (index(line, "ohhelp_final_pbase=") == 1) has_pbase = .true.
      if (index(line, "ohhelp_sdid=") == 1) has_sdid = .true.
      if (index(line, "ohhelp_peak_total_count=") == 1) has_peak_total = .true.
      if (index(line, "ohhelp_peak_capacity_fraction=") == 1) has_capacity_fraction = .true.
      if (index(line, "ohhelp_weight_update_count=") == 1) has_weight_update_count = .true.
      if (index(line, "ohhelp_region_weights=") == 1) has_region_weights = .true.
      if (index(line, "ohhelp_field_storage_elements=") == 1) has_field_storage = .true.
      if (index(line, "ohhelp_charging_storage_elements=") == 1) has_charging_storage = .true.
      if (index(line, "runtime_advance_seconds=") == 1) has_runtime_advance = .true.
      if (index(line, "runtime_total_seconds=") == 1) has_runtime_total = .true.
    end do
    close (unit)
    if (.not. has_maxlocalp) count = count + 1
    if (.not. has_pbase) count = count + 1
    if (.not. has_sdid) count = count + 1
    if (.not. has_peak_total) count = count + 1
    if (.not. has_capacity_fraction) count = count + 1
    if (.not. has_weight_update_count) count = count + 1
    if (.not. has_region_weights) count = count + 1
    if (.not. has_field_storage) count = count + 1
    if (.not. has_charging_storage) count = count + 1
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
    write (path, '("build/test-mpi-spatial-runner/output/rank_", I6.6, "/drift_diagnostics.txt")') rank_id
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

  integer function transient_charge_failures(rank_id) result(count)
    integer, intent(in) :: rank_id
    real(dp) :: expected, psi, beta, cap, local_moments(2), moments(2)
    integer :: cohort, k, ierr
    count = 0
    local_moments(2) = diagnostic_real(rank_id, "active_rate=")
    local_moments(1) = diagnostic_real(rank_id, "mean_charge=")*local_moments(2)
    call MPI_Allreduce(local_moments, moments, 2, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    if (ierr /= MPI_SUCCESS) error stop "reduce transient charge moments"
    cap = 4.0_dp*acos(-1.0_dp)*8.8541878128e-12_dp*1.0e-6_dp
    beta = 0.6_dp*1.0e-6_dp*1.0e-6_dp/(4.0_dp*8.8541878128e-12_dp)
    expected = 0.0_dp
    do cohort = 0, 4
      psi = 0.0_dp
      do k = 1, cohort
        ! The old owner (rank 0, including its secondary workers) has nodes
        ! x=0..2 until transbound. Like equilibrium, drifted x=2.4 clamps to 2.
        psi = (psi-beta*0.1_dp*(1.0_dp+min(2.0_dp,0.6_dp*k)))/(1.0_dp+beta)
      end do
      expected = expected+psi/5.0_dp
    end do
    if (moments(2) <= 0.0_dp) then
      count = count+1
    else if (abs(moments(1)/moments(2)/cap-expected) > 1.0e-12_dp) then
      count = count+1
      print *, "transient runner expected/actual mean psi:", expected, moments(1)/moments(2)/cap
    end if
  end function transient_charge_failures

  real(dp) function diagnostic_real(rank_id, key) result(value)
    integer, intent(in) :: rank_id
    character(len=*), intent(in) :: key
    character(len=512) :: path, line
    integer :: unit, ios
    value = 0.0_dp
    write(path, '("build/test-mpi-spatial-runner/output/rank_", I6.6, "/drift_diagnostics.txt")') rank_id
    open(newunit=unit, file=trim(path), status="old", action="read")
    do
      read(unit, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (index(line, trim(key)) /= 1) cycle
      read(line(len_trim(key)+1:), *, iostat=ios) value
      if (ios /= 0) error stop "invalid charging diagnostic"
      exit
    end do
    close(unit)
  end function diagnostic_real

  integer function shared_record_failures() result(count)
    integer(HID_T) :: file_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(4)
    integer(HSIZE_T) :: maxdims(4)
    integer :: hdferr
    integer :: rank
    integer :: step_data(1)
    real(dp) :: final_record_generated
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
    if (any(dims /= [1_HSIZE_T, 1_HSIZE_T, 1_HSIZE_T, 4_HSIZE_T])) count = count + 1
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

    if (integer_1d_dataset_value("/records/record_000001/step", -1) /= 4) count = count + 1
    final_record_generated = real64_grid_dataset_sum("/records/record_000001/grid_accumulation/generated_count")
    if (abs(final_record_generated - 3.0_dp) > 1.0e-9_dp) count = count + 1
  end function shared_record_failures

  integer function shared_final_failures() result(count)
    integer(HID_T) :: file_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(4)
    integer(HSIZE_T) :: dims1(1)
    integer(HSIZE_T) :: maxdims(4)
    integer(HSIZE_T) :: maxdims1(1)
    integer :: hdferr
    integer :: rank
    real(dp) :: final_generated
    real(dp) :: first_record_generated
    logical :: exists

    count = 0
    inquire (file="build/test-mpi-spatial-runner/output/dust_output.h5", exist=exists)
    if (.not. exists) then
      count = count + 1
      return
    end if
    call h5open_f(hdferr)
    call require_hdf5_ok(hdferr, "h5open_f(shared final)")
    call h5fopen_f("build/test-mpi-spatial-runner/output/dust_output.h5", H5F_ACC_RDONLY_F, file_id, hdferr)
    call require_hdf5_ok(hdferr, "h5fopen_f(shared final)")
    call h5dopen_f(file_id, "/dust_density/n_d", dataset_id, hdferr)
    if (hdferr /= 0) then
      count = count + 1
      call h5fclose_f(file_id, hdferr)
      call h5close_f(hdferr)
      return
    end if
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dget_space_f(shared final)")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_hdf5_ok(hdferr, "h5sget_simple_extent_ndims_f(shared final)")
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
    if (any(dims /= [1_HSIZE_T, 1_HSIZE_T, 1_HSIZE_T, 4_HSIZE_T])) count = count + 1
    call h5sclose_f(space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5sclose_f(shared final)")
    call h5dclose_f(dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dclose_f(shared final)")
    call h5dopen_f(file_id, "/particles/particle_id", dataset_id, hdferr)
    if (hdferr /= 0) then
      count = count + 1
      call h5fclose_f(file_id, hdferr)
      call h5close_f(hdferr)
      return
    end if
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dget_space_f(shared final particles)")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_hdf5_ok(hdferr, "h5sget_simple_extent_ndims_f(shared final particles)")
    dims1 = 0_HSIZE_T
    maxdims1 = 0_HSIZE_T
    call h5sget_simple_extent_dims_f(space_id, dims1, maxdims1, hdferr)
    if (hdferr < 0) then
      count = count + 1
      call h5sclose_f(space_id, hdferr)
      call h5dclose_f(dataset_id, hdferr)
      call h5fclose_f(file_id, hdferr)
      call h5close_f(hdferr)
      return
    end if
    if (rank /= 1) count = count + 1
    if (dims1(1) /= int(expected_particle_count, HSIZE_T)) count = count + 1
    call h5sclose_f(space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5sclose_f(shared final particles)")
    call h5dclose_f(dataset_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dclose_f(shared final particles)")
    call h5dopen_f(file_id, "/particles/status", dataset_id, hdferr)
    if (hdferr /= 0) count = count + 1
    if (hdferr == 0) call h5dclose_f(dataset_id, hdferr)
    call h5fclose_f(file_id, hdferr)
    call require_hdf5_ok(hdferr, "h5fclose_f(shared final)")
    call h5close_f(hdferr)
    call require_hdf5_ok(hdferr, "h5close_f(shared final)")

    first_record_generated = real64_grid_dataset_sum("/records/record_000000/grid_accumulation/generated_count")
    final_generated = real64_grid_dataset_sum("/grid_accumulation/generated_count")
    if (first_record_generated < 0.0_dp) count = count + 1
    if (final_generated < 0.0_dp) count = count + 1
    if (abs(first_record_generated - 0.6_dp) > 1.0e-9_dp) count = count + 1
    if (abs(final_generated - 3.0_dp) > 1.0e-9_dp) count = count + 1
    if (final_generated <= first_record_generated + 0.1_dp) count = count + 1
  end function shared_final_failures

  integer function integer_1d_dataset_value(dataset_path, missing_value) result(value)
    character(len=*), intent(in) :: dataset_path
    integer, intent(in) :: missing_value
    integer(HID_T) :: file_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(1)
    integer(HSIZE_T) :: maxdims(1)
    integer :: hdferr
    integer :: dataset_rank
    integer, allocatable :: values(:)

    value = missing_value
    call h5open_f(hdferr)
    call require_hdf5_ok(hdferr, "h5open_f(integer value)")
    call h5fopen_f("build/test-mpi-spatial-runner/output/dust_output.h5", H5F_ACC_RDONLY_F, file_id, hdferr)
    if (hdferr /= 0) then
      call h5close_f(hdferr)
      return
    end if
    call h5dopen_f(file_id, trim(dataset_path), dataset_id, hdferr)
    if (hdferr /= 0) then
      call h5fclose_f(file_id, hdferr)
      call h5close_f(hdferr)
      return
    end if
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dget_space_f(integer value)")
    call h5sget_simple_extent_ndims_f(space_id, dataset_rank, hdferr)
    call require_hdf5_ok(hdferr, "h5sget_simple_extent_ndims_f(integer value)")
    if (dataset_rank == 1) then
      dims = 0_HSIZE_T
      maxdims = 0_HSIZE_T
      call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
      if (hdferr >= 0 .and. dims(1) > 0_HSIZE_T) then
        allocate (values(int(dims(1))))
        call h5dread_f(dataset_id, H5T_NATIVE_INTEGER, values, dims, hdferr)
        if (hdferr == 0) value = values(1)
      end if
    end if
    call h5sclose_f(space_id, hdferr)
    call h5dclose_f(dataset_id, hdferr)
    call h5fclose_f(file_id, hdferr)
    call h5close_f(hdferr)
  end function integer_1d_dataset_value

  real(dp) function real64_grid_dataset_sum(dataset_path) result(total)
    character(len=*), intent(in) :: dataset_path
    integer(HID_T) :: file_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(4)
    integer(HSIZE_T) :: maxdims(4)
    integer :: hdferr
    integer :: dataset_rank
    real(dp), allocatable :: values(:, :, :, :)

    total = -1.0_dp
    call h5open_f(hdferr)
    call require_hdf5_ok(hdferr, "h5open_f(sum)")
    call h5fopen_f("build/test-mpi-spatial-runner/output/dust_output.h5", H5F_ACC_RDONLY_F, file_id, hdferr)
    if (hdferr /= 0) then
      call h5close_f(hdferr)
      return
    end if
    call h5dopen_f(file_id, trim(dataset_path), dataset_id, hdferr)
    if (hdferr /= 0) then
      call h5fclose_f(file_id, hdferr)
      call h5close_f(hdferr)
      return
    end if
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_hdf5_ok(hdferr, "h5dget_space_f(sum)")
    call h5sget_simple_extent_ndims_f(space_id, dataset_rank, hdferr)
    call require_hdf5_ok(hdferr, "h5sget_simple_extent_ndims_f(sum)")
    if (dataset_rank /= 4) then
      call h5sclose_f(space_id, hdferr)
      call h5dclose_f(dataset_id, hdferr)
      call h5fclose_f(file_id, hdferr)
      call h5close_f(hdferr)
      return
    end if
    dims = 0_HSIZE_T
    maxdims = 0_HSIZE_T
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    if (hdferr < 0) then
      call h5sclose_f(space_id, hdferr)
      call h5dclose_f(dataset_id, hdferr)
      call h5fclose_f(file_id, hdferr)
      call h5close_f(hdferr)
      return
    end if
    allocate (values(int(dims(1)), int(dims(2)), int(dims(3)), int(dims(4))))
    call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, values, dims, hdferr)
    if (hdferr == 0) total = sum(values)
    call h5sclose_f(space_id, hdferr)
    call h5dclose_f(dataset_id, hdferr)
    call h5fclose_f(file_id, hdferr)
    call h5close_f(hdferr)
  end function real64_grid_dataset_sum

#else
  implicit none

  print *, "test_mpi_spatial_runner: skipped; DRIFT_ENABLE_MPI_RUNTIME is disabled."
#endif
end program test_mpi_spatial_runner
