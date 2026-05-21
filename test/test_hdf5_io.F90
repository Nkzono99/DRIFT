program test_hdf5_io
  use drift_config, only: read_drift_config, t_DriftConfig
  use drift_hdf5_io, only: read_field_snapshot_hdf5, write_dust_output_hdf5
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_history, only: append_trajectory_snapshot, initialize_trajectory_history
  use drift_simulator, only: run_configured_simulation
  use drift_simulation_types, only: t_FieldGrid, t_FluxAccumulator, t_TrajectoryHistory
  use test_helpers, only: assert_close, assert_close_vec, assert_equal_int, assert_true, ensure_directory, &
    write_minimal_release_kernel
  use HDF5
  implicit none

  call ensure_directory("build")

  call test_dust_output_write()
  call test_dust_output_without_particle_records()
  call test_runner_default_hdf5_output()
  call test_field_snapshot_read()
  call test_python_field_snapshot_read()
  print *, "test_hdf5_io: all tests passed."

contains

  subroutine test_dust_output_write()
    character(len=*), parameter :: path = "build/test_hdf5_io_dust_output.h5"
    type(t_DustParticle) :: particles(1)
    type(t_FluxAccumulator) :: flux
    type(t_TrajectoryHistory) :: history
    integer(HID_T) :: file_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(2)
    integer(HSIZE_T) :: maxdims(2)
    integer :: hdferr
    integer :: rank

    particles(1)%id = 42
    particles(1)%position = [1.0_dp, 2.0_dp, 3.0_dp]
    particles(1)%velocity = [0.5_dp, 0.0_dp, -0.5_dp]
    particles(1)%radius = 1.0e-6_dp
    particles(1)%mass = 1.0_dp
    particles(1)%weight = 2.0_dp
    particles(1)%source_area = 0.25_dp
    particles(1)%status = 0
    call initialize_trajectory_history(history, 1, 1)
    call append_trajectory_snapshot(history, particles, 1, 0.0_dp, flux)
    call write_dust_output_hdf5( &
      path, particles, 1, history, flux, &
      2.0_dp, 0.0_dp, 0.0_dp, 2.0_dp, 0.0_dp, &
      0.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, &
      [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], &
      [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp] &
    )

    call h5open_f(hdferr)
    call h5fopen_f(path, H5F_ACC_RDONLY_F, file_id, hdferr)
    call assert_equal_int("dust_output h5fopen", hdferr, 0)
    call h5dopen_f(file_id, "/trajectory/x", dataset_id, hdferr)
    call assert_equal_int("dust_output trajectory x", hdferr, 0)
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call assert_equal_int("dust_output trajectory space", hdferr, 0)
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call assert_equal_int("dust_output trajectory rank status", hdferr, 0)
    call assert_equal_int("dust_output trajectory rank", rank, 2)
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call assert_true("dust_output trajectory dims status", hdferr >= 0)
    call assert_equal_int("dust_output trajectory nparticle", int(dims(2)), 1)
    call assert_equal_int("dust_output trajectory nrecord", int(dims(1)), 1)
    call h5sclose_f(space_id, hdferr)
    call h5dclose_f(dataset_id, hdferr)
    call h5dopen_f(file_id, "/particles/source_area", dataset_id, hdferr)
    call assert_equal_int("dust_output particles source_area", hdferr, 0)
    call h5dclose_f(dataset_id, hdferr)
    call h5fclose_f(file_id, hdferr)
    call h5close_f(hdferr)
  end subroutine test_dust_output_write

  subroutine test_dust_output_without_particle_records()
    character(len=*), parameter :: path = "build/test_hdf5_io_dust_output_no_records.h5"
    type(t_DustParticle) :: particles(1)
    type(t_FluxAccumulator) :: flux
    type(t_TrajectoryHistory) :: history
    integer(HID_T) :: file_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(2)
    integer(HSIZE_T) :: maxdims(2)
    integer :: hdferr

    particles(1)%id = 42
    particles(1)%position = [1.0_dp, 2.0_dp, 3.0_dp]
    particles(1)%velocity = [0.5_dp, 0.0_dp, -0.5_dp]
    particles(1)%radius = 1.0e-6_dp
    particles(1)%mass = 1.0_dp
    particles(1)%weight = 2.0_dp
    particles(1)%source_face = 3
    particles(1)%source_area = 0.125_dp
    particles(1)%source_time = 0.25_dp
    particles(1)%flight_time = 0.75_dp
    particles(1)%status = 0
    call write_dust_output_hdf5( &
      path, particles, 1, history, flux, &
      2.0_dp, 0.0_dp, 0.0_dp, 2.0_dp, 0.0_dp, &
      1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, &
      [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], &
      [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp] &
    )

    call h5open_f(hdferr)
    call h5fopen_f(path, H5F_ACC_RDONLY_F, file_id, hdferr)
    call assert_equal_int("dust_output no-record h5fopen", hdferr, 0)

    call h5dopen_f(file_id, "/particles/particle_id", dataset_id, hdferr)
    call assert_equal_int("dust_output no-record particles", hdferr, 0)
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call assert_equal_int("dust_output no-record particles space", hdferr, 0)
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call assert_true("dust_output no-record particles dims status", hdferr >= 0)
    call assert_equal_int("dust_output no-record particle count", int(dims(1)), 1)
    call h5sclose_f(space_id, hdferr)
    call h5dclose_f(dataset_id, hdferr)

    call h5dopen_f(file_id, "/particles/source_area", dataset_id, hdferr)
    call assert_equal_int("dust_output no-record source_area", hdferr, 0)
    call h5dclose_f(dataset_id, hdferr)

    call h5dopen_f(file_id, "/trajectory/x", dataset_id, hdferr)
    call assert_equal_int("dust_output no-record trajectory x", hdferr, 0)
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call assert_equal_int("dust_output no-record trajectory space", hdferr, 0)
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call assert_true("dust_output no-record trajectory dims status", hdferr >= 0)
    call assert_equal_int("dust_output no-record trajectory nparticle", int(dims(2)), 1)
    call assert_equal_int("dust_output no-record trajectory nrecord", int(dims(1)), 1)
    call h5sclose_f(space_id, hdferr)
    call h5dclose_f(dataset_id, hdferr)
    call h5fclose_f(file_id, hdferr)
    call h5close_f(hdferr)
  end subroutine test_dust_output_without_particle_records

  subroutine test_runner_default_hdf5_output()
    character(len=*), parameter :: config_path = "build/test_hdf5_default_output.toml"
    character(len=*), parameter :: output_hdf5 = "build/test-hdf5-default-output/dust_output.h5"
    character(len=*), parameter :: output_csv = "build/test-hdf5-default-output/dust_trajectories.csv"
    character(len=*), parameter :: release_path = "build/test_hdf5_default_release.h5"
    type(t_DriftConfig) :: config
    integer :: unit
    integer :: hdferr
    integer(HID_T) :: file_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(1)
    integer(HSIZE_T) :: maxdims(1)
    logical :: exists

    call execute_command_line("rm -rf build/test-hdf5-default-output")
    call write_minimal_release_kernel(release_path, [0.0_dp, 0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp, 1.0_dp], 0.0_dp, 0.0_dp)
    open (newunit=unit, file=config_path, status="replace", action="write")
    write (unit, "(A)") "[time]"
    write (unit, "(A)") "dt = 0.1"
    write (unit, "(A)") "max_steps = 1"
    write (unit, "(A)") "output_interval = 1"
    write (unit, "(A)") "[forces]"
    write (unit, "(A)") "gravity = false"
    write (unit, "(A)") "[dust]"
    write (unit, "(A)") "mass = 1.0"
    write (unit, "(A)") "charge = 0.0"
    write (unit, "(A)") "[source]"
    write (unit, "(A)") "flux = 1.0"
    write (unit, "(A)") "macro_particles_per_step = 1"
    write (unit, "(A)") "end_step = 0"
    write (unit, "(A)") "release_kernels = """//release_path//""""
    write (unit, "(A)") "[domain]"
    write (unit, "(A)") "lower = [-1.0, -1.0, -1.0]"
    write (unit, "(A)") "upper = [1.0, 1.0, 1.0]"
    write (unit, "(A)") "[output]"
    write (unit, "(A)") "directory = ""build/test-hdf5-default-output"""
    write (unit, "(A)") "grid_shape = [1, 1, 1]"
    close (unit)

    call read_drift_config(config_path, config)
    call run_configured_simulation(config)
    call run_configured_simulation(config)

    inquire (file=output_hdf5, exist=exists)
    call assert_true("default HDF5 output exists", exists)
    inquire (file=output_csv, exist=exists)
    call assert_true("default HDF5 output skips CSV", .not. exists)

    call h5open_f(hdferr)
    call h5fopen_f(output_hdf5, H5F_ACC_RDONLY_F, file_id, hdferr)
    call assert_equal_int("default HDF5 h5fopen", hdferr, 0)
    call h5dopen_f(file_id, "/trajectory/record_count", dataset_id, hdferr)
    call assert_equal_int("default HDF5 record_count open", hdferr, 0)
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call assert_equal_int("default HDF5 record_count space", hdferr, 0)
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call assert_true("default HDF5 record_count dims status", hdferr >= 0)
    call assert_equal_int("default HDF5 final snapshot record count", int(dims(1)), 1)
    call h5sclose_f(space_id, hdferr)
    call h5dclose_f(dataset_id, hdferr)
    call h5dopen_f(file_id, "/grid_accumulation/generated_count", dataset_id, hdferr)
    call assert_equal_int("default HDF5 grid accumulation open", hdferr, 0)
    call h5dclose_f(dataset_id, hdferr)
    call h5dopen_f(file_id, "/records/record_000000/step", dataset_id, hdferr)
    call assert_equal_int("default HDF5 streamed record step open", hdferr, 0)
    call h5dclose_f(dataset_id, hdferr)
    call h5fclose_f(file_id, hdferr)
    call h5close_f(hdferr)
  end subroutine test_runner_default_hdf5_output

  subroutine test_field_snapshot_read()
    character(len=*), parameter :: path = "build/test_hdf5_io_field_snapshot.h5"
    type(t_FieldGrid) :: field_grid
    real(dp) :: x(2)
    real(dp) :: y(3)
    real(dp) :: z(2)
    real(dp) :: ex(2, 3, 2)
    real(dp) :: ey(2, 3, 2)
    real(dp) :: ez(2, 3, 2)
    integer :: i
    integer :: j
    integer :: k
    integer :: cell

    x = [0.0_dp, 1.5_dp]
    y = [-1.0_dp, 0.0_dp, 1.0_dp]
    z = [10.0_dp, 12.0_dp]
    do k = 1, size(z)
      do j = 1, size(y)
        do i = 1, size(x)
          ex(i, j, k) = 100.0_dp * i + 10.0_dp * j + real(k, dp)
          ey(i, j, k) = ex(i, j, k) + 1000.0_dp
          ez(i, j, k) = ex(i, j, k) + 2000.0_dp
        end do
      end do
    end do

    call write_field_snapshot_file(path, x, y, z, ex, ey, ez)
    call read_field_snapshot_hdf5(path, field_grid)

    call assert_true("field snapshot enabled", field_grid%enabled)
    call assert_equal_int("field nx", field_grid%shape(1), size(x))
    call assert_equal_int("field ny", field_grid%shape(2), size(y))
    call assert_equal_int("field nz", field_grid%shape(3), size(z))
    call assert_close_vec("field lower", field_grid%lower, [x(1), y(1), z(1)])
    call assert_close_vec("field spacing", field_grid%spacing, [x(2) - x(1), y(2) - y(1), z(2) - z(1)])
    call assert_close_vec("field Ex default offset", field_grid%electric_x_offset, [0.0_dp, 0.0_dp, 0.0_dp])
    call assert_close_vec("field Ey default offset", field_grid%electric_y_offset, [0.0_dp, 0.0_dp, 0.0_dp])
    call assert_close_vec("field Ez default offset", field_grid%electric_z_offset, [0.0_dp, 0.0_dp, 0.0_dp])

    i = 2
    j = 3
    k = 2
    cell = i + (j - 1) * field_grid%shape(1) + (k - 1) * field_grid%shape(1) * field_grid%shape(2)
    call assert_close("field Ex flattened", field_grid%electric_x(cell), ex(i, j, k))
    call assert_close("field Ey flattened", field_grid%electric_y(cell), ey(i, j, k))
    call assert_close("field Ez flattened", field_grid%electric_z(cell), ez(i, j, k))
  end subroutine test_field_snapshot_read

  subroutine test_python_field_snapshot_read()
    character(len=*), parameter :: script_path = "build/test_hdf5_io_python_field.py"
    character(len=*), parameter :: field_path = "build/test_hdf5_io_python_field_snapshot.h5"
    type(t_FieldGrid) :: field_grid
    integer :: unit
    integer :: exitstat
    integer :: i
    integer :: j
    integer :: k
    integer :: cell
    real(dp) :: expected

    open (newunit=unit, file=script_path, status="replace", action="write")
    write (unit, "(A)") "import h5py"
    write (unit, "(A)") "import numpy as np"
    write (unit, "(A)") "path = 'build/test_hdf5_io_python_field_snapshot.h5'"
    write (unit, "(A)") "x = np.array([0.0, 1.0], dtype=np.float64)"
    write (unit, "(A)") "y = np.array([10.0, 20.0, 30.0], dtype=np.float64)"
    write (unit, "(A)") "z = np.array([-1.0, 0.0, 1.0, 2.0], dtype=np.float64)"
    write (unit, "(A)") "ex = np.zeros((x.size, y.size, z.size), dtype=np.float64)"
    write (unit, "(A)") "ey = np.zeros_like(ex)"
    write (unit, "(A)") "ez = np.zeros_like(ex)"
    write (unit, "(A)") "for i in range(x.size):"
    write (unit, "(A)") "    for j in range(y.size):"
    write (unit, "(A)") "        for k in range(z.size):"
    write (unit, "(A)") "            ex[i, j, k] = 100.0 * (i + 1) + 10.0 * (j + 1) + (k + 1)"
    write (unit, "(A)") "            ey[i, j, k] = ex[i, j, k] + 1000.0"
    write (unit, "(A)") "            ez[i, j, k] = ex[i, j, k] + 2000.0"
    write (unit, "(A)") "with h5py.File(path, 'w') as f:"
    write (unit, "(A)") "    g = f.create_group('grid')"
    write (unit, "(A)") "    g.create_dataset('x', data=x)"
    write (unit, "(A)") "    g.create_dataset('y', data=y)"
    write (unit, "(A)") "    g.create_dataset('z', data=z)"
    write (unit, "(A)") "    g.create_dataset('Ex', data=ex)"
    write (unit, "(A)") "    g.create_dataset('Ey', data=ey)"
    write (unit, "(A)") "    g.create_dataset('Ez', data=ez)"
    write (unit, "(A)") "    g.attrs['Ex_offset'] = np.array([0.5, 0.0, 0.0], dtype=np.float64)"
    write (unit, "(A)") "    g.attrs['Ey_offset'] = np.array([0.0, 5.0, 0.0], dtype=np.float64)"
    write (unit, "(A)") "    g.attrs['Ez_offset'] = np.array([0.0, 0.0, 0.5], dtype=np.float64)"
    close (unit)

    if (len_trim(python_executable()) == 0) then
      print *, "test_hdf5_io: skipped Python-created field_snapshot check."
      return
    end if

    call execute_command_line(trim(python_executable())//" "//script_path, exitstat=exitstat)
    if (exitstat /= 0) then
      print *, "test_hdf5_io: skipped Python-created field_snapshot check."
      return
    end if

    call read_field_snapshot_hdf5(field_path, field_grid)
    call assert_true("python field snapshot enabled", field_grid%enabled)
    call assert_equal_int("python field nx", field_grid%shape(1), 2)
    call assert_equal_int("python field ny", field_grid%shape(2), 3)
    call assert_equal_int("python field nz", field_grid%shape(3), 4)
    call assert_close_vec("python field lower", field_grid%lower, [0.0_dp, 10.0_dp, -1.0_dp])
    call assert_close_vec("python field spacing", field_grid%spacing, [1.0_dp, 10.0_dp, 1.0_dp])
    call assert_close_vec("python field Ex offset", field_grid%electric_x_offset, [0.5_dp, 0.0_dp, 0.0_dp])
    call assert_close_vec("python field Ey offset", field_grid%electric_y_offset, [0.0_dp, 5.0_dp, 0.0_dp])
    call assert_close_vec("python field Ez offset", field_grid%electric_z_offset, [0.0_dp, 0.0_dp, 0.5_dp])

    i = 2
    j = 3
    k = 4
    expected = 100.0_dp * i + 10.0_dp * j + real(k, dp)
    cell = i + (j - 1) * field_grid%shape(1) + (k - 1) * field_grid%shape(1) * field_grid%shape(2)
    call assert_close("python field Ex flattened", field_grid%electric_x(cell), expected)
    call assert_close("python field Ey flattened", field_grid%electric_y(cell), expected + 1000.0_dp)
    call assert_close("python field Ez flattened", field_grid%electric_z(cell), expected + 2000.0_dp)
    call test_runner_field_snapshot_input(field_path)
    call test_runner_direct_hdf5_products()
  end subroutine test_python_field_snapshot_read

  character(len=256) function python_executable() result(command)
    logical :: exists

    command = ""
    inquire (file=".venv/bin/python", exist=exists)
    if (exists) then
      command = ".venv/bin/python"
      return
    end if
    inquire (file="/usr/bin/python3", exist=exists)
    if (exists) then
      command = "/usr/bin/python3"
      return
    end if
    inquire (file="/usr/bin/python", exist=exists)
    if (exists) command = "/usr/bin/python"
  end function python_executable

  subroutine test_runner_field_snapshot_input(field_snapshot)
    character(len=*), intent(in) :: field_snapshot
    character(len=*), parameter :: config_path = "build/test_hdf5_io_runner.toml"
    character(len=*), parameter :: output_path = "build/test-hdf5-runner-output/dust_trajectories.csv"
    character(len=*), parameter :: release_path = "build/test_hdf5_io_runner_release.h5"
    type(t_DriftConfig) :: config
    integer :: unit
    integer :: ios
    integer :: row_particle_id
    integer :: row_step
    integer :: row_cell_id
    integer :: row_source_face
    integer :: row_size_bin
    integer :: row_status
    real(dp) :: row_time
    real(dp) :: row_x
    real(dp) :: row_y
    real(dp) :: row_z
    real(dp) :: row_vx
    real(dp) :: row_vy
    real(dp) :: row_vz
    real(dp) :: row_charge
    real(dp) :: row_psi
    real(dp) :: row_weight
    real(dp) :: row_radius
    real(dp) :: row_mass
    real(dp) :: row_source_time
    character(len=1024) :: line
    logical :: found_step

    call write_minimal_release_kernel( &
      release_path, [0.0_dp, 10.0_dp, -1.0_dp], [0.0_dp, 0.0_dp, 1.0_dp], 0.0_dp, 1.0_dp &
    )
    open (newunit=unit, file=config_path, status="replace", action="write")
    write (unit, "(A)") "[time]"
    write (unit, "(A)") "dt = 1.0"
    write (unit, "(A)") "max_steps = 1"
    write (unit, "(A)") "output_interval = 1"
    write (unit, "(A)") "[fields]"
    write (unit, "(A)") "field_snapshot = """//trim(field_snapshot)//""""
    write (unit, "(A)") "magnetic = [0.0, 0.0, 0.0]"
    write (unit, "(A)") "[forces]"
    write (unit, "(A)") "gravity = [0.0, 0.0, 0.0]"
    write (unit, "(A)") "[dust]"
    write (unit, "(A)") "mass = 1.0"
    write (unit, "(A)") "charge = 1.0"
    write (unit, "(A)") "[source]"
    write (unit, "(A)") "flux = 1.0"
    write (unit, "(A)") "macro_particles_per_step = 1"
    write (unit, "(A)") "end_step = 0"
    write (unit, "(A)") "release_kernels = """//release_path//""""
    write (unit, "(A)") "[output]"
    write (unit, "(A)") "directory = ""build/test-hdf5-runner-output"""
    write (unit, "(A)") "raw_csv = true"
    close (unit)

    call read_drift_config(config_path, config)
    call run_configured_simulation(config)

    found_step = .false.
    open (newunit=unit, file=output_path, status="old", action="read")
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (index(line, "particle_id") > 0) cycle
      read (line, *, iostat=ios) row_particle_id, row_step, row_time, &
        row_x, row_y, row_z, row_vx, row_vy, row_vz, row_charge, row_psi, row_cell_id, &
        row_weight, row_radius, row_mass, row_source_time, row_source_face, row_size_bin, row_status
      if (ios == 0 .and. row_step == 1) then
        found_step = .true.
        call assert_close("runner HDF5 field vx", row_vx, 111.0_dp)
        call assert_close("runner HDF5 field vy", row_vy, 1111.0_dp)
        call assert_close("runner HDF5 field vz", row_vz, 2111.0_dp)
      end if
    end do
    close (unit)
    call assert_true("runner wrote HDF5 field step", found_step)
  end subroutine test_runner_field_snapshot_input

  subroutine test_runner_direct_hdf5_products()
    character(len=*), parameter :: script_path = "build/test_hdf5_io_direct_products.py"
    character(len=*), parameter :: config_path = "build/test_hdf5_io_direct_products.toml"
    character(len=*), parameter :: output_hdf5 = "build/test-hdf5-direct-products/output/dust_output.h5"
    character(len=*), parameter :: output_csv = "build/test-hdf5-direct-products/raw/dust_trajectories.csv"
    character(len=*), parameter :: generated_csv = "build/test-hdf5-direct-products/raw/generated_dust.csv"
    type(t_DriftConfig) :: config
    integer :: unit
    integer :: ios
    integer :: exitstat
    integer :: row_particle_id
    integer :: row_step
    integer :: row_cell_id
    integer :: row_source_face
    integer :: row_size_bin
    integer :: row_status
    real(dp) :: row_time
    real(dp) :: row_x
    real(dp) :: row_y
    real(dp) :: row_z
    real(dp) :: row_vx
    real(dp) :: row_vy
    real(dp) :: row_vz
    real(dp) :: row_charge
    real(dp) :: row_psi
    real(dp) :: row_weight
    real(dp) :: row_radius
    real(dp) :: row_mass
    real(dp) :: row_source_time
    real(dp) :: row_source_area
    real(dp) :: row_generated_count
    real(dp) :: row_generated_flux
    character(len=1024) :: line
    logical :: found_step
    logical :: exists

    open (newunit=unit, file=script_path, status="replace", action="write")
    write (unit, "(A)") "from pathlib import Path"
    write (unit, "(A)") "import h5py"
    write (unit, "(A)") "import numpy as np"
    write (unit, "(A)") "root = Path('build/test-hdf5-direct-products')"
    write (unit, "(A)") "(root / 'raw').mkdir(parents=True, exist_ok=True)"
    write (unit, "(A)") "(root / 'output').mkdir(parents=True, exist_ok=True)"
    write (unit, "(A)") "field = root / 'field_snapshot.h5'"
    write (unit, "(A)") "release = root / 'release_kernels.h5'"
    write (unit, "(A)") "charging = root / 'charging_lut.h5'"
    write (unit, "(A)") "with h5py.File(field, 'w') as f:"
    write (unit, "(A)") "    g = f.create_group('grid')"
    write (unit, "(A)") "    g.create_dataset('x', data=np.array([-0.5, 0.5], dtype=np.float64))"
    write (unit, "(A)") "    g.create_dataset('y', data=np.array([-0.5, 0.5], dtype=np.float64))"
    write (unit, "(A)") "    g.create_dataset('z', data=np.array([0.0, 1.0], dtype=np.float64))"
    write (unit, "(A)") "    shape = (2, 2, 2)"
    write (unit, "(A)") "    g.create_dataset('Ex', data=np.zeros(shape, dtype=np.float64))"
    write (unit, "(A)") "    g.create_dataset('Ey', data=np.zeros(shape, dtype=np.float64))"
    write (unit, "(A)") "    g.create_dataset('Ez', data=np.zeros(shape, dtype=np.float64))"
    write (unit, "(A)") "    s = f.create_group('surface')"
    write (unit, "(A)") "    s.create_dataset('vertices', data=np.array([[0.0,0.0,0.0],[0.2,0.0,0.0],[0.0,0.2,0.0]], dtype=np.float64))"
    write (unit, "(A)") "    s.create_dataset('faces', data=np.array([[0, 1, 2]], dtype=np.int32))"
    write (unit, "(A)") "    s.create_dataset('face_center', data=np.array([[0.05, 0.05, 0.0]], dtype=np.float64))"
    write (unit, "(A)") "    s.create_dataset('face_area', data=np.array([0.02], dtype=np.float64))"
    write (unit, "(A)") "    s.create_dataset('face_normal', data=np.array([[0.0, 0.0, 1.0]], dtype=np.float64))"
    write (unit, "(A)") "    s.create_dataset('surface_charge_density', data=np.array([0.0], dtype=np.float64))"
    write (unit, "(A)") "    s.create_dataset('illumination_flag', data=np.array([1], dtype=np.int32))"
    write (unit, "(A)") "    s.create_dataset('solar_incidence_angle', data=np.array([0.0], dtype=np.float64))"
    write (unit, "(A)") "with h5py.File(release, 'w') as f:"
    write (unit, "(A)") "    r = f.create_group('release')"
    write (unit, "(A)") "    r.create_dataset('face_id', data=np.array([0], dtype=np.int32))"
    write (unit, "(A)") "    r.create_dataset('source_position', data=np.array([[0.05, 0.05, 0.0]], dtype=np.float64))"
    write (unit, "(A)") "    r.create_dataset('source_normal', data=np.array([[0.0, 0.0, 1.0]], dtype=np.float64))"
    write (unit, "(A)") "    r.create_dataset('source_area', data=np.array([0.02], dtype=np.float64))"
    write (unit, "(A)") "    r.create_dataset('size_bin', data=np.array([0], dtype=np.int32))"
    write (unit, "(A)") "    r.create_dataset('J_emit', data=np.array([[1.0]], dtype=np.float64))"
    write (unit, "(A)") "    r.create_dataset('source_weight', data=np.array([[1.0]], dtype=np.float64))"
    write (unit, "(A)") "    r.create_dataset('launch_height', data=np.array([[0.05]], dtype=np.float64))"
    write (unit, "(A)") "    r.create_dataset('radius', data=np.array([2.0e-6], dtype=np.float64))"
    write (unit, "(A)") "    reps = f.create_group('representatives')"
    write (unit, "(A)") "    reps.create_dataset('representative_id', data=np.array([0], dtype=np.int32))"
    write (unit, "(A)") "    reps.create_dataset('face_id', data=np.array([0], dtype=np.int32))"
    write (unit, "(A)") "    v = reps.create_group('velocity')"
    write (unit, "(A)") "    v.create_dataset('value', data=np.array([[0.0]], dtype=np.float64))"
    write (unit, "(A)") "    q = reps.create_group('charge')"
    write (unit, "(A)") "    q.create_dataset('value', data=np.array([[1.0e-15]], dtype=np.float64))"
    write (unit, "(A)") "    reps.create_group('direction').attrs['representation'] = 'surface_normal'"
    write (unit, "(A)") "    a = f.create_group('assignment')"
    write (unit, "(A)") "    a.create_dataset('face_id', data=np.array([0], dtype=np.int32))"
    write (unit, "(A)") "    a.create_dataset('representative_id', data=np.array([0], dtype=np.int32))"
    write (unit, "(A)") "    a.create_dataset('rank', data=np.array([0], dtype=np.int32))"
    write (unit, "(A)") "    a.create_dataset('weight', data=np.array([1.0], dtype=np.float64))"
    write (unit, "(A)") "    a.create_dataset('distance', data=np.array([0.0], dtype=np.float64))"
    write (unit, "(A)") "with h5py.File(charging, 'w') as f:"
    write (unit, "(A)") "    c = f.create_group('charging_lut')"
    write (unit, "(A)") "    nnode = 8"
    write (unit, "(A)") "    c.create_dataset('psi_grid', data=np.array([-1.0, 0.0, 1.0], dtype=np.float64))"
    write (unit, "(A)") "    c.create_dataset('j_e', data=np.zeros((nnode, 3), dtype=np.float64))"
    write (unit, "(A)") "    c.create_dataset('j_i', data=np.zeros((nnode, 3), dtype=np.float64))"
    write (unit, "(A)") "    c.create_dataset('psi_eq', data=np.zeros((nnode, 1), dtype=np.float64))"
    write (unit, "(A)") "    c.create_dataset('tau_Q', data=np.ones((nnode, 1), dtype=np.float64))"
    close (unit)

    call execute_command_line(trim(python_executable())//" "//script_path, exitstat=exitstat)
    if (exitstat /= 0) then
      print *, "test_hdf5_io: skipped direct HDF5 product runner check."
      return
    end if

    open (newunit=unit, file=config_path, status="replace", action="write")
    write (unit, "(A)") "[run]"
    write (unit, "(A)") "n_particles = 2"
    write (unit, "(A)") "random_seed = 11"
    write (unit, "(A)") "[time]"
    write (unit, "(A)") "dt = 0.1"
    write (unit, "(A)") "max_steps = 1"
    write (unit, "(A)") "output_interval = 1"
    write (unit, "(A)") "[output]"
    write (unit, "(A)") "directory = ""build/test-hdf5-direct-products/raw"""
    write (unit, "(A)") "raw_csv = true"
    write (unit, "(A)") "hdf5 = """//output_hdf5//""""
    write (unit, "(A)") "[fields]"
    write (unit, "(A)") "field_snapshot = ""build/test-hdf5-direct-products/field_snapshot.h5"""
    write (unit, "(A)") "[forces]"
    write (unit, "(A)") "gravity = false"
    write (unit, "(A)") "[dust]"
    write (unit, "(A)") "radius = 9.0e-6"
    write (unit, "(A)") "density = 3000.0"
    write (unit, "(A)") "mass = 1.0"
    write (unit, "(A)") "charge = 5.0e-15"
    write (unit, "(A)") "[source]"
    write (unit, "(A)") "release_kernels = ""build/test-hdf5-direct-products/release_kernels.h5"""
    write (unit, "(A)") "flux = 1.0"
    write (unit, "(A)") "macro_particles_per_step = 2"
    write (unit, "(A)") "end_step = 0"
    write (unit, "(A)") "[charging]"
    write (unit, "(A)") "mode = ""equilibrium"""
    write (unit, "(A)") "charging_lut = ""build/test-hdf5-direct-products/charging_lut.h5"""
    write (unit, "(A)") "[domain]"
    write (unit, "(A)") "lower = [-1.0, -1.0, -1.0]"
    write (unit, "(A)") "upper = [1.0, 1.0, 1.0]"
    write (unit, "(A)") "[collision]"
    write (unit, "(A)") "mode = ""stick"""
    write (unit, "(A)") "[output]"
    write (unit, "(A)") "grid_shape = [2, 2, 2]"
    close (unit)

    call read_drift_config(config_path, config)
    call run_configured_simulation(config)

    inquire (file=output_hdf5, exist=exists)
    call assert_true("direct HDF5 runner writes dust_output", exists)
    open (newunit=unit, file=script_path, status="replace", action="write")
    write (unit, "(A)") "import h5py"
    write (unit, "(A)") "import numpy as np"
    write (unit, "(A)") "with h5py.File('"//output_hdf5//"', 'r') as f:"
    write (unit, "(A)") "    area = f['particles/source_area'][...]"
    write (unit, "(A)") "    assert area.shape == (2,), area.shape"
    write (unit, "(A)") "    assert np.allclose(area, 0.02), area"
    close (unit)
    call execute_command_line(trim(python_executable())//" "//script_path, exitstat=exitstat)
    call assert_equal_int("direct HDF5 source_area dataset", exitstat, 0)

    found_step = .false.
    open (newunit=unit, file=output_csv, status="old", action="read")
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (index(line, "particle_id") > 0) cycle
      read (line, *, iostat=ios) row_particle_id, row_step, row_time, &
        row_x, row_y, row_z, row_vx, row_vy, row_vz, row_charge, row_psi, row_cell_id, &
        row_weight, row_radius, row_mass, row_source_time, row_source_face, row_size_bin, row_status
      if (ios == 0 .and. row_step == 1) then
        found_step = .true.
        call assert_equal_int("direct HDF5 release source face", row_source_face, 0)
        call assert_equal_int("direct HDF5 release size bin", row_size_bin, 0)
        call assert_close("direct HDF5 release radius", row_radius, 2.0e-6_dp)
        call assert_close("direct HDF5 charging equilibrium", row_charge, 0.0_dp)
      end if
    end do
    close (unit)
    call assert_true("direct HDF5 runner wrote step", found_step)

    found_step = .false.
    open (newunit=unit, file=generated_csv, status="old", action="read")
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (index(line, "source_face") > 0) cycle
      read (line, *, iostat=ios) row_source_face, row_size_bin, row_source_area, row_generated_count, row_generated_flux
      if (ios == 0) then
        found_step = .true.
        call assert_close("direct HDF5 generated source_area", row_source_area, 0.02_dp)
        call assert_close("direct HDF5 generated flux denominator", row_generated_flux, row_generated_count / row_source_area)
      end if
    end do
    close (unit)
    call assert_true("direct HDF5 generated source_area row", found_step)
  end subroutine test_runner_direct_hdf5_products

  subroutine write_field_snapshot_file(path, x, y, z, ex, ey, ez)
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
    call require_hdf5_ok(hdferr, "h5fcreate_f")
    call h5gcreate_f(file_id, "grid", group_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gcreate_f")
    call write_real64_1d_dataset(group_id, "x", x)
    call write_real64_1d_dataset(group_id, "y", y)
    call write_real64_1d_dataset(group_id, "z", z)
    call write_real64_3d_dataset(group_id, "Ex", ex)
    call write_real64_3d_dataset(group_id, "Ey", ey)
    call write_real64_3d_dataset(group_id, "Ez", ez)
    call h5gclose_f(group_id, hdferr)
    call require_hdf5_ok(hdferr, "h5gclose_f")
    call h5fclose_f(file_id, hdferr)
    call require_hdf5_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_hdf5_ok(hdferr, "h5close_f")
  end subroutine write_field_snapshot_file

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
      print *, "HDF5 test failure: ", trim(context)
      error stop 1
    end if
  end subroutine require_hdf5_ok
end program test_hdf5_io
