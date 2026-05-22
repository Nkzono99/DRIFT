program test_hdf5_io
  use drift_config, only: read_drift_config, t_DriftConfig
  use drift_domain_decomposition, only: initialize_spatial_decomposition, initialize_spatial_decomposition_from_bounds, &
    t_SpatialDecomposition
  use drift_hdf5_io, only: read_field_snapshot_hdf5, read_field_snapshot_hdf5_spatial, &
    read_charging_lut_table_hdf5_spatial, read_field_snapshot_metadata_hdf5, read_release_kernel_sampler_hdf5, &
    write_dust_output_hdf5
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_history, only: append_trajectory_snapshot, initialize_trajectory_history
  use drift_simulator, only: run_configured_simulation
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator, t_LaunchTable, t_TrajectoryHistory
  use drift_spatial_grid_slices, only: slice_field_grid_spatial
  use test_helpers, only: assert_close, assert_close_vec, assert_equal_int, assert_true, ensure_directory, &
    require_hdf5_ok, write_field_snapshot_file, write_minimal_release_kernel
  use HDF5
  implicit none

  call ensure_directory("build")

  call test_dust_output_write()
  call test_dust_output_without_particle_records()
  call test_dust_output_zero_trajectory_records()
  call test_runner_default_hdf5_output()
  call test_field_snapshot_read()
  call test_field_snapshot_metadata_and_spatial_read()
  call test_spatial_charging_lut_read()
  call test_python_field_snapshot_read()
  call test_zero_face_release_kernel_read()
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
    real(dp) :: escape_boundary_count(6)
    real(dp) :: escape_boundary_charge(6)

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
    escape_boundary_count = 0.0_dp
    escape_boundary_charge = 0.0_dp
    call write_dust_output_hdf5( &
      path, particles, 1, history, flux, &
      2.0_dp, 0.0_dp, 0.0_dp, 2.0_dp, 0.0_dp, &
      0.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, &
      escape_boundary_count, escape_boundary_charge &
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
    logical :: exists
    real(dp) :: escape_boundary_count(6)
    real(dp) :: escape_boundary_charge(6)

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
    escape_boundary_count = 0.0_dp
    escape_boundary_charge = 0.0_dp
    call write_dust_output_hdf5( &
      path, particles, 1, history, flux, &
      2.0_dp, 0.0_dp, 0.0_dp, 2.0_dp, 0.0_dp, &
      1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, &
      escape_boundary_count, escape_boundary_charge &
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

    call h5lexists_f(file_id, "/trajectory", exists, hdferr)
    call assert_equal_int("dust_output no-record trajectory link check", hdferr, 0)
    call assert_true("dust_output no-record omits trajectory", .not. exists)
    call h5fclose_f(file_id, hdferr)
    call h5close_f(hdferr)
  end subroutine test_dust_output_without_particle_records

  subroutine test_dust_output_zero_trajectory_records()
    character(len=*), parameter :: path = "build/test_hdf5_io_dust_output_zero_trajectory_records.h5"
    type(t_DustParticle) :: particles(1)
    type(t_FluxAccumulator) :: flux
    type(t_TrajectoryHistory) :: history
    integer(HID_T) :: file_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims1(1)
    integer(HSIZE_T) :: maxdims1(1)
    integer(HSIZE_T) :: dims2(2)
    integer(HSIZE_T) :: maxdims2(2)
    integer :: hdferr
    integer :: record_count(1)
    real(dp) :: escape_boundary_count(6)
    real(dp) :: escape_boundary_charge(6)

    particles(1)%id = 42
    particles(1)%position = [1.0_dp, 2.0_dp, 3.0_dp]
    particles(1)%velocity = [0.5_dp, 0.0_dp, -0.5_dp]
    particles(1)%radius = 1.0e-6_dp
    particles(1)%mass = 1.0_dp
    particles(1)%weight = 2.0_dp
    particles(1)%source_area = 0.25_dp
    particles(1)%status = 0
    call initialize_trajectory_history(history, 1, 1)
    escape_boundary_count = 0.0_dp
    escape_boundary_charge = 0.0_dp
    call write_dust_output_hdf5( &
      path, particles, 1, history, flux, &
      2.0_dp, 0.0_dp, 0.0_dp, 2.0_dp, 0.0_dp, &
      0.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, &
      escape_boundary_count, escape_boundary_charge &
    )

    call h5open_f(hdferr)
    call h5fopen_f(path, H5F_ACC_RDONLY_F, file_id, hdferr)
    call assert_equal_int("dust_output zero trajectory h5fopen", hdferr, 0)
    call h5dopen_f(file_id, "/trajectory/record_count", dataset_id, hdferr)
    call assert_equal_int("dust_output zero trajectory record_count", hdferr, 0)
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call assert_equal_int("dust_output zero trajectory record_count space", hdferr, 0)
    call h5sget_simple_extent_dims_f(space_id, dims1, maxdims1, hdferr)
    call assert_true("dust_output zero trajectory record_count dims status", hdferr >= 0)
    call assert_equal_int("dust_output zero trajectory record_count length", int(dims1(1)), 1)
    call h5dread_f(dataset_id, H5T_NATIVE_INTEGER, record_count, dims1, hdferr)
    call assert_equal_int("dust_output zero trajectory record_count read", hdferr, 0)
    call assert_equal_int("dust_output zero trajectory preserves zero count", record_count(1), 0)
    call h5sclose_f(space_id, hdferr)
    call h5dclose_f(dataset_id, hdferr)

    call h5dopen_f(file_id, "/trajectory/x", dataset_id, hdferr)
    call assert_equal_int("dust_output zero trajectory x", hdferr, 0)
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call assert_equal_int("dust_output zero trajectory x space", hdferr, 0)
    call h5sget_simple_extent_dims_f(space_id, dims2, maxdims2, hdferr)
    call assert_true("dust_output zero trajectory x dims status", hdferr >= 0)
    call assert_equal_int("dust_output zero trajectory x nparticle", int(dims2(2)), 1)
    call assert_equal_int("dust_output zero trajectory x padded nrecord", int(dims2(1)), 1)
    call h5sclose_f(space_id, hdferr)
    call h5dclose_f(dataset_id, hdferr)
    call h5fclose_f(file_id, hdferr)
    call h5close_f(hdferr)
  end subroutine test_dust_output_zero_trajectory_records

  subroutine test_runner_default_hdf5_output()
    character(len=*), parameter :: config_path = "build/test_hdf5_default_output.toml"
    character(len=*), parameter :: output_hdf5 = "build/test-hdf5-default-output/dust_output.h5"
    character(len=*), parameter :: release_path = "build/test_hdf5_default_release.h5"
    type(t_DriftConfig) :: config
    integer :: unit
    integer :: hdferr
    integer(HID_T) :: file_id
    integer(HID_T) :: dataset_id
    logical :: exists
    real(dp) :: source_position(3)
    real(dp) :: source_normal(3)

    call execute_command_line("rm -rf build/test-hdf5-default-output")
    source_position = [0.0_dp, 0.0_dp, 0.0_dp]
    source_normal = [0.0_dp, 0.0_dp, 1.0_dp]
    call write_minimal_release_kernel(release_path, source_position, source_normal, 0.0_dp, 0.0_dp)
    open (newunit=unit, file=config_path, status="replace", action="write")
    write (unit, "(A)") "[time]"
    write (unit, "(A)") "dt = 0.1"
    write (unit, "(A)") "max_steps = 1"
    write (unit, "(A)") "output_interval = 1"
    write (unit, "(A)") "[forces]"
    write (unit, "(A)") "gravity = false"
    write (unit, "(A)") "[dust]"
    write (unit, "(A)") "density = 3000.0"
    write (unit, "(A)") "[source]"
    write (unit, "(A)") "scale = 1.0"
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

    call h5open_f(hdferr)
    call h5fopen_f(output_hdf5, H5F_ACC_RDONLY_F, file_id, hdferr)
    call assert_equal_int("default HDF5 h5fopen", hdferr, 0)
    call h5lexists_f(file_id, "/trajectory", exists, hdferr)
    call assert_equal_int("default HDF5 trajectory link check", hdferr, 0)
    call assert_true("default HDF5 omits trajectory", .not. exists)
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

  subroutine test_field_snapshot_metadata_and_spatial_read()
    character(len=*), parameter :: path = "build/test_hdf5_io_field_snapshot_spatial.h5"
    type(t_FieldGrid) :: metadata_grid
    type(t_FieldGrid) :: full_grid
    type(t_FieldGrid) :: sliced_grid
    type(t_FieldGrid) :: hyperslab_grid
    type(t_SpatialDecomposition) :: decomp
    real(dp) :: x(4)
    real(dp) :: y(3)
    real(dp) :: z(3)
    real(dp) :: ex(4, 3, 3)
    real(dp) :: ey(4, 3, 3)
    real(dp) :: ez(4, 3, 3)
    integer :: i
    integer :: j
    integer :: k
    integer :: cell
    integer :: decomp_nodes(3)

    x = [0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp]
    y = [10.0_dp, 12.0_dp, 14.0_dp]
    z = [-2.0_dp, 0.0_dp, 2.0_dp]
    do k = 1, size(z)
      do j = 1, size(y)
        do i = 1, size(x)
          ex(i, j, k) = 1000.0_dp * i + 100.0_dp * j + real(k, dp)
          ey(i, j, k) = ex(i, j, k) + 10000.0_dp
          ez(i, j, k) = ex(i, j, k) + 20000.0_dp
        end do
      end do
    end do

    call write_field_snapshot_file(path, x, y, z, ex, ey, ez)
    call read_field_snapshot_metadata_hdf5(path, metadata_grid)
    call assert_true("field metadata enabled", metadata_grid%enabled)
    call assert_equal_int("field metadata nx", metadata_grid%shape(1), size(x))
    call assert_equal_int("field metadata ny", metadata_grid%shape(2), size(y))
    call assert_equal_int("field metadata nz", metadata_grid%shape(3), size(z))
    call assert_true("field metadata omits Ex", .not. allocated(metadata_grid%electric_x))
    call assert_close_vec("field metadata lower", metadata_grid%lower, [x(1), y(1), z(1)])
    call assert_close_vec("field metadata spacing", metadata_grid%spacing, [1.0_dp, 2.0_dp, 2.0_dp])

    decomp_nodes = [2, 1, 1]
    call initialize_spatial_decomposition(metadata_grid%shape, decomp_nodes, 1, decomp, ghost_width=1)
    call read_field_snapshot_hdf5(path, full_grid)
    call slice_field_grid_spatial(full_grid, decomp, sliced_grid, include_ghost=.true.)
    call read_field_snapshot_hdf5_spatial(path, decomp, hyperslab_grid, include_ghost=.true.)

    call assert_true("field hyperslab enabled", hyperslab_grid%enabled)
    call assert_equal_int("field hyperslab nx", hyperslab_grid%shape(1), sliced_grid%shape(1))
    call assert_equal_int("field hyperslab ny", hyperslab_grid%shape(2), sliced_grid%shape(2))
    call assert_equal_int("field hyperslab nz", hyperslab_grid%shape(3), sliced_grid%shape(3))
    call assert_close_vec("field hyperslab lower", hyperslab_grid%lower, sliced_grid%lower)
    call assert_close_vec("field hyperslab spacing", hyperslab_grid%spacing, sliced_grid%spacing)
    do cell = 1, product(hyperslab_grid%shape)
      call assert_close("field hyperslab Ex", hyperslab_grid%electric_x(cell), sliced_grid%electric_x(cell))
      call assert_close("field hyperslab Ey", hyperslab_grid%electric_y(cell), sliced_grid%electric_y(cell))
      call assert_close("field hyperslab Ez", hyperslab_grid%electric_z(cell), sliced_grid%electric_z(cell))
    end do
  end subroutine test_field_snapshot_metadata_and_spatial_read

  subroutine test_python_field_snapshot_read()
    character(len=*), parameter :: script_path = "build/test_hdf5_io_python_field.py"
    character(len=*), parameter :: field_path = "build/test_hdf5_io_python_field_snapshot.h5"
    type(t_FieldGrid) :: field_grid
    type(t_FieldGrid) :: sliced_grid
    type(t_FieldGrid) :: hyperslab_grid
    type(t_SpatialDecomposition) :: decomp
    integer :: unit
    integer :: exitstat
    integer :: i
    integer :: j
    integer :: k
    integer :: cell
    integer :: decomp_nodes(3)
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

    decomp_nodes = [1, 1, 2]
    call initialize_spatial_decomposition(field_grid%shape, decomp_nodes, 1, decomp, ghost_width=1)
    call slice_field_grid_spatial(field_grid, decomp, sliced_grid, include_ghost=.true.)
    call read_field_snapshot_hdf5_spatial(field_path, decomp, hyperslab_grid, include_ghost=.true.)
    do cell = 1, product(hyperslab_grid%shape)
      call assert_close("python field hyperslab Ex", hyperslab_grid%electric_x(cell), sliced_grid%electric_x(cell))
      call assert_close("python field hyperslab Ey", hyperslab_grid%electric_y(cell), sliced_grid%electric_y(cell))
      call assert_close("python field hyperslab Ez", hyperslab_grid%electric_z(cell), sliced_grid%electric_z(cell))
    end do

    call test_runner_field_snapshot_input(field_path)
    call test_runner_direct_hdf5_products()
  end subroutine test_python_field_snapshot_read

  subroutine test_zero_face_release_kernel_read()
    character(len=*), parameter :: release_path = "build/test_zero_face_release_kernel.h5"
    character(len=*), parameter :: script_path = "build/test_zero_face_release_kernel.py"
    character(len=512) :: command
    type(t_LaunchTable) :: table
    integer :: unit
    integer :: exitstat

    command = python_executable()
    call assert_true("python available for zero-face release", len_trim(command) > 0)
    open (newunit=unit, file=script_path, status="replace", action="write")
    write (unit, "(A)") "import h5py"
    write (unit, "(A)") "import numpy as np"
    write (unit, "(A)") "with h5py.File('build/test_zero_face_release_kernel.h5', 'w') as f:"
    write (unit, "(A)") "    r = f.create_group('release')"
    write (unit, "(A)") "    r.create_dataset('face_id', data=np.empty((0,), dtype=np.int32))"
    write (unit, "(A)") "    r.create_dataset('source_position', data=np.empty((0, 3), dtype=np.float64))"
    write (unit, "(A)") "    r.create_dataset('source_normal', data=np.empty((0, 3), dtype=np.float64))"
    write (unit, "(A)") "    r.create_dataset('source_area', data=np.empty((0,), dtype=np.float64))"
    write (unit, "(A)") "    r.create_dataset('size_bin', data=np.array([0], dtype=np.int32))"
    write (unit, "(A)") "    r.create_dataset('J_emit', data=np.empty((0, 1), dtype=np.float64))"
    write (unit, "(A)") "    r.create_dataset('source_weight', data=np.empty((0, 1), dtype=np.float64))"
    write (unit, "(A)") "    r.create_dataset('launch_height', data=np.empty((0, 1), dtype=np.float64))"
    write (unit, "(A)") "    r.create_dataset('radius', data=np.array([1.0e-6], dtype=np.float64))"
    write (unit, "(A)") "    reps = f.create_group('representatives')"
    write (unit, "(A)") "    reps.create_dataset('representative_id', data=np.array([0], dtype=np.int32))"
    write (unit, "(A)") "    reps.create_dataset('face_id', data=np.array([0], dtype=np.int32))"
    write (unit, "(A)") "    reps.create_group('velocity').create_dataset('value', data=np.zeros((1, 1), dtype=np.float64))"
    write (unit, "(A)") "    reps.create_group('charge').create_dataset('value', data=np.zeros((1, 1), dtype=np.float64))"
    write (unit, "(A)") "    a = f.create_group('assignment')"
    write (unit, "(A)") "    a.create_dataset('face_id', data=np.empty((0,), dtype=np.int32))"
    write (unit, "(A)") "    a.create_dataset('representative_id', data=np.empty((0,), dtype=np.int32))"
    write (unit, "(A)") "    a.create_dataset('rank', data=np.empty((0,), dtype=np.int32))"
    write (unit, "(A)") "    a.create_dataset('weight', data=np.empty((0,), dtype=np.float64))"
    write (unit, "(A)") "    a.create_dataset('distance', data=np.empty((0,), dtype=np.float64))"
    close (unit)
    call execute_command_line(trim(command)//" "//script_path, exitstat=exitstat)
    call assert_equal_int("zero-face release writer", exitstat, 0)

    call read_release_kernel_sampler_hdf5(release_path, source_scale=1.0_dp, table=table)
    call assert_true("zero-face release table enabled", table%enabled)
    call assert_equal_int("zero-face release count", table%count, 0)
    call assert_equal_int("zero-face release nsize", table%nsize, 1)
    call assert_close("zero-face release total rate", table%total_rate, 0.0_dp)
  end subroutine test_zero_face_release_kernel_read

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
    character(len=*), parameter :: output_hdf5 = "build/test-hdf5-runner-output/dust_output.h5"
    character(len=*), parameter :: script_path = "build/test_hdf5_io_runner_check.py"
    character(len=*), parameter :: release_path = "build/test_hdf5_io_runner_release.h5"
    type(t_DriftConfig) :: config
    integer :: unit
    integer :: exitstat
    real(dp) :: source_position(3)
    real(dp) :: source_normal(3)

    source_position = [0.0_dp, 10.0_dp, -1.0_dp]
    source_normal = [0.0_dp, 0.0_dp, 1.0_dp]
    call write_minimal_release_kernel(release_path, source_position, source_normal, 0.0_dp, 1.0_dp)
    open (newunit=unit, file=config_path, status="replace", action="write")
    write (unit, "(A)") "[time]"
    write (unit, "(A)") "dt = 1.0"
    write (unit, "(A)") "max_steps = 1"
    write (unit, "(A)") "output_interval = 1"
    write (unit, "(A)") "[fields]"
    write (unit, "(A)") "field_snapshot = """//trim(field_snapshot)//""""
    write (unit, "(A)") "magnetic = [0.0, 0.0, 0.0]"
    write (unit, "(A)") "[forces]"
    write (unit, "(A)") "gravity = true"
    write (unit, "(A)") "[gravity]"
    write (unit, "(A)") "acceleration = [0.0, 0.0, 0.0]"
    write (unit, "(A)") "[dust]"
    write (unit, "(A)") "density = 2.38732414637843e17"
    write (unit, "(A)") "[source]"
    write (unit, "(A)") "scale = 1.0"
    write (unit, "(A)") "macro_particles_per_step = 1"
    write (unit, "(A)") "end_step = 0"
    write (unit, "(A)") "release_kernels = """//release_path//""""
    write (unit, "(A)") "[output]"
    write (unit, "(A)") "directory = ""build/test-hdf5-runner-output"""
    write (unit, "(A)") "particle_records = 2"
    close (unit)

    call read_drift_config(config_path, config)
    call run_configured_simulation(config)

    open (newunit=unit, file=script_path, status="replace", action="write")
    write (unit, "(A)") "import h5py"
    write (unit, "(A)") "import numpy as np"
    write (unit, "(A)") "with h5py.File('"//output_hdf5//"', 'r') as f:"
    write (unit, "(A)") "    assert np.any(np.isclose(f['trajectory/vx'][...], 111.0))"
    write (unit, "(A)") "    assert np.any(np.isclose(f['trajectory/vy'][...], 1111.0))"
    write (unit, "(A)") "    assert np.any(np.isclose(f['trajectory/vz'][...], 2111.0))"
    close (unit)
    call execute_command_line(trim(python_executable())//" "//script_path, exitstat=exitstat)
    call assert_equal_int("runner HDF5 field trajectory", exitstat, 0)
  end subroutine test_runner_field_snapshot_input

  subroutine test_runner_direct_hdf5_products()
    character(len=*), parameter :: script_path = "build/test_hdf5_io_direct_products.py"
    character(len=*), parameter :: config_path = "build/test_hdf5_io_direct_products.toml"
    character(len=*), parameter :: output_hdf5 = "build/test-hdf5-direct-products/output/dust_output.h5"
    type(t_DriftConfig) :: config
    integer :: unit
    integer :: exitstat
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
    write (unit, "(A)") "    c.create_dataset('j_e', data=np.tile(np.array([-1.0, -1.0, -1.0]), (nnode, 1)))"
    write (unit, "(A)") "    c.create_dataset('j_i', data=np.zeros((nnode, 3), dtype=np.float64))"
    write (unit, "(A)") "    c.create_dataset('j_photo', data=np.tile(np.array([0.0, 0.5, 1.5]), (nnode, 1)))"
    write (unit, "(A)") "    c.create_dataset('tau_Q', data=np.ones((nnode, 1), dtype=np.float64))"
    close (unit)

    call execute_command_line(trim(python_executable())//" "//script_path, exitstat=exitstat)
    if (exitstat /= 0) then
      print *, "test_hdf5_io: skipped direct HDF5 product runner check."
      return
    end if

    open (newunit=unit, file=config_path, status="replace", action="write")
    write (unit, "(A)") "[run]"
    write (unit, "(A)") "random_seed = 11"
    write (unit, "(A)") "[time]"
    write (unit, "(A)") "dt = 0.1"
    write (unit, "(A)") "max_steps = 1"
    write (unit, "(A)") "output_interval = 1"
    write (unit, "(A)") "[output]"
    write (unit, "(A)") "directory = ""build/test-hdf5-direct-products/raw"""
    write (unit, "(A)") "hdf5 = """//output_hdf5//""""
    write (unit, "(A)") "grid_shape = [2, 2, 2]"
    write (unit, "(A)") "particle_records = 2"
    write (unit, "(A)") "[fields]"
    write (unit, "(A)") "field_snapshot = ""build/test-hdf5-direct-products/field_snapshot.h5"""
    write (unit, "(A)") "[forces]"
    write (unit, "(A)") "gravity = false"
    write (unit, "(A)") "[dust]"
    write (unit, "(A)") "density = 3000.0"
    write (unit, "(A)") "[source]"
    write (unit, "(A)") "release_kernels = ""build/test-hdf5-direct-products/release_kernels.h5"""
    write (unit, "(A)") "scale = 1.0"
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
    write (unit, "(A)") "    assert np.all(f['particles/source_face'][...] == 0)"
    write (unit, "(A)") "    assert np.allclose(f['particles/size'][...], 2.0e-6)"
    write (unit, "(A)") "    q_eq = 4.0 * np.pi * 8.8541878128e-12 * 2.0e-6 * 0.5"
    write (unit, "(A)") "    assert np.any(np.isclose(f['trajectory/Q'][...], q_eq)), f['trajectory/Q'][...]"
    write (unit, "(A)") "    generated = f['grid_accumulation/generated_count'][...]"
    write (unit, "(A)") "    assert np.sum(generated) > 0.0"
    close (unit)
    call execute_command_line(trim(python_executable())//" "//script_path, exitstat=exitstat)
    call assert_equal_int("direct HDF5 runner datasets", exitstat, 0)
  end subroutine test_runner_direct_hdf5_products

  subroutine test_spatial_charging_lut_read()
    character(len=*), parameter :: script_path = "build/test_hdf5_io_spatial_charging.py"
    character(len=*), parameter :: lut_path = "build/test_hdf5_io_spatial_charging_lut.h5"
    character(len=*), parameter :: release_path = "build/test_hdf5_io_spatial_release.h5"
    type(t_FieldGrid) :: field_grid
    type(t_SpatialDecomposition) :: decomp
    type(t_ChargingTable) :: table
    type(t_ChargingTable) :: partial_table
    integer :: unit
    integer :: exitstat

    open (newunit=unit, file=script_path, status="replace", action="write")
    write (unit, "(A)") "import h5py"
    write (unit, "(A)") "import numpy as np"
    write (unit, "(A)") "nnode = 24"
    write (unit, "(A)") "node = np.arange(nnode, dtype=np.float64)"
    write (unit, "(A)") "with h5py.File('"//lut_path//"', 'w') as f:"
    write (unit, "(A)") "    c = f.create_group('charging_lut')"
    write (unit, "(A)") "    c.create_dataset('psi_grid', data=np.array([-1.0, 0.0, 1.0], dtype=np.float64))"
    write (unit, "(A)") "    c.create_dataset('j_e', data=np.tile(np.array([-1.0, -1.0, -1.0]), (nnode, 1)))"
    write (unit, "(A)") "    c.create_dataset('j_i', data=np.zeros((nnode, 3), dtype=np.float64))"
    write (unit, "(A)") "    c.create_dataset('psi_eq', data=np.stack([node, 1000.0 + node], axis=1))"
    write (unit, "(A)") "    c.create_dataset('tau_Q', data=10.0 + node)"
    write (unit, "(A)") "with h5py.File('"//release_path//"', 'w') as f:"
    write (unit, "(A)") "    r = f.create_group('release')"
    write (unit, "(A)") "    r.create_dataset('radius', data=np.array([1.0e-6, 2.0e-6], dtype=np.float64))"
    close (unit)
    call execute_command_line(trim(python_executable())//" "//script_path, exitstat=exitstat)
    call assert_equal_int("create spatial charging fixtures", exitstat, 0)

    field_grid%enabled = .true.
    field_grid%shape = [4, 3, 2]
    field_grid%lower = [10.0_dp, 20.0_dp, 30.0_dp]
    field_grid%spacing = [2.0_dp, 3.0_dp, 5.0_dp]
    call initialize_spatial_decomposition(field_grid%shape, [2, 1, 1], 1, decomp, ghost_width=1)
    call read_charging_lut_table_hdf5_spatial(lut_path, release_path, field_grid, decomp, table, include_ghost=.false.)

    call assert_true("spatial charging enabled", table%enabled)
    call assert_equal_int("spatial charging nx", table%shape(1), 2)
    call assert_equal_int("spatial charging ny", table%shape(2), 3)
    call assert_equal_int("spatial charging nz", table%shape(3), 2)
    call assert_equal_int("spatial charging nsize", table%nsize, 2)
    call assert_close_vec("spatial charging lower", table%lower, [14.0_dp, 20.0_dp, 30.0_dp])
    call assert_close("spatial charging first psi size 1", table%psi_eq(1), 2.0_dp)
    call assert_close("spatial charging first psi size 2", table%psi_eq(13), 1002.0_dp)
    call assert_close("spatial charging first tau", table%tau_q(1), 12.0_dp)

    call initialize_spatial_decomposition_from_bounds( &
      field_grid%shape, [1, 1, 1], 0, [2, 2, 1], [3, 3, 2], decomp, ghost_width=0 &
    )
    call read_charging_lut_table_hdf5_spatial(lut_path, release_path, field_grid, decomp, partial_table, include_ghost=.false.)

    call assert_true("partial spatial charging enabled", partial_table%enabled)
    call assert_equal_int("partial spatial charging nx", partial_table%shape(1), 2)
    call assert_equal_int("partial spatial charging ny", partial_table%shape(2), 2)
    call assert_equal_int("partial spatial charging nz", partial_table%shape(3), 2)
    call assert_close_vec("partial spatial charging lower", partial_table%lower, [12.0_dp, 23.0_dp, 30.0_dp])
    call assert_close("partial spatial charging first psi", partial_table%psi_eq(1), 5.0_dp)
    call assert_close("partial spatial charging last psi", partial_table%psi_eq(8), 22.0_dp)
    call assert_close("partial spatial charging size 2", partial_table%psi_eq(9), 1005.0_dp)
    call assert_close("partial spatial charging first tau", partial_table%tau_q(1), 15.0_dp)
  end subroutine test_spatial_charging_lut_read

end program test_hdf5_io
