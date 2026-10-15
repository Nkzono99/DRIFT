program test_hdf5_io
  use drift_domain_decomposition, only: initialize_spatial_decomposition, initialize_spatial_decomposition_from_bounds, &
    t_SpatialDecomposition
  use drift_hdf5_io, only: read_field_snapshot_hdf5, read_field_snapshot_hdf5_spatial, &
    read_charging_lut_table_hdf5, read_charging_lut_table_hdf5_spatial, read_field_snapshot_metadata_hdf5, &
    read_release_kernel_sampler_hdf5, write_dust_output_hdf5
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator, t_LaunchTable
  use drift_spatial_grid_slices, only: slice_field_grid_spatial
  use test_helpers, only: assert_close, assert_close_vec, assert_equal_int, assert_true, ensure_directory, &
    require_hdf5_ok, write_field_snapshot_file
  use HDF5
  implicit none

  call ensure_directory("build")

  call test_dust_output_write()
  call test_dust_output_particles_only()
  call test_dust_output_python_contract()
  call test_field_snapshot_read()
  call test_field_snapshot_metadata_and_spatial_read()
  call test_spatial_charging_lut_read()
  call test_python_field_snapshot_read()
  call test_zero_face_release_kernel_read()
  call test_python_release_kernel_sampler_contract()
  call test_python_release_kernel_launch_models_contract()
  call test_python_charging_lut_full_read_contract()
  print *, "test_hdf5_io: all tests passed."

contains

  subroutine test_dust_output_write()
    character(len=*), parameter :: path = "build/test_hdf5_io_dust_output.h5"
    type(t_DustParticle) :: particles(1)
    type(t_FluxAccumulator) :: flux
    integer(HID_T) :: file_id
    integer(HID_T) :: dataset_id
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
    particles(1)%source_area = 0.25_dp
    particles(1)%status = 0
    escape_boundary_count = 0.0_dp
    escape_boundary_charge = 0.0_dp
    call write_dust_output_hdf5( &
      path, particles, 1, flux, &
      2.0_dp, 0.0_dp, 0.0_dp, 2.0_dp, 0.0_dp, &
      0.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, &
      escape_boundary_count, escape_boundary_charge &
    )

    call h5open_f(hdferr)
    call h5fopen_f(path, H5F_ACC_RDONLY_F, file_id, hdferr)
    call assert_equal_int("dust_output h5fopen", hdferr, 0)
    call h5lexists_f(file_id, "/trajectory", exists, hdferr)
    call assert_equal_int("dust_output trajectory link check", hdferr, 0)
    call assert_true("dust_output omits trajectory", .not. exists)
    call h5dopen_f(file_id, "/particles/source_area", dataset_id, hdferr)
    call assert_equal_int("dust_output particles source_area", hdferr, 0)
    call h5dclose_f(dataset_id, hdferr)
    call h5fclose_f(file_id, hdferr)
    call h5close_f(hdferr)
  end subroutine test_dust_output_write

  subroutine test_dust_output_particles_only()
    character(len=*), parameter :: path = "build/test_hdf5_io_dust_output_particles_only.h5"
    type(t_DustParticle) :: particles(1)
    type(t_FluxAccumulator) :: flux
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
      path, particles, 1, flux, &
      2.0_dp, 0.0_dp, 0.0_dp, 2.0_dp, 0.0_dp, &
      1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, &
      escape_boundary_count, escape_boundary_charge &
    )

    call h5open_f(hdferr)
    call h5fopen_f(path, H5F_ACC_RDONLY_F, file_id, hdferr)
    call assert_equal_int("dust_output particles-only h5fopen", hdferr, 0)

    call h5dopen_f(file_id, "/particles/particle_id", dataset_id, hdferr)
    call assert_equal_int("dust_output particles-only particles", hdferr, 0)
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call assert_equal_int("dust_output particles-only particles space", hdferr, 0)
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call assert_true("dust_output particles-only particles dims status", hdferr >= 0)
    call assert_equal_int("dust_output particles-only particle count", int(dims(1)), 1)
    call h5sclose_f(space_id, hdferr)
    call h5dclose_f(dataset_id, hdferr)

    call h5dopen_f(file_id, "/particles/source_area", dataset_id, hdferr)
    call assert_equal_int("dust_output particles-only source_area", hdferr, 0)
    call h5dclose_f(dataset_id, hdferr)

    call h5lexists_f(file_id, "/trajectory", exists, hdferr)
    call assert_equal_int("dust_output particles-only trajectory link check", hdferr, 0)
    call assert_true("dust_output particles-only omits trajectory", .not. exists)
    call h5fclose_f(file_id, hdferr)
    call h5close_f(hdferr)
  end subroutine test_dust_output_particles_only

  subroutine test_dust_output_python_contract()
    character(len=*), parameter :: path = "build/test_hdf5_io_dust_output_contract.h5"
    character(len=*), parameter :: script_path = "build/test_hdf5_io_dust_output_contract.py"
    type(t_DustParticle) :: particles(1)
    type(t_FluxAccumulator) :: flux
    real(dp) :: escape_boundary_count(6)
    real(dp) :: escape_boundary_charge(6)
    integer :: unit
    integer :: exitstat

    call initialize_contract_flux(flux)
    particles(1)%id = 1001
    particles(1)%radius = 1.0e-6_dp
    particles(1)%mass = 2.0_dp
    particles(1)%weight = 3.0_dp
    particles(1)%source_face = 4
    particles(1)%source_area = 5.0_dp
    particles(1)%source_time = 6.0_dp
    particles(1)%status = 0
    escape_boundary_count = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp]
    escape_boundary_charge = 10.0_dp * escape_boundary_count
    call write_dust_output_hdf5( &
      path, particles, 1, flux, &
      7.0_dp, 8.0_dp, 9.0_dp, 10.0_dp, 11.0_dp, &
      12.0_dp, 13.0_dp, 14.0_dp, 15.0_dp, &
      escape_boundary_count, escape_boundary_charge &
    )

    call assert_true("python available for dust_output contract", len_trim(python_executable()) > 0)
    open (newunit=unit, file=script_path, status="replace", action="write")
    write (unit, "(A)") "import h5py"
    write (unit, "(A)") "import numpy as np"
    write (unit, "(A)") "from drift import Drift"
    write (unit, "(A)") "from drift.io.dust_output_schema import validate_dust_output_schema"
    write (unit, "(A)") "path = 'build/test_hdf5_io_dust_output_contract.h5'"
    write (unit, "(A)") "validate_dust_output_schema(path)"
    write (unit, "(A)") "with h5py.File(path, 'r') as f:"
    write (unit, "(A)") "    assert f['grid_accumulation/generated_count'].shape == (4, 3, 2, 2)"
    write (unit, "(A)") "    assert f['dust_density/n_d'].shape == (4, 3, 2, 2)"
    write (unit, "(A)") "    assert f['grid/x'].shape == (4,)"
    write (unit, "(A)") "    assert f['grid/y'].shape == (3,)"
    write (unit, "(A)") "    assert f['grid/z'].shape == (2,)"
    write (unit, "(A)") "    assert np.isclose(f['grid_accumulation/generated_count'][3, 2, 1, 1], 2432.0)"
    write (unit, "(A)") "    assert np.isclose(f['dust_density/n_d'][1, 0, 1, 0], 1712.0)"
    write (unit, "(A)") "result = Drift(path)"
    write (unit, "(A)") "summed = result.grid_accumulation_grid('generated_count')"
    write (unit, "(A)") "size1 = result.grid_accumulation_grid('generated_count', size_bin=1)"
    write (unit, "(A)") "assert summed.shape == (4, 3, 2)"
    write (unit, "(A)") "assert np.isclose(summed[3, 2, 1], 3864.0)"
    write (unit, "(A)") "assert np.isclose(size1[3, 2, 1], 2432.0)"
    write (unit, "(A)") "rows = result.generated_grid(nonzero=True)"
    write (unit, "(A)") "assert rows.size == 48"
    write (unit, "(A)") "match = rows[(rows['i'] == 3) & (rows['j'] == 2) & (rows['k'] == 1) & (rows['size_bin'] == 1)]"
    write (unit, "(A)") "assert match.size == 1"
    write (unit, "(A)") "assert match['cell_id'][0] == 23"
    write (unit, "(A)") "assert np.isclose(match['generated_count'][0], 2432.0)"
    write (unit, "(A)") "diagnostics = result.diagnostics()"
    write (unit, "(A)") "assert np.isclose(diagnostics['total_emission_rate'], 7.0)"
    write (unit, "(A)") "assert np.allclose(diagnostics['escape_boundary_count'], [1, 2, 3, 4, 5, 6])"
    close (unit)
    call execute_command_line(trim(python_executable())//" "//script_path, exitstat=exitstat)
    call assert_equal_int("dust_output Python contract", exitstat, 0)
  end subroutine test_dust_output_python_contract

  subroutine initialize_contract_flux(flux)
    type(t_FluxAccumulator), intent(inout) :: flux
    integer :: i
    integer :: j
    integer :: k
    integer :: size_slot
    integer :: cell
    integer :: ncell
    integer :: slot
    real(dp) :: value

    flux%enabled = .true.
    flux%grid_shape = [4, 3, 2]
    flux%nsize = 2
    flux%lower = [10.0_dp, 20.0_dp, 30.0_dp]
    flux%spacing = [2.0_dp, 3.0_dp, 5.0_dp]
    flux%upper = flux%lower + flux%spacing * real(flux%grid_shape, dp)
    flux%cell_volume = product(flux%spacing)
    ncell = product(flux%grid_shape)
    allocate ( &
      flux%n_d(ncell * flux%nsize), flux%rho_q(ncell * flux%nsize), &
      flux%solid_volume_fraction(ncell * flux%nsize), &
      flux%gamma_x(ncell * flux%nsize), flux%gamma_y(ncell * flux%nsize), flux%gamma_z(ncell * flux%nsize), &
      flux%charge_gamma_x(ncell * flux%nsize), flux%charge_gamma_y(ncell * flux%nsize), &
      flux%charge_gamma_z(ncell * flux%nsize), flux%volume_gamma_x(ncell * flux%nsize), &
      flux%volume_gamma_y(ncell * flux%nsize), flux%volume_gamma_z(ncell * flux%nsize), &
      flux%generated_count(ncell * flux%nsize), flux%generated_charge(ncell * flux%nsize), &
      flux%generated_volume(ncell * flux%nsize), flux%impact_count(ncell * flux%nsize), &
      flux%impact_charge(ncell * flux%nsize), flux%impact_volume(ncell * flux%nsize), &
      flux%impact_speed(ncell * flux%nsize) &
    )
    do size_slot = 1, flux%nsize
      do k = 1, flux%grid_shape(3)
        do j = 1, flux%grid_shape(2)
          do i = 1, flux%grid_shape(1)
            cell = i + (j - 1) * flux%grid_shape(1) + (k - 1) * flux%grid_shape(1) * flux%grid_shape(2)
            slot = cell + (size_slot - 1) * ncell
            value = 1000.0_dp * real(size_slot, dp) + 100.0_dp * real(i, dp) + &
              10.0_dp * real(j, dp) + real(k, dp)
            flux%n_d(slot) = value + 500.0_dp
            flux%rho_q(slot) = value + 501.0_dp
            flux%solid_volume_fraction(slot) = value + 502.0_dp
            flux%gamma_x(slot) = value + 503.0_dp
            flux%gamma_y(slot) = value + 504.0_dp
            flux%gamma_z(slot) = value + 505.0_dp
            flux%charge_gamma_x(slot) = value + 506.0_dp
            flux%charge_gamma_y(slot) = value + 507.0_dp
            flux%charge_gamma_z(slot) = value + 508.0_dp
            flux%volume_gamma_x(slot) = value + 509.0_dp
            flux%volume_gamma_y(slot) = value + 510.0_dp
            flux%volume_gamma_z(slot) = value + 511.0_dp
            flux%generated_count(slot) = value
            flux%generated_charge(slot) = value + 1.0_dp
            flux%generated_volume(slot) = value + 2.0_dp
            flux%impact_count(slot) = value + 3.0_dp
            flux%impact_charge(slot) = value + 4.0_dp
            flux%impact_volume(slot) = value + 5.0_dp
            flux%impact_speed(slot) = value + 6.0_dp
          end do
        end do
      end do
    end do
  end subroutine initialize_contract_flux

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

  subroutine test_python_release_kernel_sampler_contract()
    character(len=*), parameter :: release_path = "build/test_python_release_kernel_contract.h5"
    character(len=*), parameter :: script_path = "build/test_python_release_kernel_contract.py"
    type(t_LaunchTable) :: table
    integer :: unit
    integer :: exitstat

    call assert_true("python available for release contract", len_trim(python_executable()) > 0)
    open (newunit=unit, file=script_path, status="replace", action="write")
    write (unit, "(A)") "import numpy as np"
    write (unit, "(A)") "from drift.io import ReleaseKernels"
    write (unit, "(A)") "kernel = ReleaseKernels.from_arrays("
    write (unit, "(A)") "    face_id=np.array([10, 20], dtype=np.int64),"
    write (unit, "(A)") "    source_position=np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]),"
    write (unit, "(A)") "    source_normal=np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),"
    write (unit, "(A)") "    source_area=np.array([2.0, 3.0]),"
    write (unit, "(A)") "    size_bin=np.array([0, 1], dtype=np.int64),"
    write (unit, "(A)") "    j_emit=np.array([[1.0, 2.0], [3.0, 4.0]]),"
    write (unit, "(A)") "    source_weight=np.array([[0.5, 1.0], [1.5, 0.0]]),"
    write (unit, "(A)") "    launch_height=np.array([[0.1, 0.2], [0.3, 0.4]]),"
    write (unit, "(A)") "    radius=np.array([1.0e-6, 2.0e-6]),"
    write (unit, "(A)") "    radius_edges=[0.5e-6, 1.5e-6, 3.0e-6], radius_sampling='log_uniform',"
    write (unit, "(A)") "    representative_surface_potential=[[-1.0, -2.0], [-3.0, -4.0]],"
    write (unit, "(A)") "    representative_id=np.array([100, 200], dtype=np.int64),"
    write (unit, "(A)") "    representative_face_id=np.array([10, 20], dtype=np.int64),"
    write (unit, "(A)") "    representative_velocity=np.array([[11.0, 12.0], [21.0, 22.0]]),"
    write (unit, "(A)") "    representative_charge=np.array([[-1.0, -2.0], [-3.0, -4.0]]),"
    write (unit, "(A)") "    assignment_face_id=np.array([10, 10, 20, 20], dtype=np.int64),"
    write (unit, "(A)") "    assignment_representative_id=np.array([200, 100, 100, 200], dtype=np.int64),"
    write (unit, "(A)") "    assignment_rank=np.array([0, 0, 0, 0], dtype=np.int64),"
    write (unit, "(A)") "    assignment_weight=np.array([0.25, 0.75, 2.0, 0.0]),"
    write (unit, "(A)") "    assignment_distance=np.array([0.1, 0.2, 0.3, 0.4]),"
    write (unit, "(A)") ")"
    write (unit, "(A)") "kernel.write('build/test_python_release_kernel_contract.h5')"
    close (unit)
    call execute_command_line(trim(python_executable())//" "//script_path, exitstat=exitstat)
    call assert_equal_int("create Python release contract fixture", exitstat, 0)

    call read_release_kernel_sampler_hdf5(release_path, source_scale=10.0_dp, table=table)
    call assert_true("release contract table enabled", table%enabled)
    call assert_equal_int("release contract face count", table%count, 2)
    call assert_equal_int("release contract nsize", table%nsize, 2)
    call assert_equal_int("release contract nrep", table%nrep, 2)
    call assert_equal_int("release contract nassign", table%nassign, 3)
    call assert_equal_int("release contract first face id", table%source_face(1), 10)
    call assert_equal_int("release contract second size bin", table%size_bin(2), 1)
    call assert_close("release contract source position", table%source_position(2, 3), 6.0_dp)
    call assert_close("release contract radius", table%radius(2), 2.0e-6_dp)
    call assert_true("release radius sampling attr", trim(table%radius_sampling) == "log_uniform")
    call assert_close("release radius edges", table%radius_edges(3) / 1.0e-6_dp, 3.0_dp)
    call assert_close("release surface potential order", table%representative_surface_potential(2, 1), -3.0_dp)
    call assert_close("release contract rate 1", table%face_size_rate(1), 10.0_dp)
    call assert_close("release contract rate 2", table%face_size_rate(2), 40.0_dp)
    call assert_close("release contract rate 3", table%face_size_rate(3), 135.0_dp)
    call assert_close("release contract rate 4", table%face_size_rate(4), 0.0_dp)
    call assert_close("release contract cdf 4", table%face_size_cdf(4), 185.0_dp)
    call assert_close("release contract total rate", table%total_rate, 185.0_dp)
    call assert_close("release contract representative velocity", table%representative_velocity(2, 1), 21.0_dp)
    call assert_equal_int("release contract face1 assignment start", table%assignment_start(1), 1)
    call assert_equal_int("release contract face1 assignment end", table%assignment_end(1), 2)
    call assert_equal_int("release contract face2 assignment start", table%assignment_start(2), 3)
    call assert_equal_int("release contract face2 assignment end", table%assignment_end(2), 3)
    call assert_equal_int("release contract assignment rep 1", table%assignment_rep_slot(1), 2)
    call assert_equal_int("release contract assignment rep 2", table%assignment_rep_slot(2), 1)
    call assert_equal_int("release contract assignment rep 3", table%assignment_rep_slot(3), 1)
    call assert_close("release contract assignment cdf 1", table%assignment_cdf(1), 0.25_dp)
    call assert_close("release contract assignment cdf 2", table%assignment_cdf(2), 1.0_dp)
    call assert_close("release contract assignment cdf 3", table%assignment_cdf(3), 2.0_dp)
  end subroutine test_python_release_kernel_sampler_contract

  subroutine test_python_release_kernel_launch_models_contract()
    character(len=*), parameter :: release_path = "build/test_python_release_kernel_launch_models.h5"
    character(len=*), parameter :: script_path = "build/test_python_release_kernel_launch_models.py"
    type(t_LaunchTable) :: table
    integer :: unit
    integer :: exitstat

    call assert_true("python available for launch model release contract", len_trim(python_executable()) > 0)
    open (newunit=unit, file=script_path, status="replace", action="write")
    write (unit, "(A)") "import numpy as np"
    write (unit, "(A)") "from drift.io import ReleaseKernels"
    write (unit, "(A)") "from drift.io.release_launch_model import LaunchModelTable"
    write (unit, "(A)") "models = LaunchModelTable("
    write (unit, "(A)") "    model_id=np.array([0, 1], dtype=np.int64),"
    write (unit, "(A)") "    model_name=('default', 'shadow'),"
    write (unit, "(A)") "    selector_kind='illumination_flag',"
    write (unit, "(A)") "    speed_distribution=('maxwell_speed', 'energy_exponential'),"
    write (unit, "(A)") "    speed_param1=np.array([4.0, 5.0]),"
    write (unit, "(A)") "    speed_param2=np.array([1.5, 0.0]),"
    write (unit, "(A)") "    speed_param3=np.array([4.0, 5.0]),"
    write (unit, "(A)") "    speed_histogram_start=np.array([0, 0], dtype=np.int64),"
    write (unit, "(A)") "    speed_histogram_count=np.array([0, 0], dtype=np.int64),"
    write (unit, "(A)") "    speed_histogram_bin_edges=np.array([], dtype=np.float64),"
    write (unit, "(A)") "    speed_histogram_cdf=np.array([], dtype=np.float64),"
    write (unit, "(A)") "    angle_distribution=('cosine_power', 'cone'),"
    write (unit, "(A)") "    angle_param1=np.array([1.0, 0.25]),"
    write (unit, "(A)") "    angle_param2=np.array([0.0, 0.0]),"
    write (unit, "(A)") "    angle_histogram_start=np.array([0, 0], dtype=np.int64),"
    write (unit, "(A)") "    angle_histogram_count=np.array([0, 0], dtype=np.int64),"
    write (unit, "(A)") "    angle_theta_edges=np.array([], dtype=np.float64),"
    write (unit, "(A)") "    angle_phi_edges=np.array([], dtype=np.float64),"
    write (unit, "(A)") "    angle_histogram_cdf=np.array([], dtype=np.float64),"
    write (unit, "(A)") ")"
    write (unit, "(A)") "kernel = ReleaseKernels.from_arrays("
    write (unit, "(A)") "    face_id=np.array([10, 20], dtype=np.int64),"
    write (unit, "(A)") "    source_position=np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]),"
    write (unit, "(A)") "    source_normal=np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),"
    write (unit, "(A)") "    source_area=np.array([2.0, 3.0]),"
    write (unit, "(A)") "    size_bin=np.array([0], dtype=np.int64),"
    write (unit, "(A)") "    j_emit=np.array([[1.0], [2.0]]),"
    write (unit, "(A)") "    source_weight=np.array([[1.0], [1.0]]),"
    write (unit, "(A)") "    launch_height=np.array([[0.1], [0.2]]),"
    write (unit, "(A)") "    radius=np.array([1.0e-6]),"
    write (unit, "(A)") "    representative_id=np.array([100, 200], dtype=np.int64),"
    write (unit, "(A)") "    representative_face_id=np.array([10, 20], dtype=np.int64),"
    write (unit, "(A)") "    representative_velocity=np.array([[11.0], [22.0]]),"
    write (unit, "(A)") "    representative_charge=np.array([[-1.0], [-2.0]]),"
    write (unit, "(A)") "    assignment_face_id=np.array([10, 20], dtype=np.int64),"
    write (unit, "(A)") "    assignment_representative_id=np.array([100, 200], dtype=np.int64),"
    write (unit, "(A)") "    assignment_rank=np.array([0, 0], dtype=np.int64),"
    write (unit, "(A)") "    assignment_weight=np.array([1.0, 1.0]),"
    write (unit, "(A)") "    assignment_distance=np.array([0.1, 0.2]),"
    write (unit, "(A)") "    launch_model_id=np.array([0, 1], dtype=np.int64),"
    write (unit, "(A)") "    launch_models=models,"
    write (unit, "(A)") ")"
    write (unit, "(A)") "kernel.write('build/test_python_release_kernel_launch_models.h5')"
    close (unit)
    call execute_command_line(trim(python_executable())//" "//script_path, exitstat=exitstat)
    call assert_equal_int("create Python release launch model fixture", exitstat, 0)

    call read_release_kernel_sampler_hdf5(release_path, source_scale=1.0_dp, table=table)
    call assert_true("release launch model table enabled", table%launch_model_enabled)
    call assert_equal_int("release launch model count", table%nlaunch_model, 2)
    call assert_equal_int("release launch model face1 slot", table%launch_model_id(1), 1)
    call assert_equal_int("release launch model face2 slot", table%launch_model_id(2), 2)
    call assert_equal_int("release launch model speed kind 1", table%launch_speed_kind(1), 3)
    call assert_equal_int("release launch model speed kind 2", table%launch_speed_kind(2), 2)
    call assert_equal_int("release launch model angle kind 1", table%launch_angle_kind(1), 2)
    call assert_equal_int("release launch model angle kind 2", table%launch_angle_kind(2), 1)
    call assert_close("release launch model speed param", table%launch_speed_param2(1), 1.5_dp)
    call assert_close("release launch model angle param", table%launch_angle_param1(2), 0.25_dp)
  end subroutine test_python_release_kernel_launch_models_contract

  subroutine test_python_charging_lut_full_read_contract()
    character(len=*), parameter :: lut_path = "build/test_python_charging_lut_contract.h5"
    character(len=*), parameter :: release_path = "build/test_python_charging_release_contract.h5"
    character(len=*), parameter :: script_path = "build/test_python_charging_lut_contract.py"
    type(t_FieldGrid) :: field_grid
    type(t_ChargingTable) :: table
    integer :: unit
    integer :: exitstat

    call assert_true("python available for charging contract", len_trim(python_executable()) > 0)
    open (newunit=unit, file=script_path, status="replace", action="write")
    write (unit, "(A)") "import numpy as np"
    write (unit, "(A)") "from drift.io import ChargingLUT, ReleaseKernels"
    write (unit, "(A)") "lut = ChargingLUT.from_arrays("
    write (unit, "(A)") "    psi_grid=np.array([-1.0, 0.0, 1.0]),"
    write (unit, "(A)") "    j_e=np.zeros((2, 3), dtype=np.float64),"
    write (unit, "(A)") "    j_i=np.zeros((2, 3), dtype=np.float64),"
    write (unit, "(A)") "    psi_eq=np.array([[10.0, 20.0, 30.0], [40.0, 50.0, 60.0]]),"
    write (unit, "(A)") "    tau_q=np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]),"
    write (unit, "(A)") ")"
    write (unit, "(A)") "lut.write('build/test_python_charging_lut_contract.h5')"
    write (unit, "(A)") "kernel = ReleaseKernels.from_arrays("
    write (unit, "(A)") "    face_id=np.array([0], dtype=np.int64),"
    write (unit, "(A)") "    source_position=np.array([[0.0, 0.0, 0.0]]),"
    write (unit, "(A)") "    source_normal=np.array([[1.0, 0.0, 0.0]]),"
    write (unit, "(A)") "    source_area=np.array([1.0]),"
    write (unit, "(A)") "    size_bin=np.array([0, 1, 2], dtype=np.int64),"
    write (unit, "(A)") "    j_emit=np.ones((1, 3), dtype=np.float64),"
    write (unit, "(A)") "    radius=np.array([1.0e-6, 2.0e-6, 3.0e-6]),"
    write (unit, "(A)") ")"
    write (unit, "(A)") "kernel.write('build/test_python_charging_release_contract.h5')"
    close (unit)
    call execute_command_line(trim(python_executable())//" "//script_path, exitstat=exitstat)
    call assert_equal_int("create Python charging contract fixture", exitstat, 0)

    field_grid%enabled = .true.
    field_grid%shape = [2, 1, 1]
    field_grid%lower = [5.0_dp, 6.0_dp, 7.0_dp]
    field_grid%spacing = [0.5_dp, 1.0_dp, 2.0_dp]
    call read_charging_lut_table_hdf5(lut_path, release_path, field_grid, table)

    call assert_true("charging contract enabled", table%enabled)
    call assert_equal_int("charging contract nx", table%shape(1), 2)
    call assert_equal_int("charging contract ny", table%shape(2), 1)
    call assert_equal_int("charging contract nz", table%shape(3), 1)
    call assert_equal_int("charging contract nsize", table%nsize, 3)
    call assert_close_vec("charging contract lower", table%lower, field_grid%lower)
    call assert_close_vec("charging contract spacing", table%spacing, field_grid%spacing)
    call assert_close("charging contract psi node1 size1", table%psi_eq(1), 10.0_dp)
    call assert_close("charging contract psi node2 size1", table%psi_eq(2), 40.0_dp)
    call assert_close("charging contract psi node1 size2", table%psi_eq(3), 20.0_dp)
    call assert_close("charging contract psi node2 size2", table%psi_eq(4), 50.0_dp)
    call assert_close("charging contract psi node1 size3", table%psi_eq(5), 30.0_dp)
    call assert_close("charging contract psi node2 size3", table%psi_eq(6), 60.0_dp)
    call assert_close("charging contract tau node1 size1", table%tau_q(1), 1.0_dp)
    call assert_close("charging contract tau node2 size1", table%tau_q(2), 4.0_dp)
    call assert_close("charging contract tau node1 size2", table%tau_q(3), 2.0_dp)
    call assert_close("charging contract tau node2 size2", table%tau_q(4), 5.0_dp)
    call assert_close("charging contract tau node1 size3", table%tau_q(5), 3.0_dp)
    call assert_close("charging contract tau node2 size3", table%tau_q(6), 6.0_dp)
    call assert_true("full equilibrium retains no currents", .not. allocated(table%currents))
    call read_charging_lut_table_hdf5(lut_path, release_path, field_grid, table, charging_mode="current_balance")
    call assert_true("full transient read currents", allocated(table%currents))
    call assert_equal_int("full transient npsi", size(table%currents, 2), 3)
    call read_charging_lut_table_hdf5(lut_path, release_path, field_grid, table, charging_mode="stochastic")
    call assert_equal_int("stochastic missing photo has two components", size(table%currents, 3), 2)
    call read_charging_lut_table_hdf5(lut_path, release_path, field_grid, table, charging_mode="fixed")
    call assert_true("fixed reads no currents", .not. allocated(table%currents))
  end subroutine test_python_charging_lut_full_read_contract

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

  subroutine test_spatial_charging_lut_read()
    character(len=*), parameter :: script_path = "build/test_hdf5_io_spatial_charging.py"
    character(len=*), parameter :: lut_path = "build/test_hdf5_io_spatial_charging_lut.h5"
    character(len=*), parameter :: release_path = "build/test_hdf5_io_spatial_release.h5"
    type(t_FieldGrid) :: field_grid
    type(t_SpatialDecomposition) :: decomp
    type(t_ChargingTable) :: table
    type(t_ChargingTable) :: partial_table
    type(t_ChargingTable) :: current_table, stochastic_table
    integer :: unit
    integer :: exitstat
    integer :: nodes(3)
    integer :: partial_nodes(3)
    integer :: partial_lower(3)
    integer :: partial_upper(3)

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
    write (unit, "(A)") "    c.create_dataset('j_photo', data=np.full((nnode, 3), 0.25))"
    write (unit, "(A)") "    c.create_dataset('equilibrium_status', data=(node % 3).astype(np.int32))"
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
    nodes = [2, 1, 1]
    call initialize_spatial_decomposition(field_grid%shape, nodes, 1, decomp, ghost_width=1)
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

    partial_nodes = [1, 1, 1]
    partial_lower = [2, 2, 1]
    partial_upper = [3, 3, 2]
    call initialize_spatial_decomposition_from_bounds( &
      field_grid%shape, partial_nodes, 0, partial_lower, partial_upper, decomp, ghost_width=0 &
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
    call assert_true("equilibrium retains no current arrays", .not. allocated(table%currents))
    call read_charging_lut_table_hdf5_spatial(lut_path, release_path, field_grid, decomp, current_table, &
      include_ghost=.false., charging_mode="current_balance")
    call assert_equal_int("transient local nodes", size(current_table%currents, 1), 8)
    call assert_equal_int("transient psi dimension", size(current_table%currents, 2), 3)
    call assert_equal_int("transient only total current", size(current_table%currents, 3), 1)
    call assert_close("transient current summed species", current_table%currents(1, 1, 1), -0.75_dp)
    call assert_close("transient local status first", current_table%equilibrium_status(1), 2.0_dp)
    call assert_close("transient local status last", current_table%equilibrium_status(8), 1.0_dp)
    call read_charging_lut_table_hdf5_spatial(lut_path, release_path, field_grid, decomp, stochastic_table, &
      include_ghost=.false., charging_mode="stochastic")
    call assert_equal_int("stochastic three species arrays", size(stochastic_table%currents, 3), 3)
    call assert_close("stochastic photo current", stochastic_table%currents(1, 3, 3), 0.25_dp)
    ! j_total takes precedence, and missing species are never opened in this mode.
    open (newunit=unit, file=script_path, status="replace", action="write")
    write (unit, "(A)") "import h5py, numpy as np"
    write (unit, "(A)") "with h5py.File('"//lut_path//"', 'a') as f:"
    write (unit, "(A)") "    c = f['charging_lut']"
    write (unit, "(A)") "    del c['j_e']; del c['j_i']; del c['j_photo']"
    write (unit, "(A)") "    c['j_total'] = np.arange(24.)[:, None] + np.array([-1., 0., 1.])[None, :]"
    close (unit)
    call execute_command_line(trim(python_executable())//" "//script_path, exitstat=exitstat)
    call assert_equal_int("create total-only charging fixture", exitstat, 0)
    call read_charging_lut_table_hdf5_spatial(lut_path, release_path, field_grid, decomp, current_table, &
      include_ghost=.false., charging_mode="current_balance")
    call assert_close("total-only local first current", current_table%currents(1, 1, 1), 4.0_dp)
    call assert_close("total-only local last current", current_table%currents(8, 3, 1), 23.0_dp)
    call read_charging_lut_table_hdf5(lut_path, release_path, field_grid, current_table, &
      charging_mode="current_balance")
    call assert_close("total-only full node psi orientation", current_table%currents(24, 3, 1), 24.0_dp)
  end subroutine test_spatial_charging_lut_read

end program test_hdf5_io
