module drift_hdf5_io
  use drift_hdf5_field_snapshot, only: read_field_snapshot_hdf5, read_field_snapshot_hdf5_spatial, &
    read_field_snapshot_metadata_hdf5
  use drift_hdf5_geometry, only: read_finbound_primitives_hdf5, read_surface_mesh_hdf5
  use drift_hdf5_tables, only: read_charging_lut_table_hdf5, read_charging_lut_table_hdf5_spatial, &
    read_release_kernel_sampler_hdf5
  use drift_hdf5_common, only: link_exists, require_ok, write_int32_1d_dataset, write_int32_2d_output_dataset, &
    write_real64_1d_output_dataset, write_real64_2d_output_dataset, write_real64_scalar_dataset, &
    write_string_1d_dataset, write_string_attribute
  use drift_hdf5_flux_output, only: initialize_global_flux_metadata, write_flux_output_groups
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_types, only: t_FluxAccumulator, t_TrajectoryHistory
  implicit none
  private
  public :: read_field_snapshot_hdf5
  public :: read_field_snapshot_hdf5_spatial
  public :: read_field_snapshot_metadata_hdf5
  public :: read_finbound_primitives_hdf5
  public :: read_charging_lut_table_hdf5
  public :: read_charging_lut_table_hdf5_spatial
  public :: read_release_kernel_sampler_hdf5
  public :: read_surface_mesh_hdf5
  public :: flush_dust_record_hdf5
  public :: flush_dust_record_hdf5_spatial_mpi
  public :: write_dust_output_hdf5
  public :: write_dust_output_hdf5_spatial_mpi

contains

  subroutine flush_dust_record_hdf5(path, flux, step, record_index)
    use HDF5
    character(len=*), intent(in) :: path
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: step
    integer, intent(in) :: record_index
    integer(HID_T) :: file_id
    integer(HID_T) :: records_id
    integer :: hdferr
    logical :: exists
    character(len=64) :: record_name
    integer :: record_step

    if (.not. flux%enabled) return
    record_step = record_step_for_flush(flux, step, record_index)
    inquire (file=trim(path), exist=exists)
    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    if (exists .and. record_index > 0) then
      call h5fopen_f(trim(path), H5F_ACC_RDWR_F, file_id, hdferr)
      call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
    else
      call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr)
      call require_ok(hdferr, "h5fcreate_f("//trim(path)//")")
      call write_product_metadata(file_id)
      call write_output_grid_group(file_id, flux)
    end if

    if (.not. link_exists(file_id, "/records")) then
      call h5gcreate_f(file_id, "/records", records_id, hdferr)
      call require_ok(hdferr, "h5gcreate_f(/records)")
    else
      call h5gopen_f(file_id, "/records", records_id, hdferr)
      call require_ok(hdferr, "h5gopen_f(/records)")
    end if
    write (record_name, '("record_", I6.6)') max(0, record_index)
    if (.not. link_exists(records_id, trim(record_name))) then
      call write_streamed_record_group(records_id, trim(record_name), flux, record_step)
    end if
    call h5gclose_f(records_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/records)")
    call h5fflush_f(file_id, H5F_SCOPE_GLOBAL_F, hdferr)
    call require_ok(hdferr, "h5fflush_f")
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")
  end subroutine flush_dust_record_hdf5

  subroutine write_streamed_record_group(records_id, record_name, flux, step)
    use HDF5
    integer(HID_T), intent(in) :: records_id
    character(len=*), intent(in) :: record_name
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: step
    integer(HID_T) :: record_id
    integer :: hdferr
    integer :: step_array(1)

    call h5gcreate_f(records_id, trim(record_name), record_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(record)")
    step_array = [step]
    call write_int32_1d_dataset(record_id, "step", step_array)
    call write_flux_output_groups(record_id, flux, "record")

    call h5gclose_f(record_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(record)")
  end subroutine write_streamed_record_group

  integer function record_step_for_flush(flux, step, record_index) result(record_step)
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: step
    integer, intent(in) :: record_index
    integer :: slot

    record_step = step
    if (.not. allocated(flux%record_step)) return
    slot = record_index + 1
    if (slot < 1 .or. slot > flux%record_count .or. slot > size(flux%record_step)) then
      error stop "HDF5 record flush index is inconsistent with flux records"
    end if
    record_step = flux%record_step(slot)
    if (record_step /= step) error stop "HDF5 record flush step is inconsistent with flux records"
  end function record_step_for_flush

  subroutine write_dust_output_hdf5( &
    path, particles, particle_count, history, flux, &
    total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
    conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
    escape_boundary_count, escape_boundary_charge &
  )
    use HDF5
    character(len=*), intent(in) :: path
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    type(t_TrajectoryHistory), intent(in) :: history
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), intent(in) :: total_generated_weight
    real(dp), intent(in) :: total_impact_weight
    real(dp), intent(in) :: total_escape_weight
    real(dp), intent(in) :: total_active_weight
    real(dp), intent(in) :: conservation_error
    real(dp), intent(in) :: mean_flight_time
    real(dp), intent(in) :: mean_flight_distance
    real(dp), intent(in) :: mean_charge
    real(dp), intent(in) :: mean_velocity
    real(dp), intent(in) :: escape_boundary_count(6)
    real(dp), intent(in) :: escape_boundary_charge(6)
    integer(HID_T) :: file_id
    integer(HID_T) :: group_id
    integer :: hdferr
    logical :: exists

    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    inquire (file=trim(path), exist=exists)
    if (exists) then
      call h5fopen_f(trim(path), H5F_ACC_RDWR_F, file_id, hdferr)
      call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
      if (has_final_output_groups(file_id)) then
        call h5fclose_f(file_id, hdferr)
        call require_ok(hdferr, "h5fclose_f")
        call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr)
        call require_ok(hdferr, "h5fcreate_f("//trim(path)//")")
        call write_product_metadata(file_id)
      end if
    else
      call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr)
      call require_ok(hdferr, "h5fcreate_f("//trim(path)//")")
      call write_product_metadata(file_id)
    end if
    call write_output_grid_group(file_id, flux)

    call h5gcreate_f(file_id, "/particles", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/particles)")
    call write_particles_group(group_id, particles, particle_count)
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/particles)")

    if (allocated(history%record_count)) then
      call h5gcreate_f(file_id, "/trajectory", group_id, hdferr)
      call require_ok(hdferr, "h5gcreate_f(/trajectory)")
      call write_trajectory_group(group_id, particle_count, history)
      call h5gclose_f(group_id, hdferr)
      call require_ok(hdferr, "h5gclose_f(/trajectory)")
    end if

    call write_flux_output_groups(file_id, flux, "")

    call h5gcreate_f(file_id, "/diagnostics", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/diagnostics)")
    call write_diagnostics_group( &
      group_id, total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
      conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
      escape_boundary_count, escape_boundary_charge &
    )
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/diagnostics)")

    call h5fflush_f(file_id, H5F_SCOPE_LOCAL_F, hdferr)
    call require_ok(hdferr, "h5fflush_f")
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")
  end subroutine write_dust_output_hdf5

#ifdef DRIFT_ENABLE_MPI_HDF5
  subroutine write_dust_output_hdf5_spatial_mpi( &
    path, particles, particle_count, flux, global_shape, global_lower, global_spacing, &
    total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
    conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
    mean_particle_weight, escape_boundary_count, escape_boundary_charge &
  )
    use HDF5
    include 'mpif.h'
    character(len=*), intent(in) :: path
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: global_shape(3)
    real(dp), intent(in) :: global_lower(3)
    real(dp), intent(in) :: global_spacing(3)
    real(dp), intent(in) :: total_generated_weight
    real(dp), intent(in) :: total_impact_weight
    real(dp), intent(in) :: total_escape_weight
    real(dp), intent(in) :: total_active_weight
    real(dp), intent(in) :: conservation_error
    real(dp), intent(in) :: mean_flight_time
    real(dp), intent(in) :: mean_flight_distance
    real(dp), intent(in) :: mean_charge
    real(dp), intent(in) :: mean_velocity
    real(dp), intent(in) :: mean_particle_weight
    real(dp), intent(in) :: escape_boundary_count(6)
    real(dp), intent(in) :: escape_boundary_charge(6)
    type(t_FluxAccumulator) :: global_flux
    integer(HID_T) :: file_id
    integer(HID_T) :: fapl_id
    integer(HID_T) :: group_id
    integer :: hdferr
    logical :: exists
    real(dp) :: global_rate_diagnostics(5)
    real(dp) :: local_rate_diagnostics(5)
    real(dp) :: global_mean_diagnostics(5)
    real(dp) :: local_mean_diagnostics(5)
    real(dp) :: global_escape_boundary_count(6)
    real(dp) :: global_escape_boundary_charge(6)

    if (.not. flux%enabled) return
    if (any(global_shape <= 0) .or. any(global_spacing <= 0.0_dp)) then
      error stop "spatial MPI final output requires positive global grid geometry"
    end if
    local_rate_diagnostics = [ &
      total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, conservation_error &
    ]
    local_mean_diagnostics = [ &
      mean_particle_weight * mean_flight_time, mean_particle_weight * mean_flight_distance, &
      mean_particle_weight * mean_charge, mean_particle_weight * mean_velocity, mean_particle_weight &
    ]
    call MPI_Allreduce(local_rate_diagnostics, global_rate_diagnostics, size(local_rate_diagnostics), &
      MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, hdferr)
    call require_mpi_ok(hdferr, "MPI_Allreduce(final rate diagnostics)")
    call MPI_Allreduce(local_mean_diagnostics, global_mean_diagnostics, size(local_mean_diagnostics), &
      MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, hdferr)
    call require_mpi_ok(hdferr, "MPI_Allreduce(final mean diagnostics)")
    if (global_mean_diagnostics(5) > 0.0_dp) then
      global_mean_diagnostics(1:4) = global_mean_diagnostics(1:4) / global_mean_diagnostics(5)
    else
      global_mean_diagnostics(1:4) = 0.0_dp
    end if
    call MPI_Allreduce( &
      escape_boundary_count, global_escape_boundary_count, 6, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, hdferr &
    )
    call require_mpi_ok(hdferr, "MPI_Allreduce(final escape boundary count)")
    call MPI_Allreduce( &
      escape_boundary_charge, global_escape_boundary_charge, 6, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, hdferr &
    )
    call require_mpi_ok(hdferr, "MPI_Allreduce(final escape boundary charge)")

    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5pcreate_f(H5P_FILE_ACCESS_F, fapl_id, hdferr)
    call require_ok(hdferr, "h5pcreate_f(spatial final file access)")
    call h5pset_fapl_mpio_f(fapl_id, MPI_COMM_WORLD, MPI_INFO_NULL, hdferr)
    call require_ok(hdferr, "h5pset_fapl_mpio_f(spatial final)")
    exists = parallel_path_exists(trim(path))
    if (exists) then
      call h5fopen_f(trim(path), H5F_ACC_RDWR_F, file_id, hdferr, access_prp=fapl_id)
      call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
      if (has_final_output_groups(file_id)) then
        call h5fclose_f(file_id, hdferr)
        call require_ok(hdferr, "h5fclose_f(spatial final stale output)")
        call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr, access_prp=fapl_id)
        call require_ok(hdferr, "h5fcreate_f("//trim(path)//")")
        call write_product_metadata(file_id)
      end if
    else
      call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr, access_prp=fapl_id)
      call require_ok(hdferr, "h5fcreate_f("//trim(path)//")")
      call write_product_metadata(file_id)
    end if
    call h5pclose_f(fapl_id, hdferr)
    call require_ok(hdferr, "h5pclose_f(spatial final file access)")

    call initialize_global_flux_metadata(global_flux, flux, global_shape, global_lower, global_spacing)
    call write_output_grid_group(file_id, global_flux)
    call h5gcreate_f(file_id, "/particles", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/particles)")
    call write_particles_group_spatial_mpi(group_id, particles, particle_count)
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/particles)")
    call write_flux_output_groups(file_id, flux, "spatial final", .true., global_shape, global_lower, global_spacing)
    call h5gcreate_f(file_id, "/diagnostics", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/diagnostics)")
    call write_diagnostics_group( &
      group_id, global_rate_diagnostics(1), global_rate_diagnostics(2), global_rate_diagnostics(3), &
      global_rate_diagnostics(4), global_rate_diagnostics(5), global_mean_diagnostics(1), &
      global_mean_diagnostics(2), global_mean_diagnostics(3), global_mean_diagnostics(4), &
      global_escape_boundary_count, global_escape_boundary_charge &
    )
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/diagnostics)")
    call h5fflush_f(file_id, H5F_SCOPE_GLOBAL_F, hdferr)
    call require_ok(hdferr, "h5fflush_f(spatial final)")
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f(spatial final)")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f(spatial final)")
  end subroutine write_dust_output_hdf5_spatial_mpi

  subroutine flush_dust_record_hdf5_spatial_mpi(path, flux, global_shape, global_lower, global_spacing, step, record_index)
    use HDF5
    include 'mpif.h'
    character(len=*), intent(in) :: path
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: global_shape(3)
    real(dp), intent(in) :: global_lower(3)
    real(dp), intent(in) :: global_spacing(3)
    integer, intent(in) :: step
    integer, intent(in) :: record_index
    type(t_FluxAccumulator) :: global_flux
    integer(HID_T) :: file_id
    integer(HID_T) :: fapl_id
    integer(HID_T) :: records_id
    integer(HID_T) :: record_id
    integer :: hdferr
    integer :: ierr
    integer :: mpi_rank
    integer :: record_step
    integer, allocatable :: step_data(:)
    logical :: exists
    logical :: records_exists
    logical :: record_exists
    character(len=64) :: record_name

    if (.not. flux%enabled) return
    record_step = record_step_for_flush(flux, step, record_index)
    if (any(global_shape <= 0) .or. any(global_spacing <= 0.0_dp)) then
      error stop "spatial MPI record flush requires positive global grid geometry"
    end if

    call MPI_Comm_rank(MPI_COMM_WORLD, mpi_rank, ierr)
    call require_mpi_ok(ierr, "MPI_Comm_rank(spatial record flush)")
    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5pcreate_f(H5P_FILE_ACCESS_F, fapl_id, hdferr)
    call require_ok(hdferr, "h5pcreate_f(spatial record file access)")
    call h5pset_fapl_mpio_f(fapl_id, MPI_COMM_WORLD, MPI_INFO_NULL, hdferr)
    call require_ok(hdferr, "h5pset_fapl_mpio_f(spatial record)")

    exists = parallel_path_exists(trim(path))
    if (exists .and. record_index > 0) then
      call h5fopen_f(trim(path), H5F_ACC_RDWR_F, file_id, hdferr, access_prp=fapl_id)
      call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
    else
      call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr, access_prp=fapl_id)
      call require_ok(hdferr, "h5fcreate_f("//trim(path)//")")
      call write_product_metadata(file_id)
      call initialize_global_flux_metadata(global_flux, flux, global_shape, global_lower, global_spacing)
      call write_output_grid_group(file_id, global_flux)
    end if
    call h5pclose_f(fapl_id, hdferr)
    call require_ok(hdferr, "h5pclose_f(spatial record file access)")

    records_exists = link_exists(file_id, "/records")
    if (records_exists) then
      call h5gopen_f(file_id, "/records", records_id, hdferr)
      call require_ok(hdferr, "h5gopen_f(/records)")
    else
      call h5gcreate_f(file_id, "/records", records_id, hdferr)
      call require_ok(hdferr, "h5gcreate_f(/records)")
    end if

    write (record_name, '("record_", I6.6)') max(0, record_index)
    record_exists = link_exists(records_id, trim(record_name))
    if (.not. record_exists) then
      call h5gcreate_f(records_id, trim(record_name), record_id, hdferr)
      call require_ok(hdferr, "h5gcreate_f(spatial record)")
      allocate (step_data(1))
      step_data = record_step
      if (mpi_rank == 0) then
        call write_int32_1d_dataset_mpi(record_id, "step", step_data, 1, 0, 1)
      else
        call write_int32_1d_dataset_mpi(record_id, "step", step_data, 1, 0, 0)
      end if
      call write_flux_output_groups(record_id, flux, "spatial record", .true., global_shape, global_lower, global_spacing)

      call h5gclose_f(record_id, hdferr)
      call require_ok(hdferr, "h5gclose_f(spatial record)")
    end if
    call h5gclose_f(records_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/records)")
    call h5fflush_f(file_id, H5F_SCOPE_GLOBAL_F, hdferr)
    call require_ok(hdferr, "h5fflush_f(spatial record)")
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f(spatial record)")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f(spatial record)")
  end subroutine flush_dust_record_hdf5_spatial_mpi

  logical function parallel_path_exists(path) result(exists)
    include 'mpif.h'
    character(len=*), intent(in) :: path
    integer :: ierr
    integer :: mpi_rank

    call MPI_Comm_rank(MPI_COMM_WORLD, mpi_rank, ierr)
    call require_mpi_ok(ierr, "MPI_Comm_rank(parallel path exists)")
    if (mpi_rank == 0) inquire (file=trim(path), exist=exists)
    call MPI_Bcast(exists, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr)
    call require_mpi_ok(ierr, "MPI_Bcast(parallel path exists)")
  end function parallel_path_exists

#else
  subroutine write_dust_output_hdf5_spatial_mpi( &
    path, particles, particle_count, flux, global_shape, global_lower, global_spacing, &
    total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
    conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
    mean_particle_weight, escape_boundary_count, escape_boundary_charge &
  )
    character(len=*), intent(in) :: path
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: global_shape(3)
    real(dp), intent(in) :: global_lower(3)
    real(dp), intent(in) :: global_spacing(3)
    real(dp), intent(in) :: total_generated_weight
    real(dp), intent(in) :: total_impact_weight
    real(dp), intent(in) :: total_escape_weight
    real(dp), intent(in) :: total_active_weight
    real(dp), intent(in) :: conservation_error
    real(dp), intent(in) :: mean_flight_time
    real(dp), intent(in) :: mean_flight_distance
    real(dp), intent(in) :: mean_charge
    real(dp), intent(in) :: mean_velocity
    real(dp), intent(in) :: mean_particle_weight
    real(dp), intent(in) :: escape_boundary_count(6)
    real(dp), intent(in) :: escape_boundary_charge(6)

    error stop "DRIFT was built without MPI-HDF5 support"
  end subroutine write_dust_output_hdf5_spatial_mpi

  subroutine flush_dust_record_hdf5_spatial_mpi(path, flux, global_shape, global_lower, global_spacing, step, record_index)
    character(len=*), intent(in) :: path
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: global_shape(3)
    real(dp), intent(in) :: global_lower(3)
    real(dp), intent(in) :: global_spacing(3)
    integer, intent(in) :: step
    integer, intent(in) :: record_index

    error stop "DRIFT was built without MPI-HDF5 support"
  end subroutine flush_dust_record_hdf5_spatial_mpi

#endif

  subroutine write_product_metadata(file_id)
    use HDF5
    integer(HID_T), intent(in) :: file_id

    call write_string_attribute(file_id, "schema", "drift.dust_output")
    call write_string_attribute(file_id, "schema_version", "0.1.0-dev")
    call write_string_attribute(file_id, "schema_status", "draft")
    call write_string_attribute(file_id, "product", "dust_output.h5")
    call write_string_attribute(file_id, "unit_system", "SI")
  end subroutine write_product_metadata

  subroutine write_output_grid_group(file_id, flux)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    type(t_FluxAccumulator), intent(in) :: flux
    integer(HID_T) :: group_id
    integer :: hdferr
    real(dp), allocatable :: axis(:)

    if (.not. flux%enabled) return
    if (link_exists(file_id, "/grid")) return

    call h5gcreate_f(file_id, "/grid", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/grid)")
    call build_output_axis(flux%lower(1), flux%spacing(1), flux%grid_shape(1), axis)
    call write_real64_1d_output_dataset(group_id, "x", axis)
    call build_output_axis(flux%lower(2), flux%spacing(2), flux%grid_shape(2), axis)
    call write_real64_1d_output_dataset(group_id, "y", axis)
    call build_output_axis(flux%lower(3), flux%spacing(3), flux%grid_shape(3), axis)
    call write_real64_1d_output_dataset(group_id, "z", axis)
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/grid)")
  end subroutine write_output_grid_group

  subroutine build_output_axis(lower, spacing, count, axis)
    real(dp), intent(in) :: lower
    real(dp), intent(in) :: spacing
    integer, intent(in) :: count
    real(dp), allocatable, intent(out) :: axis(:)
    integer :: i

    allocate (axis(max(1, count)))
    do i = 1, size(axis)
      axis(i) = lower + (real(i, dp) - 0.5_dp) * spacing
    end do
  end subroutine build_output_axis

  subroutine write_particles_group(group_id, particles, particle_count)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    integer, allocatable :: ints(:)
    real(dp), allocatable :: reals(:)
    character(len=16), allocatable :: statuses(:)
    integer :: iparticle

    allocate (ints(particle_count), reals(particle_count), statuses(particle_count))
    do iparticle = 1, particle_count
      ints(iparticle) = particles(iparticle)%id
      reals(iparticle) = particles(iparticle)%weight
      statuses(iparticle) = status_name(particles(iparticle)%status)
    end do
    call write_int32_1d_dataset(group_id, "particle_id", ints)
    call write_real64_1d_output_dataset(group_id, "weight", reals)
    do iparticle = 1, particle_count
      reals(iparticle) = particles(iparticle)%radius
    end do
    call write_real64_1d_output_dataset(group_id, "size", reals)
    do iparticle = 1, particle_count
      reals(iparticle) = particles(iparticle)%mass
    end do
    call write_real64_1d_output_dataset(group_id, "mass", reals)
    do iparticle = 1, particle_count
      ints(iparticle) = particles(iparticle)%source_face
    end do
    call write_int32_1d_dataset(group_id, "source_face", ints)
    do iparticle = 1, particle_count
      reals(iparticle) = particles(iparticle)%source_area
    end do
    call write_real64_1d_output_dataset(group_id, "source_area", reals)
    do iparticle = 1, particle_count
      reals(iparticle) = particles(iparticle)%source_time
    end do
    call write_real64_1d_output_dataset(group_id, "source_time", reals)
    call write_string_1d_dataset(group_id, "status", statuses)
  end subroutine write_particles_group

  subroutine write_trajectory_group(group_id, particle_count, history)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    integer, intent(in) :: particle_count
    type(t_TrajectoryHistory), intent(in) :: history
    integer, allocatable :: record_count(:)
    integer, allocatable :: int_matrix(:, :)
    real(dp), allocatable :: matrix(:, :)
    integer :: max_records

    max_records = 1
    if (allocated(history%record_count)) then
      if (particle_count > 0) max_records = max(1, maxval(history%record_count(1:particle_count)))
    end if
    allocate (record_count(particle_count), matrix(particle_count, max_records), int_matrix(particle_count, max_records))
    record_count = 0
    matrix = 0.0_dp
    int_matrix = -1
    if (allocated(history%record_count) .and. particle_count > 0) then
      record_count = history%record_count(1:particle_count)
    end if
    call write_int32_1d_dataset(group_id, "record_count", record_count)
    call fill_trajectory_real_matrix(history, particle_count, max_records, "t", matrix)
    call write_real64_2d_output_dataset(group_id, "t", matrix)
    call fill_trajectory_real_matrix(history, particle_count, max_records, "x", matrix)
    call write_real64_2d_output_dataset(group_id, "x", matrix)
    call fill_trajectory_real_matrix(history, particle_count, max_records, "y", matrix)
    call write_real64_2d_output_dataset(group_id, "y", matrix)
    call fill_trajectory_real_matrix(history, particle_count, max_records, "z", matrix)
    call write_real64_2d_output_dataset(group_id, "z", matrix)
    call fill_trajectory_real_matrix(history, particle_count, max_records, "vx", matrix)
    call write_real64_2d_output_dataset(group_id, "vx", matrix)
    call fill_trajectory_real_matrix(history, particle_count, max_records, "vy", matrix)
    call write_real64_2d_output_dataset(group_id, "vy", matrix)
    call fill_trajectory_real_matrix(history, particle_count, max_records, "vz", matrix)
    call write_real64_2d_output_dataset(group_id, "vz", matrix)
    call fill_trajectory_real_matrix(history, particle_count, max_records, "Q", matrix)
    call write_real64_2d_output_dataset(group_id, "Q", matrix)
    call fill_trajectory_real_matrix(history, particle_count, max_records, "psi", matrix)
    call write_real64_2d_output_dataset(group_id, "psi", matrix)
    call fill_trajectory_cell_matrix(history, particle_count, max_records, int_matrix)
    call write_int32_2d_output_dataset(group_id, "cell_id", int_matrix)
  end subroutine write_trajectory_group

  subroutine fill_trajectory_real_matrix(history, particle_count, max_records, name, matrix)
    type(t_TrajectoryHistory), intent(in) :: history
    integer, intent(in) :: particle_count
    integer, intent(in) :: max_records
    character(len=*), intent(in) :: name
    real(dp), intent(inout) :: matrix(:, :)
    integer :: iparticle
    integer :: count

    matrix = 0.0_dp
    do iparticle = 1, particle_count
      count = min(history%record_count(iparticle), max_records)
      if (count <= 0) cycle
      select case (trim(name))
      case ("t")
        matrix(iparticle, 1:count) = history%t(iparticle, 1:count)
      case ("x")
        matrix(iparticle, 1:count) = history%x(iparticle, 1:count)
      case ("y")
        matrix(iparticle, 1:count) = history%y(iparticle, 1:count)
      case ("z")
        matrix(iparticle, 1:count) = history%z(iparticle, 1:count)
      case ("vx")
        matrix(iparticle, 1:count) = history%vx(iparticle, 1:count)
      case ("vy")
        matrix(iparticle, 1:count) = history%vy(iparticle, 1:count)
      case ("vz")
        matrix(iparticle, 1:count) = history%vz(iparticle, 1:count)
      case ("Q")
        matrix(iparticle, 1:count) = history%q(iparticle, 1:count)
      case ("psi")
        matrix(iparticle, 1:count) = history%psi(iparticle, 1:count)
      end select
    end do
  end subroutine fill_trajectory_real_matrix

  subroutine fill_trajectory_cell_matrix(history, particle_count, max_records, matrix)
    type(t_TrajectoryHistory), intent(in) :: history
    integer, intent(in) :: particle_count
    integer, intent(in) :: max_records
    integer, intent(inout) :: matrix(:, :)
    integer :: iparticle
    integer :: count

    matrix = -1
    do iparticle = 1, particle_count
      count = min(history%record_count(iparticle), max_records)
      if (count > 0) matrix(iparticle, 1:count) = history%cell_id(iparticle, 1:count)
    end do
  end subroutine fill_trajectory_cell_matrix

#ifdef DRIFT_ENABLE_MPI_HDF5
  subroutine write_particles_group_spatial_mpi(group_id, particles, particle_count)
    use HDF5
    include 'mpif.h'
    integer(HID_T), intent(in) :: group_id
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    integer, allocatable :: ints(:)
    real(dp), allocatable :: reals(:)
    character(len=16), allocatable :: statuses(:)
    integer :: iparticle
    integer :: local_offset
    integer :: mpi_rank
    integer :: total_count
    integer :: ierr

    if (particle_count < 0 .or. particle_count > size(particles)) error stop "particle_count outside particle array"
    call MPI_Comm_rank(MPI_COMM_WORLD, mpi_rank, ierr)
    call require_mpi_ok(ierr, "MPI_Comm_rank(particles)")
    call MPI_Allreduce(particle_count, total_count, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
    call require_mpi_ok(ierr, "MPI_Allreduce(particle count)")
    call MPI_Exscan(particle_count, local_offset, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
    call require_mpi_ok(ierr, "MPI_Exscan(particle offset)")
    if (mpi_rank == 0) local_offset = 0

    allocate (ints(max(1, particle_count)), reals(max(1, particle_count)), statuses(max(1, particle_count)))
    ints = 0
    reals = 0.0_dp
    statuses = "failed"

    do iparticle = 1, particle_count
      ints(iparticle) = particles(iparticle)%id
      reals(iparticle) = particles(iparticle)%weight
      statuses(iparticle) = status_name(particles(iparticle)%status)
    end do
    call write_int32_1d_dataset_mpi(group_id, "particle_id", ints, total_count, local_offset, particle_count)
    call write_real64_1d_dataset_mpi(group_id, "weight", reals, total_count, local_offset, particle_count)

    do iparticle = 1, particle_count
      reals(iparticle) = particles(iparticle)%radius
    end do
    call write_real64_1d_dataset_mpi(group_id, "size", reals, total_count, local_offset, particle_count)

    do iparticle = 1, particle_count
      reals(iparticle) = particles(iparticle)%mass
    end do
    call write_real64_1d_dataset_mpi(group_id, "mass", reals, total_count, local_offset, particle_count)

    do iparticle = 1, particle_count
      ints(iparticle) = particles(iparticle)%source_face
    end do
    call write_int32_1d_dataset_mpi(group_id, "source_face", ints, total_count, local_offset, particle_count)

    do iparticle = 1, particle_count
      reals(iparticle) = particles(iparticle)%source_area
    end do
    call write_real64_1d_dataset_mpi(group_id, "source_area", reals, total_count, local_offset, particle_count)

    do iparticle = 1, particle_count
      reals(iparticle) = particles(iparticle)%source_time
    end do
    call write_real64_1d_dataset_mpi(group_id, "source_time", reals, total_count, local_offset, particle_count)
    call write_string_1d_dataset_mpi(group_id, "status", statuses, total_count, local_offset, particle_count)
  end subroutine write_particles_group_spatial_mpi

  subroutine write_int32_1d_dataset_mpi(group_id, name, data, total_count, local_offset, local_count)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    integer, intent(in) :: data(:)
    integer, intent(in) :: total_count
    integer, intent(in) :: local_offset
    integer, intent(in), optional :: local_count
    integer(HID_T) :: space_id
    integer(HID_T) :: mem_space_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: dxpl_id
    integer(HSIZE_T) :: file_dims(1)
    integer(HSIZE_T) :: mem_dims(1)
    integer(HSIZE_T) :: start(1)
    integer(HSIZE_T) :: count(1)
    integer :: hdferr

    file_dims = [int(total_count, HSIZE_T)]
    mem_dims = [int(max(1, size(data)), HSIZE_T)]
    start = [int(local_offset, HSIZE_T)]
    count = [int(size(data), HSIZE_T)]
    if (present(local_count)) count = [int(local_count, HSIZE_T)]
    call h5screate_simple_f(1, file_dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_INTEGER, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(name)//")")
    call h5screate_simple_f(1, mem_dims, mem_space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f(mem "//trim(name)//")")
    call select_or_none(space_id, mem_space_id, start, count, hdferr)
    call require_ok(hdferr, "h5sselect_hyperslab_f("//trim(name)//")")
    call independent_xfer(dxpl_id)
    call h5dwrite_f(dataset_id, H5T_NATIVE_INTEGER, data, mem_dims, hdferr, &
      file_space_id=space_id, mem_space_id=mem_space_id, xfer_prp=dxpl_id)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call close_dataset_write_ids(dataset_id, space_id, mem_space_id, dxpl_id)
  end subroutine write_int32_1d_dataset_mpi

  subroutine write_real64_1d_dataset_mpi(group_id, name, data, total_count, local_offset, local_count)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: data(:)
    integer, intent(in) :: total_count
    integer, intent(in) :: local_offset
    integer, intent(in), optional :: local_count
    integer(HID_T) :: space_id
    integer(HID_T) :: mem_space_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: dxpl_id
    integer(HSIZE_T) :: file_dims(1)
    integer(HSIZE_T) :: mem_dims(1)
    integer(HSIZE_T) :: start(1)
    integer(HSIZE_T) :: count(1)
    integer :: hdferr

    file_dims = [int(total_count, HSIZE_T)]
    mem_dims = [int(max(1, size(data)), HSIZE_T)]
    start = [int(local_offset, HSIZE_T)]
    count = [int(size(data), HSIZE_T)]
    if (present(local_count)) count = [int(local_count, HSIZE_T)]
    call h5screate_simple_f(1, file_dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_DOUBLE, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(name)//")")
    call h5screate_simple_f(1, mem_dims, mem_space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f(mem "//trim(name)//")")
    call select_or_none(space_id, mem_space_id, start, count, hdferr)
    call require_ok(hdferr, "h5sselect_hyperslab_f("//trim(name)//")")
    call independent_xfer(dxpl_id)
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, data, mem_dims, hdferr, &
      file_space_id=space_id, mem_space_id=mem_space_id, xfer_prp=dxpl_id)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call close_dataset_write_ids(dataset_id, space_id, mem_space_id, dxpl_id)
  end subroutine write_real64_1d_dataset_mpi

  subroutine write_string_1d_dataset_mpi(group_id, name, data, total_count, local_offset, local_count)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: data(:)
    integer, intent(in) :: total_count
    integer, intent(in) :: local_offset
    integer, intent(in), optional :: local_count
    integer(HID_T) :: type_id
    integer(HID_T) :: space_id
    integer(HID_T) :: mem_space_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: dxpl_id
    integer(HSIZE_T) :: file_dims(1)
    integer(HSIZE_T) :: mem_dims(1)
    integer(HSIZE_T) :: start(1)
    integer(HSIZE_T) :: count(1)
    integer :: hdferr

    file_dims = [int(total_count, HSIZE_T)]
    mem_dims = [int(max(1, size(data)), HSIZE_T)]
    start = [int(local_offset, HSIZE_T)]
    count = [int(size(data), HSIZE_T)]
    if (present(local_count)) count = [int(local_count, HSIZE_T)]
    call h5tcopy_f(H5T_FORTRAN_S1, type_id, hdferr)
    call require_ok(hdferr, "h5tcopy_f("//trim(name)//")")
    call h5tset_size_f(type_id, int(len(data), SIZE_T), hdferr)
    call require_ok(hdferr, "h5tset_size_f("//trim(name)//")")
    call h5screate_simple_f(1, file_dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), type_id, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(name)//")")
    call h5screate_simple_f(1, mem_dims, mem_space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f(mem "//trim(name)//")")
    call select_or_none(space_id, mem_space_id, start, count, hdferr)
    call require_ok(hdferr, "h5sselect_hyperslab_f("//trim(name)//")")
    call independent_xfer(dxpl_id)
    call h5dwrite_f(dataset_id, type_id, data, mem_dims, hdferr, &
      file_space_id=space_id, mem_space_id=mem_space_id, xfer_prp=dxpl_id)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call close_dataset_write_ids(dataset_id, space_id, mem_space_id, dxpl_id)
    call h5tclose_f(type_id, hdferr)
    call require_ok(hdferr, "h5tclose_f")
  end subroutine write_string_1d_dataset_mpi

  subroutine create_collective_4d_dataset(group_id, name, type_id, dims, dataset_id)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    integer(HID_T), intent(in) :: type_id
    integer(HSIZE_T), intent(in) :: dims(4)
    integer(HID_T), intent(out) :: dataset_id
    integer(HID_T) :: space_id
    integer :: hdferr

    call h5screate_simple_f(4, dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), type_id, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
  end subroutine create_collective_4d_dataset

  subroutine select_or_none(file_space_id, mem_space_id, start, count, hdferr)
    use HDF5
    integer(HID_T), intent(in) :: file_space_id
    integer(HID_T), intent(in) :: mem_space_id
    integer(HSIZE_T), intent(in) :: start(:)
    integer(HSIZE_T), intent(in) :: count(:)
    integer, intent(out) :: hdferr
    integer(HSIZE_T), allocatable :: zero_start(:)

    if (any(count == 0_HSIZE_T)) then
      call h5sselect_none_f(file_space_id, hdferr)
      if (hdferr /= 0) return
      call h5sselect_none_f(mem_space_id, hdferr)
    else
      call h5sselect_hyperslab_f(file_space_id, H5S_SELECT_SET_F, start, count, hdferr)
      if (hdferr /= 0) return
      allocate (zero_start(size(count)))
      zero_start = 0_HSIZE_T
      call h5sselect_hyperslab_f(mem_space_id, H5S_SELECT_SET_F, zero_start, count, hdferr)
    end if
  end subroutine select_or_none

  subroutine collective_xfer(dxpl_id)
    use HDF5
    integer(HID_T), intent(out) :: dxpl_id
    integer :: hdferr

    call h5pcreate_f(H5P_DATASET_XFER_F, dxpl_id, hdferr)
    call require_ok(hdferr, "h5pcreate_f(dataset xfer)")
    call h5pset_dxpl_mpio_f(dxpl_id, H5FD_MPIO_COLLECTIVE_F, hdferr)
    call require_ok(hdferr, "h5pset_dxpl_mpio_f")
  end subroutine collective_xfer

  subroutine independent_xfer(dxpl_id)
    use HDF5
    integer(HID_T), intent(out) :: dxpl_id
    integer :: hdferr

    call h5pcreate_f(H5P_DATASET_XFER_F, dxpl_id, hdferr)
    call require_ok(hdferr, "h5pcreate_f(dataset xfer)")
    call h5pset_dxpl_mpio_f(dxpl_id, H5FD_MPIO_INDEPENDENT_F, hdferr)
    call require_ok(hdferr, "h5pset_dxpl_mpio_f(independent)")
  end subroutine independent_xfer

  subroutine close_dataset_write_ids(dataset_id, space_id, mem_space_id, dxpl_id)
    use HDF5
    integer(HID_T), intent(in) :: dataset_id
    integer(HID_T), intent(in) :: space_id
    integer(HID_T), intent(in) :: mem_space_id
    integer(HID_T), intent(in) :: dxpl_id
    integer :: hdferr

    call h5pclose_f(dxpl_id, hdferr)
    call require_ok(hdferr, "h5pclose_f(dataset xfer)")
    call h5sclose_f(mem_space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(mem)")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(file)")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine close_dataset_write_ids

  subroutine require_mpi_ok(status, context)
    include 'mpif.h'
    integer, intent(in) :: status
    character(len=*), intent(in) :: context

    if (status /= MPI_SUCCESS) then
      write (0, "(A,A)") "MPI error: ", trim(context)
      error stop "MPI operation failed"
    end if
  end subroutine require_mpi_ok
#endif

  subroutine write_diagnostics_group( &
    group_id, total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
    conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
    escape_boundary_count, escape_boundary_charge &
  )
    use HDF5
    integer(HID_T), intent(in) :: group_id
    real(dp), intent(in) :: total_generated_weight
    real(dp), intent(in) :: total_impact_weight
    real(dp), intent(in) :: total_escape_weight
    real(dp), intent(in) :: total_active_weight
    real(dp), intent(in) :: conservation_error
    real(dp), intent(in) :: mean_flight_time
    real(dp), intent(in) :: mean_flight_distance
    real(dp), intent(in) :: mean_charge
    real(dp), intent(in) :: mean_velocity
    real(dp), intent(in) :: escape_boundary_count(6)
    real(dp), intent(in) :: escape_boundary_charge(6)
    character(len=5) :: names(6)

    names = ["x_min", "x_max", "y_min", "y_max", "z_min", "z_max"]
    call write_real64_scalar_dataset(group_id, "total_emission_rate", total_generated_weight)
    call write_real64_scalar_dataset(group_id, "total_impact_rate", total_impact_weight)
    call write_real64_scalar_dataset(group_id, "total_escape_rate", total_escape_weight)
    call write_real64_scalar_dataset(group_id, "active_rate", total_active_weight)
    call write_real64_scalar_dataset(group_id, "particle_conservation_error", conservation_error)
    call write_real64_scalar_dataset(group_id, "mean_flight_time", mean_flight_time)
    call write_real64_scalar_dataset(group_id, "mean_flight_distance", mean_flight_distance)
    call write_real64_scalar_dataset(group_id, "mean_charge", mean_charge)
    call write_real64_scalar_dataset(group_id, "mean_velocity", mean_velocity)
    call write_string_1d_dataset(group_id, "escape_boundary_name", names)
    call write_real64_1d_output_dataset(group_id, "escape_boundary_count", escape_boundary_count)
    call write_real64_1d_output_dataset(group_id, "escape_boundary_charge", escape_boundary_charge)
  end subroutine write_diagnostics_group

  character(len=16) function status_name(status) result(name)
    integer, intent(in) :: status

    select case (status)
    case (0)
      name = "active"
    case (1)
      name = "escaped"
    case (2)
      name = "stuck"
    case default
      name = "failed"
    end select
  end function status_name

  logical function has_final_output_groups(file_id) result(has_groups)
    use HDF5
    integer(HID_T), intent(in) :: file_id

    has_groups = link_exists(file_id, "/particles") .or. &
      link_exists(file_id, "/trajectory") .or. &
      link_exists(file_id, "/dust_density") .or. &
      link_exists(file_id, "/dust_flux") .or. &
      link_exists(file_id, "/dust_charge_flux") .or. &
      link_exists(file_id, "/dust_volume_flux") .or. &
      link_exists(file_id, "/grid_accumulation") .or. &
      link_exists(file_id, "/diagnostics")
  end function has_final_output_groups

end module drift_hdf5_io
