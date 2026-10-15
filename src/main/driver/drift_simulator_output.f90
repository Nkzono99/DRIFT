module drift_simulator_output
  use drift_charging_transient, only: write_charging_diagnostics
  use drift_config, only: t_DriftConfig
  use drift_hdf5_io, only: flush_dust_record_hdf5, flush_dust_record_hdf5_spatial_mpi, write_dust_output_hdf5, &
    write_dust_output_hdf5_spatial_mpi
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_output, only: ensure_output_directory, write_escape_diagnostics
  use drift_simulation_types, only: t_FluxAccumulator
  implicit none
  private
  public :: flush_hdf5_record_if_requested
  public :: write_hdf5_output_if_requested
  public :: write_text_diagnostics

contains

  subroutine write_text_diagnostics( &
    output_directory, particle_count, mpi_rank, mpi_world_size, local_macro_particles_per_step, &
    total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
    mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
    escape_boundary_count, escape_boundary_charge, max_steps, dt, &
    ohhelp_maxlocalp, ohhelp_final_pbase, ohhelp_sdid, ohhelp_peak_primary_count, &
    ohhelp_peak_secondary_count, ohhelp_peak_total_count, ohhelp_refresh_count, &
    ohhelp_weight_update_count, ohhelp_region_weights, ohhelp_advance_region_seconds, &
    ohhelp_advance_region_particles, ohhelp_last_advance_region_seconds, ohhelp_last_advance_region_particles, &
    ohhelp_field_fsizes, ohhelp_charging_fsizes, ohhelp_field_storage_elements, ohhelp_charging_storage_elements, &
    runtime_total_seconds, runtime_setup_seconds, runtime_loop_seconds, runtime_inject_seconds, &
    runtime_transbound_seconds, runtime_refresh_seconds, runtime_sync_seconds, runtime_advance_seconds, &
    runtime_output_seconds, runtime_final_output_seconds &
  )
    character(len=*), intent(in) :: output_directory
    integer, intent(in) :: particle_count
    integer, intent(in) :: mpi_rank
    integer, intent(in) :: mpi_world_size
    integer, intent(in) :: local_macro_particles_per_step
    real(dp), intent(in) :: total_generated_weight
    real(dp), intent(in) :: total_impact_weight
    real(dp), intent(in) :: total_escape_weight
    real(dp), intent(in) :: total_active_weight
    real(dp), intent(in) :: mean_flight_time
    real(dp), intent(in) :: mean_flight_distance
    real(dp), intent(in) :: mean_charge
    real(dp), intent(in) :: mean_velocity
    real(dp), intent(in) :: escape_boundary_count(6)
    real(dp), intent(in) :: escape_boundary_charge(6)
    integer, intent(in) :: max_steps
    real(dp), intent(in) :: dt
    integer, intent(in), optional :: ohhelp_maxlocalp
    integer, intent(in), optional :: ohhelp_final_pbase(3)
    integer, intent(in), optional :: ohhelp_sdid(2)
    integer, intent(in), optional :: ohhelp_peak_primary_count
    integer, intent(in), optional :: ohhelp_peak_secondary_count
    integer, intent(in), optional :: ohhelp_peak_total_count
    integer, intent(in), optional :: ohhelp_refresh_count
    integer, intent(in), optional :: ohhelp_weight_update_count
    real(dp), intent(in), optional :: ohhelp_region_weights(:)
    real(dp), intent(in), optional :: ohhelp_advance_region_seconds(:)
    integer, intent(in), optional :: ohhelp_advance_region_particles(:)
    real(dp), intent(in), optional :: ohhelp_last_advance_region_seconds(:)
    integer, intent(in), optional :: ohhelp_last_advance_region_particles(:)
    integer, intent(in), optional :: ohhelp_field_fsizes(:, :)
    integer, intent(in), optional :: ohhelp_charging_fsizes(:, :)
    integer, intent(in), optional :: ohhelp_field_storage_elements(:)
    integer, intent(in), optional :: ohhelp_charging_storage_elements(:)
    real(dp), intent(in), optional :: runtime_total_seconds
    real(dp), intent(in), optional :: runtime_setup_seconds
    real(dp), intent(in), optional :: runtime_loop_seconds
    real(dp), intent(in), optional :: runtime_inject_seconds
    real(dp), intent(in), optional :: runtime_transbound_seconds
    real(dp), intent(in), optional :: runtime_refresh_seconds
    real(dp), intent(in), optional :: runtime_sync_seconds
    real(dp), intent(in), optional :: runtime_advance_seconds
    real(dp), intent(in), optional :: runtime_output_seconds
    real(dp), intent(in), optional :: runtime_final_output_seconds
    integer :: diagnostics_unit
    character(len=512) :: diagnostics_path

    diagnostics_path = trim(output_directory)//"/drift_diagnostics.txt"
    open (newunit=diagnostics_unit, file=trim(diagnostics_path), status="replace", action="write")
    write (diagnostics_unit, "(A,I0)") "particle_count=", particle_count
    write (diagnostics_unit, "(A,I0)") "mpi_rank=", mpi_rank
    write (diagnostics_unit, "(A,I0)") "mpi_world_size=", mpi_world_size
    write (diagnostics_unit, "(A,I0)") "local_macro_particles_per_step=", local_macro_particles_per_step
    write (diagnostics_unit, "(A,ES24.16)") "total_generated_weight=", total_generated_weight
    write (diagnostics_unit, "(A,ES24.16)") "total_emission_rate=", total_generated_weight
    write (diagnostics_unit, "(A,ES24.16)") "total_impact_rate=", total_impact_weight
    write (diagnostics_unit, "(A,ES24.16)") "total_escape_rate=", total_escape_weight
    write (diagnostics_unit, "(A,ES24.16)") "active_rate=", total_active_weight
    write (diagnostics_unit, "(A,ES24.16)") "particle_conservation_error=", &
      total_generated_weight - total_impact_weight - total_escape_weight - total_active_weight
    write (diagnostics_unit, "(A,ES24.16)") "mean_flight_time=", mean_flight_time
    write (diagnostics_unit, "(A,ES24.16)") "mean_flight_distance=", mean_flight_distance
    write (diagnostics_unit, "(A,ES24.16)") "mean_charge=", mean_charge
    write (diagnostics_unit, "(A,ES24.16)") "mean_velocity=", mean_velocity
    call write_escape_diagnostics(diagnostics_unit, escape_boundary_count, escape_boundary_charge)
    write (diagnostics_unit, "(A,I0)") "max_steps=", max_steps
    write (diagnostics_unit, "(A,ES24.16)") "dt=", dt
    if (present(ohhelp_maxlocalp)) write (diagnostics_unit, "(A,I0)") "ohhelp_maxlocalp=", ohhelp_maxlocalp
    if (present(ohhelp_final_pbase)) then
      write (diagnostics_unit, "(A,3(I0,:,','))") "ohhelp_final_pbase=", ohhelp_final_pbase
    end if
    if (present(ohhelp_sdid)) write (diagnostics_unit, "(A,2(I0,:,','))") "ohhelp_sdid=", ohhelp_sdid
    if (present(ohhelp_peak_primary_count)) then
      write (diagnostics_unit, "(A,I0)") "ohhelp_peak_primary_count=", ohhelp_peak_primary_count
    end if
    if (present(ohhelp_peak_secondary_count)) then
      write (diagnostics_unit, "(A,I0)") "ohhelp_peak_secondary_count=", ohhelp_peak_secondary_count
    end if
    if (present(ohhelp_peak_total_count)) then
      write (diagnostics_unit, "(A,I0)") "ohhelp_peak_total_count=", ohhelp_peak_total_count
    end if
    if (present(ohhelp_maxlocalp) .and. present(ohhelp_peak_total_count)) then
      if (ohhelp_maxlocalp > 0) then
        write (diagnostics_unit, "(A,ES24.16)") "ohhelp_peak_capacity_fraction=", &
          real(ohhelp_peak_total_count, dp) / real(ohhelp_maxlocalp, dp)
      end if
    end if
    if (present(ohhelp_refresh_count)) write (diagnostics_unit, "(A,I0)") "ohhelp_refresh_count=", ohhelp_refresh_count
    if (present(ohhelp_weight_update_count)) then
      write (diagnostics_unit, "(A,I0)") "ohhelp_weight_update_count=", ohhelp_weight_update_count
    end if
    if (present(ohhelp_field_fsizes)) then
      write (diagnostics_unit, "(A,6(I0,:,','))") "ohhelp_field_fsizes=", ohhelp_field_fsizes
    end if
    if (present(ohhelp_charging_fsizes)) then
      write (diagnostics_unit, "(A,6(I0,:,','))") "ohhelp_charging_fsizes=", ohhelp_charging_fsizes
    end if
    if (present(ohhelp_field_storage_elements)) then
      write (diagnostics_unit, "(A,*(I0,:,','))") "ohhelp_field_storage_elements=", ohhelp_field_storage_elements
    end if
    if (present(ohhelp_charging_storage_elements)) then
      write (diagnostics_unit, "(A,*(I0,:,','))") "ohhelp_charging_storage_elements=", ohhelp_charging_storage_elements
    end if
    if (present(ohhelp_region_weights)) then
      write (diagnostics_unit, "(A,*(ES24.16,:,','))") "ohhelp_region_weights=", ohhelp_region_weights
    end if
    if (present(ohhelp_advance_region_seconds)) then
      write (diagnostics_unit, "(A,*(ES24.16,:,','))") &
        "ohhelp_advance_region_seconds=", ohhelp_advance_region_seconds
    end if
    if (present(ohhelp_advance_region_particles)) then
      write (diagnostics_unit, "(A,*(I0,:,','))") "ohhelp_advance_region_particles=", ohhelp_advance_region_particles
    end if
    if (present(ohhelp_last_advance_region_seconds)) then
      write (diagnostics_unit, "(A,*(ES24.16,:,','))") &
        "ohhelp_last_advance_region_seconds=", ohhelp_last_advance_region_seconds
    end if
    if (present(ohhelp_last_advance_region_particles)) then
      write (diagnostics_unit, "(A,*(I0,:,','))") &
        "ohhelp_last_advance_region_particles=", ohhelp_last_advance_region_particles
    end if
    if (present(runtime_total_seconds)) write (diagnostics_unit, "(A,ES24.16)") &
      "runtime_total_seconds=", runtime_total_seconds
    if (present(runtime_setup_seconds)) write (diagnostics_unit, "(A,ES24.16)") &
      "runtime_setup_seconds=", runtime_setup_seconds
    if (present(runtime_loop_seconds)) write (diagnostics_unit, "(A,ES24.16)") &
      "runtime_loop_seconds=", runtime_loop_seconds
    if (present(runtime_inject_seconds)) write (diagnostics_unit, "(A,ES24.16)") &
      "runtime_inject_seconds=", runtime_inject_seconds
    if (present(runtime_transbound_seconds)) write (diagnostics_unit, "(A,ES24.16)") &
      "runtime_transbound_seconds=", runtime_transbound_seconds
    if (present(runtime_refresh_seconds)) write (diagnostics_unit, "(A,ES24.16)") &
      "runtime_refresh_seconds=", runtime_refresh_seconds
    if (present(runtime_sync_seconds)) write (diagnostics_unit, "(A,ES24.16)") &
      "runtime_sync_seconds=", runtime_sync_seconds
    if (present(runtime_advance_seconds)) write (diagnostics_unit, "(A,ES24.16)") &
      "runtime_advance_seconds=", runtime_advance_seconds
    if (present(runtime_output_seconds)) write (diagnostics_unit, "(A,ES24.16)") &
      "runtime_output_seconds=", runtime_output_seconds
    if (present(runtime_final_output_seconds)) write (diagnostics_unit, "(A,ES24.16)") &
      "runtime_final_output_seconds=", runtime_final_output_seconds
    call write_charging_diagnostics(diagnostics_unit)
    close (diagnostics_unit)
  end subroutine write_text_diagnostics

  subroutine flush_hdf5_record_if_requested( &
    config, output_directory, rank_directory_enabled, spatial_enabled, global_flux, flux, step &
  )
    type(t_DriftConfig), intent(in) :: config
    character(len=*), intent(in) :: output_directory
    logical, intent(in) :: rank_directory_enabled
    logical, intent(in) :: spatial_enabled
    type(t_FluxAccumulator), intent(in) :: global_flux
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: step
    character(len=512) :: output_path
    character(len=512) :: output_parent

    if (.not. flux%enabled) return
    if (flux%record_count <= 0) return

    if (rank_directory_enabled .and. spatial_enabled .and. global_flux%enabled) then
      output_path = resolved_hdf5_output_path(config, config%output_directory, .false.)
    else
      output_path = resolved_hdf5_output_path(config, output_directory, rank_directory_enabled)
    end if
    output_parent = parent_directory(trim(output_path))
    if (len_trim(output_parent) > 0) call ensure_output_directory(trim(output_parent))
    if (rank_directory_enabled .and. spatial_enabled .and. global_flux%enabled) then
      call flush_dust_record_hdf5_spatial_mpi( &
        trim(output_path), flux, global_flux%grid_shape, global_flux%lower, global_flux%spacing, &
        step, flux%record_count - 1 &
      )
    else
      call flush_dust_record_hdf5(trim(output_path), flux, step, flux%record_count - 1)
    end if
  end subroutine flush_hdf5_record_if_requested

  subroutine write_hdf5_output_if_requested( &
    config, output_directory, rank_directory_enabled, spatial_enabled, global_flux, &
    particles, particle_count, flux, &
    total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
    conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
    mean_particle_weight, escape_boundary_count, escape_boundary_charge &
  )
    type(t_DriftConfig), intent(in) :: config
    character(len=*), intent(in) :: output_directory
    logical, intent(in) :: rank_directory_enabled
    logical, intent(in) :: spatial_enabled
    type(t_FluxAccumulator), intent(in) :: global_flux
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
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
    real(dp), intent(in) :: mean_particle_weight
    real(dp), intent(in) :: escape_boundary_count(6)
    real(dp), intent(in) :: escape_boundary_charge(6)
    character(len=512) :: output_path
    character(len=512) :: output_parent

    if (rank_directory_enabled .and. spatial_enabled .and. global_flux%enabled) then
      output_path = resolved_hdf5_output_path(config, config%output_directory, .false.)
    else
      output_path = resolved_hdf5_output_path(config, output_directory, rank_directory_enabled)
    end if
    output_parent = parent_directory(trim(output_path))
    if (len_trim(output_parent) > 0) call ensure_output_directory(trim(output_parent))
    if (rank_directory_enabled .and. spatial_enabled .and. global_flux%enabled) then
      call write_dust_output_hdf5_spatial_mpi( &
        trim(output_path), particles, particle_count, flux, global_flux%grid_shape, global_flux%lower, global_flux%spacing, &
        total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
        conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
        mean_particle_weight, escape_boundary_count, escape_boundary_charge &
      )
    else
      call write_dust_output_hdf5( &
        trim(output_path), particles, particle_count, flux, &
        total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
        conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
        escape_boundary_count, escape_boundary_charge &
      )
    end if
  end subroutine write_hdf5_output_if_requested

  pure function resolved_hdf5_output_path(config, output_directory, rank_directory_enabled) result(output_path)
    type(t_DriftConfig), intent(in) :: config
    character(len=*), intent(in) :: output_directory
    logical, intent(in) :: rank_directory_enabled
    character(len=512) :: output_path

    if (len_trim(config%output_hdf5) == 0) then
      output_path = trim(output_directory)//"/dust_output.h5"
    else if (rank_directory_enabled) then
      output_path = trim(output_directory)//"/"//trim(basename(config%output_hdf5))
    else
      output_path = trim(config%output_hdf5)
    end if
  end function resolved_hdf5_output_path

  pure function parent_directory(path) result(parent)
    character(len=*), intent(in) :: path
    character(len=512) :: parent
    integer :: index_slash
    integer :: pos

    parent = ""
    do pos = len_trim(path), 1, -1
      if (path(pos:pos) == "/") then
        index_slash = pos
        if (index_slash > 1) parent = path(:index_slash - 1)
        return
      end if
    end do
  end function parent_directory

  pure function basename(path) result(name)
    character(len=*), intent(in) :: path
    character(len=512) :: name
    integer :: pos

    name = trim(path)
    do pos = len_trim(path), 1, -1
      if (path(pos:pos) == "/") then
        if (pos < len_trim(path)) then
          name = path(pos + 1:)
        else
          name = "dust_output.h5"
        end if
        return
      end if
    end do
  end function basename

end module drift_simulator_output
