module drift_simulator
  use drift_config, only: t_DriftConfig
  use drift_domain_decomposition, only: initialize_spatial_decomposition, t_SpatialDecomposition
  use drift_field, only: t_UniformField
  use drift_finbound_collision, only: destroy_finbound_geometry, t_FinboundCollisionGeometry
  use drift_hdf5_io, only: read_field_snapshot_hdf5_spatial, read_field_snapshot_metadata_hdf5, &
    read_finbound_primitives_hdf5, read_release_kernel_sampler_hdf5, read_surface_mesh_hdf5
  use drift_integrator, only: advance_uniform_particle
  use drift_kinds, only: dp
  use drift_ohhelp_constants, only: OHHELP_PRIMARY, OHHELP_REGION_COUNT, OHH_PRIMARY_MODE
  use drift_ohhelp_regions, only: refresh_ohhelp_region_inputs, t_OhhelpRegionSet
  use drift_ohhelp_runtime, only: configure_ohhelp_runtime_state, initialize_ohhelp_runtime_state, t_OhhelpRuntimeState
  use drift_particle, only: t_DustParticle
  use drift_parallel_runtime, only: configure_launch_table_spatial, effective_output_directory, resolve_parallel_runtime
  use drift_particle_advance_options, only: configure_particle_advance_options
  use drift_simulation_accumulators, only: append_flux_record, initialize_flux_accumulator, initialize_flux_records, &
    particle_weight_by_status, particle_weighted_means
  use drift_simulation_output, only: ensure_output_directory
  use drift_simulation_history, only: append_trajectory_snapshot, initialize_trajectory_history
  use drift_simulation_particles, only: t_ParticleAdvanceOptions
  use drift_random, only: initialize_random_seed
  use drift_simulator_output, only: flush_hdf5_record_if_requested, write_hdf5_output_if_requested, &
    write_text_diagnostics
  use drift_simulator_ohhelp, only: advance_ohhelp_particle_buffer, compact_ohhelp_particle_view_to_inactive, &
    inject_ohhelp_particles_to_primary, materialize_ohhelp_particle_view, prepare_ohhelp_for_output, &
    sync_ohhelp_particles_before_advance, transbound_ohhelp_particle_buffer
  use drift_simulation_types, only: t_ChargingTable, t_DriftSimulation, t_FieldGrid, t_FluxAccumulator, &
    t_LaunchTable, t_SurfaceMesh, t_TrajectoryHistory
  use drift_spatial_grid_slices, only: copy_field_grid_geometry, slice_flux_accumulator_spatial
  implicit none
  private

  public :: t_DriftSimulation
  public :: run_uniform_steps
  public :: run_configured_simulation

contains

  pure subroutine run_uniform_steps(particle, simulation, nsteps)
    type(t_DustParticle), intent(inout) :: particle
    type(t_DriftSimulation), intent(inout) :: simulation
    integer, intent(in) :: nsteps
    integer :: istep

    do istep = 1, max(0, nsteps)
      call advance_uniform_particle(particle, simulation%field, simulation%dt)
      simulation%step = simulation%step + 1
    end do
  end subroutine run_uniform_steps

  subroutine run_configured_simulation(config)
    type(t_DriftConfig), intent(in) :: config
    type(t_UniformField) :: field
    type(t_DustParticle), allocatable :: particles(:)
    integer :: max_particles
    integer(kind=8) :: ohhelp_global_particle_limit
    integer :: max_records
    integer :: max_output_records
    integer :: particle_record_interval
    integer :: particle_count
    integer :: next_particle_id
    integer :: mpi_rank
    integer :: mpi_world_size
    integer :: local_macro_particles_per_step
    integer :: step
    integer :: generated_this_step
    integer :: old_particle_count
    real(dp) :: particle_weight
    real(dp) :: total_generated_weight
    real(dp) :: total_active_weight
    real(dp) :: total_escape_weight
    real(dp) :: total_impact_weight
    real(dp) :: generated_charge
    real(dp) :: generated_volume
    real(dp) :: step_generated_charge
    real(dp) :: step_generated_volume
    real(dp) :: step_generated_weight
    real(dp) :: escape_boundary_count(6)
    real(dp) :: escape_boundary_charge(6)
    real(dp) :: impact_boundary_count(6)
    real(dp) :: impact_boundary_charge(6)
    real(dp) :: impact_boundary_volume(6)
    real(dp) :: mean_flight_time
    real(dp) :: mean_flight_distance
    real(dp) :: mean_charge
    real(dp) :: mean_velocity
    real(dp) :: mean_particle_weight
    type(t_FluxAccumulator) :: flux
    type(t_FluxAccumulator) :: global_flux
    type(t_FluxAccumulator) :: flux_template
    type(t_LaunchTable) :: launch_table
    type(t_FieldGrid) :: field_grid
    type(t_FieldGrid) :: global_field_grid
    type(t_FieldGrid) :: local_field_grid
    type(t_FieldGrid) :: ownership_field_grid
    type(t_SurfaceMesh) :: surface_mesh
    type(t_FinboundCollisionGeometry) :: finbound_geometry
    type(t_TrajectoryHistory) :: trajectory_history
    type(t_ParticleAdvanceOptions) :: particle_options
    type(t_SpatialDecomposition) :: spatial_decomp
    type(t_SpatialDecomposition) :: flux_decomp
    type(t_OhhelpRuntimeState) :: ohhelp_state
    type(t_OhhelpRegionSet) :: ohhelp_regions
    character(len=512) :: output_directory
    logical :: rank_directory_enabled
    logical :: particle_records_enabled
    logical :: spatial_enabled
    logical :: ohhelp_particles_materialized
    logical :: ohhelp_refresh_required
    logical :: ohhelp_region_active(OHHELP_REGION_COUNT)
    integer :: size_bin_count
    integer :: ohhelp_mode
    integer :: ohhelp_region_first(OHHELP_REGION_COUNT)
    integer :: ohhelp_region_last(OHHELP_REGION_COUNT)
    integer :: ohhelp_peak_primary_count
    integer :: ohhelp_peak_secondary_count
    integer :: ohhelp_peak_total_count
    integer :: ohhelp_refresh_count

    field = t_UniformField(electric=config%electric_field, magnetic=config%magnetic_field)
    call configure_particle_advance_options(config, particle_options)
    call resolve_parallel_runtime(config, mpi_rank, mpi_world_size)
    local_macro_particles_per_step = config%macro_particles_per_step
    call initialize_random_seed(config%random_seed, mpi_rank)
    call read_release_kernel_if_available(config, launch_table)
    call read_field_snapshot_metadata_if_available(trim(config%field_snapshot), field_grid)
    if (field_grid%enabled) global_field_grid = field_grid
    if (.not. field_grid%enabled) then
      error stop "DRIFT configured simulation is MPI/OhHelp-only and requires fields.field_snapshot"
    end if
    spatial_enabled = .true.
    rank_directory_enabled = mpi_world_size > 1
    call effective_output_directory( &
      config%output_directory, mpi_rank, mpi_world_size, rank_directory_enabled, output_directory &
    )
    call initialize_spatial_decomposition( &
      field_grid%shape, config%parallel_nodes, mpi_rank, spatial_decomp, ghost_width=1 &
    )
    call copy_field_grid_geometry(field_grid, ownership_field_grid)
    call configure_launch_table_spatial(launch_table, field_grid, mpi_rank, config%parallel_nodes)
    if (launch_table%enabled) then
      if (launch_table%total_rate <= 0.0_dp) local_macro_particles_per_step = 0
    end if
    call validate_charging_lut_if_required(config, field_grid)
    size_bin_count = configured_size_bin_count(launch_table)
    if (config%force_image .or. config%force_near_surface) then
      call read_surface_mesh_if_available(trim(config%field_snapshot), surface_mesh)
    end if
    call read_finbound_primitives_if_available(trim(config%field_snapshot), finbound_geometry)
    call initialize_flux_accumulator(flux, config, size_bin_count, field_grid)
    if (flux%enabled) flux_template = flux
    call read_field_snapshot_hdf5_spatial( &
      trim(config%field_snapshot), spatial_decomp, local_field_grid, include_ghost=.true. &
    )
    field_grid = local_field_grid
    if (flux%enabled) then
      call initialize_spatial_decomposition(flux%grid_shape, config%parallel_nodes, mpi_rank, flux_decomp, ghost_width=0)
      call slice_flux_accumulator_spatial(flux, flux_decomp, global_flux)
      flux = global_flux
    end if
    max_output_records = configured_output_record_count(config)
    call initialize_flux_records(flux, max_output_records)
    max_particles = configured_initial_particle_capacity(config, local_macro_particles_per_step)
    particle_records_enabled = config%output_particle_records > 0
    max_records = configured_particle_max_records(config)
    particle_record_interval = configured_particle_record_interval(config, max_records)
    allocate (particles(max_particles))
    call initialize_trajectory_history(trajectory_history, max_particles, max_records)
    ohhelp_mode = OHH_PRIMARY_MODE
    ohhelp_global_particle_limit = int( &
      configured_particle_id_stride(config, config%macro_particles_per_step), kind=8 &
    ) * int(max(1, mpi_world_size), kind=8)
    call configure_ohhelp_runtime_state( &
      ohhelp_state, ownership_field_grid%shape, config%parallel_nodes, config%periodic_axes, &
      max_particles, nspec=size_bin_count, global_particle_limit=ohhelp_global_particle_limit, &
      min_particle_margin=max(1, config%macro_particles_per_step) &
    )
    call initialize_ohhelp_runtime_state(ohhelp_state)
    call refresh_ohhelp_region_inputs( &
      ohhelp_regions, ownership_field_grid%shape, config%parallel_nodes, ohhelp_state%sdid, ohhelp_state%sdoms, &
      global_field_grid, t_ChargingTable(), flux_template, finbound_geometry, &
      ghost_width=1, include_ghost=.true., field_snapshot_path=trim(config%field_snapshot), &
      charging_lut_path=trim(config%charging_lut), release_kernel_path=trim(config%source_release_kernel), &
      broadcast_secondary=.true., ohhelp_fsizes=ohhelp_state%fsizes, ohhelp_nspec=ohhelp_state%nspec &
    )
    particle_count = 0
    ohhelp_particles_materialized = .false.
    ohhelp_peak_primary_count = 0
    ohhelp_peak_secondary_count = 0
    ohhelp_peak_total_count = 0
    ohhelp_refresh_count = 0
    call update_ohhelp_particle_profile( &
      ohhelp_state, ohhelp_peak_primary_count, ohhelp_peak_secondary_count, ohhelp_peak_total_count &
    )
    next_particle_id = mpi_rank * configured_particle_id_stride(config, config%macro_particles_per_step) + 1
    total_generated_weight = 0.0_dp
    total_escape_weight = 0.0_dp
    total_impact_weight = 0.0_dp
    generated_charge = 0.0_dp
    generated_volume = 0.0_dp
    escape_boundary_count = 0.0_dp
    escape_boundary_charge = 0.0_dp
    impact_boundary_count = 0.0_dp
    impact_boundary_charge = 0.0_dp
    impact_boundary_volume = 0.0_dp

    call ensure_output_directory(trim(output_directory))

    do step = 0, config%max_steps
      if (ohhelp_particles_materialized) then
        call compact_ohhelp_particle_view_to_inactive(particles, particle_count)
        ohhelp_particles_materialized = .false.
      end if
      old_particle_count = particle_count
      call inject_ohhelp_particles_to_primary( &
        config, launch_table, ohhelp_state, ownership_field_grid, config%parallel_nodes, next_particle_id, step, &
        generated_this_step, local_macro_particles_per_step, particle_weight, step_generated_weight, &
        step_generated_charge, step_generated_volume, ohhelp_regions%flux(OHHELP_PRIMARY) &
      )
      call update_ohhelp_particle_profile( &
        ohhelp_state, ohhelp_peak_primary_count, ohhelp_peak_secondary_count, ohhelp_peak_total_count &
      )
      if (generated_this_step > 0) then
        total_generated_weight = total_generated_weight + step_generated_weight
        generated_charge = generated_charge + step_generated_charge
        generated_volume = generated_volume + step_generated_volume
      end if
      if (source_emission_step_active(config, launch_table, step)) then
        call transbound_ohhelp_particle_buffer( &
          ohhelp_state, particles, particle_count, ownership_field_grid, config%dt, ohhelp_mode, ohhelp_refresh_required, &
          refresh_counts=.false. &
        )
        call update_ohhelp_particle_profile( &
          ohhelp_state, ohhelp_peak_primary_count, ohhelp_peak_secondary_count, ohhelp_peak_total_count &
        )
        if (ohhelp_refresh_required) then
          ohhelp_refresh_count = ohhelp_refresh_count + 1
          call refresh_ohhelp_region_inputs( &
            ohhelp_regions, ownership_field_grid%shape, config%parallel_nodes, ohhelp_state%sdid, ohhelp_state%sdoms, &
            global_field_grid, t_ChargingTable(), flux_template, finbound_geometry, &
            ghost_width=1, include_ghost=.true., field_snapshot_path=trim(config%field_snapshot), &
            charging_lut_path=trim(config%charging_lut), release_kernel_path=trim(config%source_release_kernel), &
            broadcast_secondary=.true., ohhelp_fsizes=ohhelp_state%fsizes, ohhelp_nspec=ohhelp_state%nspec &
          )
          ohhelp_regions%flux(OHHELP_PRIMARY) = flux
        end if
      end if

      call prepare_ohhelp_for_output( &
        ohhelp_regions, flux, escape_boundary_count, escape_boundary_charge, total_escape_weight, &
        impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight &
      )
      if (particle_records_enabled .and. &
          should_record_particle_step(step, config%max_steps, particle_record_interval)) then
        call materialize_ohhelp_particle_view(ohhelp_state, ownership_field_grid, particles, particle_count, config%dt)
        ohhelp_particles_materialized = .true.
        call append_trajectory_snapshot(trajectory_history, particles, particle_count, real(step, dp) * config%dt, flux)
        call compact_ohhelp_particle_view_to_inactive(particles, particle_count)
        ohhelp_particles_materialized = .false.
      end if
      if (mod(step, max(1, config%output_interval)) == 0) then
        call append_flux_record(flux, step)
        call flush_hdf5_record_if_requested( &
          config, trim(output_directory), rank_directory_enabled, spatial_enabled, flux_template, flux, step &
        )
      else if (step == config%max_steps) then
        call append_flux_record(flux, step)
        call flush_hdf5_record_if_requested( &
          config, trim(output_directory), rank_directory_enabled, spatial_enabled, flux_template, flux, step &
        )
      end if
      if (step == config%max_steps) exit

      call sync_ohhelp_particles_before_advance( &
        ohhelp_state, particles, particle_count, ownership_field_grid, config%parallel_nodes, config%dt, &
        ohhelp_regions, old_particle_count + 1, ohhelp_region_active, ohhelp_region_first, ohhelp_region_last &
      )
      call update_ohhelp_particle_profile( &
        ohhelp_state, ohhelp_peak_primary_count, ohhelp_peak_secondary_count, ohhelp_peak_total_count &
      )
      call advance_ohhelp_particle_buffer( &
        ohhelp_state, particles, particle_count, ownership_field_grid, config%parallel_nodes, config%dt, &
        ohhelp_region_active, ohhelp_region_first, ohhelp_region_last, field, particle_options, &
        ohhelp_regions%field_grid, ohhelp_regions%charging_table, trim(config%charging_mode), surface_mesh, &
        ohhelp_regions%finbound_geometry, ohhelp_regions%escape_boundary_count, &
        ohhelp_regions%escape_boundary_charge, ohhelp_regions%total_escape_weight, &
        ohhelp_regions%impact_boundary_count, ohhelp_regions%impact_boundary_charge, &
        ohhelp_regions%impact_boundary_volume, ohhelp_regions%total_impact_weight, ohhelp_regions%flux &
      )
      call update_ohhelp_particle_profile( &
        ohhelp_state, ohhelp_peak_primary_count, ohhelp_peak_secondary_count, ohhelp_peak_total_count &
      )
      call transbound_ohhelp_particle_buffer( &
        ohhelp_state, particles, particle_count, ownership_field_grid, config%dt, ohhelp_mode, ohhelp_refresh_required &
      )
      call update_ohhelp_particle_profile( &
        ohhelp_state, ohhelp_peak_primary_count, ohhelp_peak_secondary_count, ohhelp_peak_total_count &
      )
      if (ohhelp_refresh_required) then
        ohhelp_refresh_count = ohhelp_refresh_count + 1
        call refresh_ohhelp_region_inputs( &
          ohhelp_regions, ownership_field_grid%shape, config%parallel_nodes, ohhelp_state%sdid, ohhelp_state%sdoms, &
          global_field_grid, t_ChargingTable(), flux_template, finbound_geometry, &
          ghost_width=1, include_ghost=.true., field_snapshot_path=trim(config%field_snapshot), &
          charging_lut_path=trim(config%charging_lut), release_kernel_path=trim(config%source_release_kernel), &
          broadcast_secondary=.true., ohhelp_fsizes=ohhelp_state%fsizes, ohhelp_nspec=ohhelp_state%nspec &
        )
        ohhelp_regions%flux(OHHELP_PRIMARY) = flux
      end if
    end do

    if (.not. ohhelp_particles_materialized) then
      call materialize_ohhelp_particle_view(ohhelp_state, ownership_field_grid, particles, particle_count, config%dt)
      ohhelp_particles_materialized = .true.
    end if
    total_active_weight = particle_weight_by_status(particles, particle_count, 0)
    call particle_weighted_means( &
      particles, particle_count, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
      mean_particle_weight &
    )
    call write_text_diagnostics( &
      trim(output_directory), particle_count, mpi_rank, mpi_world_size, local_macro_particles_per_step, &
      total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
      mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
      escape_boundary_count, escape_boundary_charge, config%max_steps, config%dt, &
      ohhelp_maxlocalp=ohhelp_state%maxlocalp, ohhelp_final_pbase=ohhelp_state%pbase, &
      ohhelp_sdid=ohhelp_state%sdid, ohhelp_peak_primary_count=ohhelp_peak_primary_count, &
      ohhelp_peak_secondary_count=ohhelp_peak_secondary_count, ohhelp_peak_total_count=ohhelp_peak_total_count, &
      ohhelp_refresh_count=ohhelp_refresh_count &
    )
    call write_hdf5_output_if_requested( &
      config, trim(output_directory), rank_directory_enabled, spatial_enabled, flux_template, &
      particles, particle_count, trajectory_history, &
      flux, &
      total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
      total_generated_weight - total_impact_weight - total_escape_weight - total_active_weight, &
      mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
      mean_particle_weight, escape_boundary_count, escape_boundary_charge &
    )
    call destroy_finbound_geometry(finbound_geometry)
  end subroutine run_configured_simulation

  subroutine update_ohhelp_particle_profile(state, peak_primary_count, peak_secondary_count, peak_total_count)
    type(t_OhhelpRuntimeState), intent(in) :: state
    integer, intent(inout) :: peak_primary_count
    integer, intent(inout) :: peak_secondary_count
    integer, intent(inout) :: peak_total_count
    integer :: primary_count
    integer :: secondary_count
    integer :: total_count

    primary_count = max(0, state%pbase(2))
    total_count = max(0, state%pbase(3))
    secondary_count = max(0, total_count - primary_count)
    peak_primary_count = max(peak_primary_count, primary_count)
    peak_secondary_count = max(peak_secondary_count, secondary_count)
    peak_total_count = max(peak_total_count, total_count)
  end subroutine update_ohhelp_particle_profile

  logical function source_emission_step_active(config, launch_table, step) result(active)
    type(t_DriftConfig), intent(in) :: config
    type(t_LaunchTable), intent(in) :: launch_table
    integer, intent(in) :: step
    integer :: end_step

    active = .false.
    if (config%macro_particles_per_step <= 0) return
    if (.not. launch_table%enabled) return
    if (launch_table%count <= 0 .or. launch_table%total_rate <= 0.0_dp) return
    if (step < config%source_start_step) return
    end_step = config%source_end_step
    if (end_step < 0) end_step = config%max_steps
    active = step <= end_step
  end function source_emission_step_active

  subroutine read_release_kernel_if_available(config, launch_table)
    type(t_DriftConfig), intent(in) :: config
    type(t_LaunchTable), intent(inout) :: launch_table
    logical :: release_exists

    if (launch_table%enabled) return
    if (config%macro_particles_per_step <= 0) return
    if (len_trim(config%source_release_kernel) == 0) error stop "source.release_kernels is required for dust release"
    inquire (file=trim(config%source_release_kernel), exist=release_exists)
    if (.not. release_exists) error stop "source.release_kernels was configured but the file does not exist"

    call read_release_kernel_sampler_hdf5( &
      trim(config%source_release_kernel), max(config%source_scale, 0.0_dp), launch_table &
    )
  end subroutine read_release_kernel_if_available

  subroutine read_field_snapshot_metadata_if_available(path, field_grid)
    character(len=*), intent(in) :: path
    type(t_FieldGrid), intent(inout) :: field_grid
    logical :: exists

    if (field_grid%enabled) return
    if (len_trim(path) == 0) return
    inquire (file=trim(path), exist=exists)
    if (.not. exists) error stop "fields.field_snapshot was configured but the file does not exist"

    call read_field_snapshot_metadata_hdf5(trim(path), field_grid)
  end subroutine read_field_snapshot_metadata_if_available

  subroutine validate_charging_lut_if_required(config, field_grid)
    type(t_DriftConfig), intent(in) :: config
    type(t_FieldGrid), intent(in) :: field_grid
    logical :: lut_exists
    logical :: release_exists

    if (.not. charging_mode_requires_lut(config)) return
    if (.not. field_grid%enabled) then
      error stop "charging.mode equilibrium/relaxation requires charging_lut, release_kernels, and field_snapshot"
    end if
    if (len_trim(config%charging_lut) == 0 .or. len_trim(config%source_release_kernel) == 0) then
      error stop "charging.mode equilibrium/relaxation requires charging_lut, release_kernels, and field_snapshot"
    end if
    inquire (file=trim(config%charging_lut), exist=lut_exists)
    if (.not. lut_exists) error stop "charging.charging_lut was configured but the file does not exist"
    inquire (file=trim(config%source_release_kernel), exist=release_exists)
    if (.not. release_exists) error stop "source.release_kernels was configured but the file does not exist"
  end subroutine validate_charging_lut_if_required

  pure logical function charging_mode_requires_lut(config) result(required)
    type(t_DriftConfig), intent(in) :: config
    character(len=32) :: mode

    mode = trim(config%charging_mode)
    required = mode == "equilibrium" .or. mode == "relaxation"
  end function charging_mode_requires_lut

  subroutine read_surface_mesh_if_available(path, surface_mesh)
    character(len=*), intent(in) :: path
    type(t_SurfaceMesh), intent(inout) :: surface_mesh
    logical :: exists

    if (surface_mesh%enabled) return
    if (len_trim(path) == 0) return
    inquire (file=trim(path), exist=exists)
    if (.not. exists) error stop "fields.field_snapshot was configured but the file does not exist"

    call read_surface_mesh_hdf5(trim(path), surface_mesh)
  end subroutine read_surface_mesh_if_available

  subroutine read_finbound_primitives_if_available(path, finbound_geometry)
    character(len=*), intent(in) :: path
    type(t_FinboundCollisionGeometry), intent(inout) :: finbound_geometry
    logical :: exists

    if (finbound_geometry%enabled) return
    if (len_trim(path) == 0) return
    inquire (file=trim(path), exist=exists)
    if (.not. exists) error stop "fields.field_snapshot was configured but the file does not exist"

    call read_finbound_primitives_hdf5(trim(path), finbound_geometry)
  end subroutine read_finbound_primitives_if_available

  integer function configured_initial_particle_capacity(config, local_macro_particles_per_step) result(max_particles)
    type(t_DriftConfig), intent(in) :: config
    integer, intent(in) :: local_macro_particles_per_step

    max_particles = max(1, local_macro_particles_per_step * configured_source_step_count(config))
  end function configured_initial_particle_capacity

  pure integer function configured_source_step_count(config) result(source_steps)
    type(t_DriftConfig), intent(in) :: config
    integer :: end_step

    end_step = config%source_end_step
    if (end_step < 0) end_step = config%max_steps
    source_steps = max(0, end_step - config%source_start_step + 1)
  end function configured_source_step_count

  integer function configured_particle_id_stride(config, local_macro_particles_per_step) result(stride)
    type(t_DriftConfig), intent(in) :: config
    integer, intent(in) :: local_macro_particles_per_step

    stride = max(1, local_macro_particles_per_step * configured_source_step_count(config))
  end function configured_particle_id_stride

  integer function configured_particle_max_records(config) result(max_records)
    type(t_DriftConfig), intent(in) :: config

    if (config%output_particle_records <= 0) then
      max_records = 0
    else
      max_records = min(config%output_particle_records, max(1, config%max_steps + 1))
    end if
  end function configured_particle_max_records

  integer function configured_output_record_count(config) result(max_records)
    type(t_DriftConfig), intent(in) :: config
    integer :: interval

    interval = max(1, config%output_interval)
    max_records = config%max_steps / interval + 1
    if (mod(config%max_steps, interval) /= 0) max_records = max_records + 1
  end function configured_output_record_count

  integer function configured_particle_record_interval(config, max_records) result(interval)
    type(t_DriftConfig), intent(in) :: config
    integer, intent(in) :: max_records

    if (max_records <= 1) then
      interval = max(1, config%max_steps)
    else
      interval = max(1, ceiling(real(max(1, config%max_steps), dp) / real(max_records - 1, dp)))
    end if
  end function configured_particle_record_interval

  logical function should_record_particle_step(step, max_steps, interval) result(record)
    integer, intent(in) :: step
    integer, intent(in) :: max_steps
    integer, intent(in) :: interval

    record = step == 0 .or. step == max_steps .or. mod(step, max(1, interval)) == 0
  end function should_record_particle_step

  integer function configured_size_bin_count(launch_table) result(nsize)
    type(t_LaunchTable), intent(in) :: launch_table

    nsize = 1
    if (launch_table%enabled .and. launch_table%nsize > 0) then
      nsize = max(nsize, maxval(launch_table%size_bin(1:launch_table%nsize)) + 1)
    end if
  end function configured_size_bin_count

end module drift_simulator
