module drift_simulator
  use drift_charging_transient, only: reset_charging_diagnostics
  use drift_config, only: t_DriftConfig
  use drift_domain_decomposition, only: initialize_spatial_decomposition, t_SpatialDecomposition
  use drift_field, only: t_UniformField
  use drift_finbound_collision, only: destroy_finbound_geometry, t_FinboundCollisionGeometry
  use drift_hdf5_io, only: read_field_snapshot_hdf5_spatial, read_field_snapshot_metadata_hdf5, &
    read_finbound_primitives_hdf5, read_release_kernel_sampler_hdf5, read_surface_mesh_hdf5
  use drift_integrator, only: advance_uniform_particle
  use drift_kinds, only: dp
  use drift_ohhelp_constants, only: OHHELP_PRIMARY, OHHELP_REGION_COUNT, OHH_PRIMARY_MODE
  use drift_ohhelp, only: ohhelp_set_region_weights
  use drift_ohhelp_regions, only: refresh_ohhelp_region_inputs, t_OhhelpRegionSet
  use drift_ohhelp_runtime, only: configure_ohhelp_runtime_state, initialize_ohhelp_runtime_state, t_OhhelpRuntimeState
  use drift_particle, only: t_DustParticle
  use drift_parallel_runtime, only: configure_launch_table_spatial, effective_output_directory, resolve_parallel_runtime
  use drift_particle_advance_options, only: configure_particle_advance_options
  use drift_simulation_accumulators, only: append_flux_record, configure_flux_equilibrium_charge, &
    initialize_flux_accumulator, initialize_flux_records, particle_weighted_means
  use drift_simulation_output, only: ensure_output_directory
  use drift_simulation_particles, only: t_ParticleAdvanceOptions
  use drift_random, only: initialize_random_seed
  use drift_simulator_output, only: flush_hdf5_record_if_requested, write_hdf5_output_if_requested, &
    write_text_diagnostics
  use drift_simulator_ohhelp, only: advance_ohhelp_particle_buffer, inject_ohhelp_particles_to_primary, &
    handoff_ohhelp_accumulators, materialize_ohhelp_particle_view, prepare_ohhelp_for_output, &
    sync_ohhelp_particles_before_advance, transbound_ohhelp_particle_buffer
  use drift_simulation_types, only: t_ChargingTable, t_DriftSimulation, t_FieldGrid, t_FluxAccumulator, &
    t_LaunchTable, t_SurfaceMesh
  use drift_spatial_grid_slices, only: copy_field_grid_geometry, slice_flux_accumulator_spatial
  use drift_timing, only: wall_time_seconds
  use mpi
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
    type(t_DustParticle), allocatable :: output_particles(:)
    integer :: max_particles
    integer(kind=8) :: ohhelp_global_particle_limit
    integer :: max_output_records
    integer :: output_particle_count
    integer :: next_particle_id
    integer :: mpi_rank
    integer :: mpi_world_size
    integer :: local_macro_particles_per_step
    integer :: step
    integer :: generated_this_step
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
    type(t_ParticleAdvanceOptions) :: particle_options
    type(t_SpatialDecomposition) :: spatial_decomp
    type(t_SpatialDecomposition) :: flux_decomp
    type(t_OhhelpRuntimeState) :: ohhelp_state
    type(t_OhhelpRegionSet) :: ohhelp_regions
    character(len=512) :: output_directory
    logical :: rank_directory_enabled
    logical :: spatial_enabled
    logical :: ohhelp_refresh_required
    logical :: output_record_due
    logical :: ohhelp_region_active(OHHELP_REGION_COUNT)
    integer :: size_bin_count
    integer :: ohhelp_mode
    integer :: ohhelp_region_first(OHHELP_REGION_COUNT)
    integer :: ohhelp_region_last(OHHELP_REGION_COUNT)
    integer :: ohhelp_peak_primary_count
    integer :: ohhelp_peak_secondary_count
    integer :: ohhelp_peak_total_count
    integer :: ohhelp_refresh_count
    integer :: ohhelp_weight_update_count
    integer :: ohhelp_last_region_particles(OHHELP_REGION_COUNT)
    integer :: ohhelp_region_particles(OHHELP_REGION_COUNT)
    integer :: ohhelp_field_storage_elements(OHHELP_REGION_COUNT)
    integer :: ohhelp_charging_storage_elements(OHHELP_REGION_COUNT)
    real(dp) :: phase_start_seconds
    real(dp) :: timing_advance_seconds
    real(dp) :: timing_final_output_seconds
    real(dp) :: timing_inject_seconds
    real(dp) :: timing_loop_seconds
    real(dp) :: timing_output_seconds
    real(dp) :: timing_refresh_seconds
    real(dp) :: timing_setup_seconds
    real(dp) :: timing_sync_seconds
    real(dp) :: timing_total_seconds
    real(dp) :: timing_transbound_seconds
    real(dp) :: total_start_seconds
    real(dp) :: ohhelp_last_region_seconds(OHHELP_REGION_COUNT)
    real(dp) :: ohhelp_region_seconds(OHHELP_REGION_COUNT)
    real(dp), allocatable :: ohhelp_region_weights(:)

    total_start_seconds = 0.0_dp
    timing_inject_seconds = 0.0_dp
    timing_transbound_seconds = 0.0_dp
    timing_refresh_seconds = 0.0_dp
    timing_sync_seconds = 0.0_dp
    timing_advance_seconds = 0.0_dp
    timing_output_seconds = 0.0_dp
    timing_final_output_seconds = 0.0_dp
    timing_loop_seconds = 0.0_dp
    ohhelp_region_seconds = 0.0_dp
    ohhelp_last_region_seconds = 0.0_dp
    ohhelp_region_particles = 0
    ohhelp_last_region_particles = 0
    ohhelp_weight_update_count = 0

    field = t_UniformField(electric=config%electric_field, magnetic=config%magnetic_field)
    call configure_particle_advance_options(config, particle_options)
    call resolve_parallel_runtime(config, mpi_rank, mpi_world_size)
    total_start_seconds = wall_time_seconds()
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
    call reset_charging_diagnostics()
    call validate_charging_lut_if_required(config, field_grid)
    size_bin_count = configured_size_bin_count(launch_table)
    if (config%force_image .or. config%force_near_surface) then
      call read_surface_mesh_if_available(trim(config%field_snapshot), surface_mesh)
    end if
    call read_finbound_primitives_if_available(trim(config%field_snapshot), finbound_geometry)
    call initialize_flux_accumulator(flux, config, size_bin_count, field_grid)
    ! A single equilibrium charge per bin requires all particles in that bin to have the same radius.
    if (flux%enabled .and. trim(config%charging_mode) == "equilibrium" .and. allocated(launch_table%radius) &
        .and. trim(launch_table%radius_sampling) == "bin_center") then
      call configure_flux_equilibrium_charge(flux, size_radius=launch_table%radius)
    end if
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
    max_particles = max(max_particles, config%ohhelp_min_local_particles)
    allocate (output_particles(max_particles))
    ohhelp_mode = OHH_PRIMARY_MODE
    ohhelp_global_particle_limit = int( &
      configured_particle_id_stride(config, config%macro_particles_per_step), kind=8 &
    ) * int(max(1, mpi_world_size), kind=8)
    call configure_ohhelp_runtime_state( &
      ohhelp_state, ownership_field_grid%shape, config%parallel_nodes, config%periodic_axes, &
      max_particles, nspec=size_bin_count, global_particle_limit=ohhelp_global_particle_limit, &
      maxfrac=config%ohhelp_maxfrac, capacity_percent=config%ohhelp_capacity_percent, &
      min_particle_margin=max(1, config%macro_particles_per_step) &
    )
    call initialize_ohhelp_runtime_state(ohhelp_state)
    ! Keep static field/charging refresh on the OhHelp bcast path.  The
    ! accumulator template passed here is metadata-only; local storage is allocated
    ! after spatial slicing, so this bcast should not recreate global flux
    ! storage on each rank.
    call refresh_ohhelp_region_inputs( &
      ohhelp_regions, ownership_field_grid%shape, config%parallel_nodes, ohhelp_state%sdid, ohhelp_state%sdoms, &
      global_field_grid, t_ChargingTable(), flux_template, finbound_geometry, &
      ghost_width=1, include_ghost=.true., field_snapshot_path=trim(config%field_snapshot), &
      charging_mode=trim(config%charging_mode), charging_lut_path=trim(config%charging_lut), &
      release_kernel_path=trim(config%source_release_kernel), &
      broadcast_secondary=.true., ohhelp_fsizes=ohhelp_state%fsizes, ohhelp_nspec=ohhelp_state%nspec &
    )
    output_particle_count = 0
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

    timing_setup_seconds = wall_time_seconds() - total_start_seconds
    phase_start_seconds = wall_time_seconds()
    do step = 0, config%max_steps
      phase_start_seconds = wall_time_seconds()
      call inject_ohhelp_particles_to_primary( &
        config, launch_table, ohhelp_state, ownership_field_grid, config%parallel_nodes, next_particle_id, step, &
        generated_this_step, local_macro_particles_per_step, particle_weight, step_generated_weight, &
        step_generated_charge, step_generated_volume, ohhelp_regions%flux(OHHELP_PRIMARY) &
      )
      timing_inject_seconds = timing_inject_seconds + wall_time_seconds() - phase_start_seconds
      call update_ohhelp_particle_profile( &
        ohhelp_state, ohhelp_peak_primary_count, ohhelp_peak_secondary_count, ohhelp_peak_total_count &
      )
      if (generated_this_step > 0) then
        total_generated_weight = total_generated_weight + step_generated_weight
        generated_charge = generated_charge + step_generated_charge
        generated_volume = generated_volume + step_generated_volume
      end if
      if (source_emission_step_active(config, step)) then
        phase_start_seconds = wall_time_seconds()
        ! OhHelp may require an immediate bcast/refresh after transbound.  Flush
        ! dynamic accumulators before entering that protocol state so refresh can
        ! rebuild static field/charging buffers without dropping secondary work.
        call handoff_ohhelp_accumulators( &
          ohhelp_regions, flux, escape_boundary_count, escape_boundary_charge, total_escape_weight, &
          impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight &
        )
        call transbound_ohhelp_particle_buffer( &
          ohhelp_state, ohhelp_mode, ohhelp_refresh_required, refresh_counts=.false. &
        )
        call synchronize_ohhelp_refresh_required(ohhelp_refresh_required, mpi_world_size)
        timing_transbound_seconds = timing_transbound_seconds + wall_time_seconds() - phase_start_seconds
        call update_ohhelp_particle_profile( &
          ohhelp_state, ohhelp_peak_primary_count, ohhelp_peak_secondary_count, ohhelp_peak_total_count &
        )
        if (ohhelp_refresh_required) then
          ohhelp_refresh_count = ohhelp_refresh_count + 1
          phase_start_seconds = wall_time_seconds()
          call refresh_ohhelp_region_inputs( &
            ohhelp_regions, ownership_field_grid%shape, config%parallel_nodes, ohhelp_state%sdid, ohhelp_state%sdoms, &
            global_field_grid, t_ChargingTable(), flux_template, finbound_geometry, &
            ghost_width=1, include_ghost=.true., field_snapshot_path=trim(config%field_snapshot), &
            charging_mode=trim(config%charging_mode), charging_lut_path=trim(config%charging_lut), &
            release_kernel_path=trim(config%source_release_kernel), &
            broadcast_secondary=.true., ohhelp_fsizes=ohhelp_state%fsizes, ohhelp_nspec=ohhelp_state%nspec &
          )
          ohhelp_regions%flux(OHHELP_PRIMARY) = flux
          call configure_flux_equilibrium_charge( &
            ohhelp_regions%flux(OHHELP_PRIMARY), charging_table=ohhelp_regions%charging_table(OHHELP_PRIMARY) &
          )
          timing_refresh_seconds = timing_refresh_seconds + wall_time_seconds() - phase_start_seconds
        end if
      end if

      output_record_due = mod(step, max(1, config%output_interval)) == 0 .or. step == config%max_steps
      if (output_record_due) then
        phase_start_seconds = wall_time_seconds()
        call prepare_ohhelp_for_output( &
          ohhelp_regions, flux, escape_boundary_count, escape_boundary_charge, total_escape_weight, &
          impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight &
        )
        call append_flux_record(flux, step)
        call flush_hdf5_record_if_requested( &
          config, trim(output_directory), rank_directory_enabled, spatial_enabled, flux_template, flux, step &
        )
        timing_output_seconds = timing_output_seconds + wall_time_seconds() - phase_start_seconds
      end if
      if (step == config%max_steps) exit

      phase_start_seconds = wall_time_seconds()
      call sync_ohhelp_particles_before_advance( &
        ohhelp_state, ohhelp_regions, ohhelp_region_active, ohhelp_region_first, ohhelp_region_last &
      )
      timing_sync_seconds = timing_sync_seconds + wall_time_seconds() - phase_start_seconds
      call update_ohhelp_particle_profile( &
        ohhelp_state, ohhelp_peak_primary_count, ohhelp_peak_secondary_count, ohhelp_peak_total_count &
      )
      phase_start_seconds = wall_time_seconds()
      call advance_ohhelp_particle_buffer( &
        ohhelp_state, ownership_field_grid, config%parallel_nodes, config%dt, &
        ohhelp_region_active, ohhelp_region_first, ohhelp_region_last, field, particle_options, &
        ohhelp_regions%field_grid, ohhelp_regions%charging_table, trim(config%charging_mode), surface_mesh, &
        ohhelp_regions%finbound_geometry, ohhelp_regions%escape_boundary_count, &
        ohhelp_regions%escape_boundary_charge, ohhelp_regions%total_escape_weight, &
        ohhelp_regions%impact_boundary_count, ohhelp_regions%impact_boundary_charge, &
        ohhelp_regions%impact_boundary_volume, ohhelp_regions%total_impact_weight, ohhelp_regions%flux, &
        region_elapsed_seconds=ohhelp_last_region_seconds, region_particle_count=ohhelp_last_region_particles &
      )
      timing_advance_seconds = timing_advance_seconds + wall_time_seconds() - phase_start_seconds
      ohhelp_region_seconds = ohhelp_region_seconds + ohhelp_last_region_seconds
      ohhelp_region_particles = ohhelp_region_particles + ohhelp_last_region_particles
      call update_ohhelp_load_weights( &
        ohhelp_state%sdid, ohhelp_last_region_seconds, ohhelp_last_region_particles, &
        mpi_world_size, ohhelp_region_weights, ohhelp_weight_update_count &
      )
      call update_ohhelp_particle_profile( &
        ohhelp_state, ohhelp_peak_primary_count, ohhelp_peak_secondary_count, ohhelp_peak_total_count &
      )
      phase_start_seconds = wall_time_seconds()
      ! See the source-emission transbound path above: dynamic reductions must
      ! complete before OhHelp can switch into the bcast-required refresh state.
      call handoff_ohhelp_accumulators( &
        ohhelp_regions, flux, escape_boundary_count, escape_boundary_charge, total_escape_weight, &
        impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight &
      )
      call transbound_ohhelp_particle_buffer( &
        ohhelp_state, ohhelp_mode, ohhelp_refresh_required, refresh_counts=.false. &
      )
      call synchronize_ohhelp_refresh_required(ohhelp_refresh_required, mpi_world_size)
      timing_transbound_seconds = timing_transbound_seconds + wall_time_seconds() - phase_start_seconds
      call update_ohhelp_particle_profile( &
        ohhelp_state, ohhelp_peak_primary_count, ohhelp_peak_secondary_count, ohhelp_peak_total_count &
      )
      if (ohhelp_refresh_required) then
        ohhelp_refresh_count = ohhelp_refresh_count + 1
        phase_start_seconds = wall_time_seconds()
        call refresh_ohhelp_region_inputs( &
          ohhelp_regions, ownership_field_grid%shape, config%parallel_nodes, ohhelp_state%sdid, ohhelp_state%sdoms, &
          global_field_grid, t_ChargingTable(), flux_template, finbound_geometry, &
          ghost_width=1, include_ghost=.true., field_snapshot_path=trim(config%field_snapshot), &
          charging_mode=trim(config%charging_mode), charging_lut_path=trim(config%charging_lut), &
          release_kernel_path=trim(config%source_release_kernel), &
          broadcast_secondary=.true., ohhelp_fsizes=ohhelp_state%fsizes, ohhelp_nspec=ohhelp_state%nspec &
        )
        ohhelp_regions%flux(OHHELP_PRIMARY) = flux
        call configure_flux_equilibrium_charge( &
          ohhelp_regions%flux(OHHELP_PRIMARY), charging_table=ohhelp_regions%charging_table(OHHELP_PRIMARY) &
        )
        timing_refresh_seconds = timing_refresh_seconds + wall_time_seconds() - phase_start_seconds
      end if
    end do
    timing_loop_seconds = wall_time_seconds() - (total_start_seconds + timing_setup_seconds)

    phase_start_seconds = wall_time_seconds()
    call materialize_ohhelp_particle_view( &
      ohhelp_state, ownership_field_grid, output_particles, output_particle_count, config%dt &
    )
    call particle_weighted_means( &
      output_particles, output_particle_count, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
      mean_particle_weight &
    )
    total_active_weight = mean_particle_weight
    timing_final_output_seconds = timing_final_output_seconds + wall_time_seconds() - phase_start_seconds
    phase_start_seconds = wall_time_seconds()
    call write_hdf5_output_if_requested( &
      config, trim(output_directory), rank_directory_enabled, spatial_enabled, flux_template, &
      output_particles, output_particle_count, flux, &
      total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
      total_generated_weight - total_impact_weight - total_escape_weight - total_active_weight, &
      mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
      mean_particle_weight, escape_boundary_count, escape_boundary_charge &
    )
    timing_final_output_seconds = timing_final_output_seconds + wall_time_seconds() - phase_start_seconds
    timing_total_seconds = wall_time_seconds() - total_start_seconds
    ohhelp_field_storage_elements = ohhelp_field_storage_size(ohhelp_regions)
    ohhelp_charging_storage_elements = ohhelp_charging_storage_size(ohhelp_regions)
    call write_text_diagnostics( &
      trim(output_directory), output_particle_count, mpi_rank, mpi_world_size, local_macro_particles_per_step, &
      total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
      mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
      escape_boundary_count, escape_boundary_charge, config%max_steps, config%dt, &
      ohhelp_maxlocalp=ohhelp_state%maxlocalp, ohhelp_final_pbase=ohhelp_state%pbase, &
      ohhelp_sdid=ohhelp_state%sdid, ohhelp_peak_primary_count=ohhelp_peak_primary_count, &
      ohhelp_peak_secondary_count=ohhelp_peak_secondary_count, ohhelp_peak_total_count=ohhelp_peak_total_count, &
      ohhelp_refresh_count=ohhelp_refresh_count, ohhelp_weight_update_count=ohhelp_weight_update_count, &
      ohhelp_field_fsizes=ohhelp_state%fsizes(:, :, 1), &
      ohhelp_charging_fsizes=ohhelp_state%fsizes(:, :, 2), &
      ohhelp_field_storage_elements=ohhelp_field_storage_elements, &
      ohhelp_charging_storage_elements=ohhelp_charging_storage_elements, &
      ohhelp_region_weights=ohhelp_region_weights, ohhelp_advance_region_seconds=ohhelp_region_seconds, &
      ohhelp_advance_region_particles=ohhelp_region_particles, &
      ohhelp_last_advance_region_seconds=ohhelp_last_region_seconds, &
      ohhelp_last_advance_region_particles=ohhelp_last_region_particles, &
      runtime_total_seconds=timing_total_seconds, runtime_setup_seconds=timing_setup_seconds, &
      runtime_loop_seconds=timing_loop_seconds, runtime_inject_seconds=timing_inject_seconds, &
      runtime_transbound_seconds=timing_transbound_seconds, runtime_refresh_seconds=timing_refresh_seconds, &
      runtime_sync_seconds=timing_sync_seconds, runtime_advance_seconds=timing_advance_seconds, &
      runtime_output_seconds=timing_output_seconds, runtime_final_output_seconds=timing_final_output_seconds &
    )
    call destroy_finbound_geometry(finbound_geometry)
  end subroutine run_configured_simulation

  subroutine update_ohhelp_load_weights(region_ids, region_seconds, region_particles, mpi_world_size, weights, update_count)
    integer, intent(in) :: region_ids(:)
    real(dp), intent(in) :: region_seconds(:)
    integer, intent(in) :: region_particles(:)
    integer, intent(in) :: mpi_world_size
    real(dp), allocatable, intent(inout) :: weights(:)
    integer, intent(inout) :: update_count
    real(dp) :: global_cost(2, max(1, mpi_world_size))
    real(dp) :: local_cost(2, max(1, mpi_world_size))
    real(dp) :: measured_weights(max(1, mpi_world_size))
    real(dp) :: previous_weights(max(1, mpi_world_size))
    real(dp), parameter :: weight_apply_tolerance = 2.0e-1_dp
    real(dp) :: mean_cost
    integer :: ierr
    integer :: iregion
    integer :: positive_count
    integer :: weight_count
    integer :: region_index

    weight_count = max(1, mpi_world_size)
    if (allocated(weights) .and. size(weights) /= weight_count) deallocate (weights)
    if (.not. allocated(weights)) then
      allocate (weights(weight_count))
      weights = 1.0_dp
    end if
    previous_weights = weights
    local_cost = 0.0_dp

    do iregion = 1, min(size(region_ids), size(region_seconds), size(region_particles))
      region_index = region_ids(iregion) + 1
      if (region_index < 1 .or. region_index > weight_count) cycle
      if (region_particles(iregion) <= 0 .or. region_seconds(iregion) <= 0.0_dp) cycle
      local_cost(1, region_index) = local_cost(1, region_index) + &
        region_seconds(iregion) / real(region_particles(iregion), dp)
      local_cost(2, region_index) = local_cost(2, region_index) + 1.0_dp
    end do

    if (mpi_world_size > 1) then
      ierr = MPI_SUCCESS
      call MPI_Allreduce( &
        local_cost, global_cost, size(local_cost), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr &
      )
      if (ierr /= MPI_SUCCESS) error stop "failed to reduce OhHelp region timing costs"
    else
      global_cost = local_cost
    end if

    measured_weights = 0.0_dp
    do region_index = 1, weight_count
      if (global_cost(2, region_index) > 0.0_dp) then
        measured_weights(region_index) = global_cost(1, region_index) / global_cost(2, region_index)
      end if
    end do

    positive_count = count(measured_weights > 0.0_dp)
    if (positive_count <= 0) return
    mean_cost = sum(measured_weights, mask=measured_weights > 0.0_dp) / real(positive_count, dp)
    where (measured_weights <= 0.0_dp) measured_weights = mean_cost
    measured_weights = measured_weights / mean_cost
    measured_weights = min(4.0_dp, max(0.25_dp, measured_weights))

    if (update_count == 0) then
      weights = measured_weights
    else
      weights = 0.8_dp * weights + 0.2_dp * measured_weights
    end if
    update_count = update_count + 1
    if (maxval(abs(weights - previous_weights)) < weight_apply_tolerance) return
    call ohhelp_set_region_weights(weights)
  end subroutine update_ohhelp_load_weights

  subroutine synchronize_ohhelp_refresh_required(refresh_required, mpi_world_size)
    logical, intent(inout) :: refresh_required
    integer, intent(in) :: mpi_world_size
    integer :: ierr
    integer :: local_flag
    integer :: global_flag

    if (mpi_world_size <= 1) return
    local_flag = merge(1, 0, refresh_required)
    global_flag = 0
    ierr = MPI_SUCCESS
    call MPI_Allreduce(local_flag, global_flag, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
    if (ierr /= MPI_SUCCESS) error stop "failed to synchronize OhHelp refresh requirement"
    refresh_required = global_flag /= 0
  end subroutine synchronize_ohhelp_refresh_required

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

  logical function source_emission_step_active(config, step) result(active)
    type(t_DriftConfig), intent(in) :: config
    integer, intent(in) :: step
    integer :: end_step

    active = .false.
    if (config%macro_particles_per_step <= 0) return
    if (len_trim(config%source_release_kernel) == 0) return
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
      error stop "selected charging.mode requires charging_lut, release_kernels, and field_snapshot"
    end if
    if (len_trim(config%charging_lut) == 0 .or. len_trim(config%source_release_kernel) == 0) then
      error stop "selected charging.mode requires charging_lut, release_kernels, and field_snapshot"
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
    required = mode == "equilibrium" .or. mode == "relaxation" .or. &
      mode == "current_balance" .or. mode == "stochastic"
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

  integer function configured_output_record_count(config) result(max_records)
    type(t_DriftConfig), intent(in) :: config
    integer :: interval

    interval = max(1, config%output_interval)
    max_records = config%max_steps / interval + 1
    if (mod(config%max_steps, interval) /= 0) max_records = max_records + 1
  end function configured_output_record_count

  function ohhelp_field_storage_size(regions) result(storage_size)
    type(t_OhhelpRegionSet), intent(in) :: regions
    integer :: storage_size(OHHELP_REGION_COUNT)
    integer :: ps

    storage_size = 0
    do ps = 1, OHHELP_REGION_COUNT
      if (allocated(regions%field_grid(ps)%electric_ohhelp)) then
        storage_size(ps) = size(regions%field_grid(ps)%electric_ohhelp)
      else
        if (allocated(regions%field_grid(ps)%electric_x)) storage_size(ps) = storage_size(ps) + &
          size(regions%field_grid(ps)%electric_x)
        if (allocated(regions%field_grid(ps)%electric_y)) storage_size(ps) = storage_size(ps) + &
          size(regions%field_grid(ps)%electric_y)
        if (allocated(regions%field_grid(ps)%electric_z)) storage_size(ps) = storage_size(ps) + &
          size(regions%field_grid(ps)%electric_z)
      end if
    end do
  end function ohhelp_field_storage_size

  function ohhelp_charging_storage_size(regions) result(storage_size)
    type(t_OhhelpRegionSet), intent(in) :: regions
    integer :: storage_size(OHHELP_REGION_COUNT)
    integer :: ps

    storage_size = 0
    do ps = 1, OHHELP_REGION_COUNT
      if (allocated(regions%charging_table(ps)%charging_ohhelp)) then
        storage_size(ps) = size(regions%charging_table(ps)%charging_ohhelp)
      else
        if (allocated(regions%charging_table(ps)%psi_eq)) storage_size(ps) = storage_size(ps) + &
          size(regions%charging_table(ps)%psi_eq)
        if (allocated(regions%charging_table(ps)%tau_q)) storage_size(ps) = storage_size(ps) + &
          size(regions%charging_table(ps)%tau_q)
      end if
      if (allocated(regions%charging_table(ps)%currents)) storage_size(ps) = storage_size(ps) + &
        size(regions%charging_table(ps)%currents)
      if (allocated(regions%charging_table(ps)%equilibrium_status)) storage_size(ps) = storage_size(ps) + &
        size(regions%charging_table(ps)%equilibrium_status)
    end do
  end function ohhelp_charging_storage_size

  integer function configured_size_bin_count(launch_table) result(nsize)
    type(t_LaunchTable), intent(in) :: launch_table

    nsize = 1
    if (launch_table%enabled .and. launch_table%nsize > 0) then
      nsize = max(nsize, maxval(launch_table%size_bin(1:launch_table%nsize)) + 1)
    end if
  end function configured_size_bin_count

end module drift_simulator
