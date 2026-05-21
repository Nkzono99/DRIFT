module drift_simulator
  use drift_config, only: t_DriftConfig
  use drift_domain_decomposition, only: initialize_spatial_decomposition, t_SpatialDecomposition
  use drift_field, only: t_UniformField
  use drift_finbound_collision, only: destroy_finbound_geometry, t_FinboundCollisionGeometry
  use drift_hdf5_io, only: read_charging_lut_table_hdf5, read_field_snapshot_hdf5, &
    hdf5_parallel_is_enabled, read_finbound_primitives_hdf5, read_release_kernel_launch_table_hdf5, read_surface_mesh_hdf5, &
    flush_dust_record_hdf5, flush_dust_record_hdf5_mpi, flush_dust_record_hdf5_spatial_mpi, &
    write_dust_output_hdf5, write_dust_output_hdf5_mpi
  use drift_integrator, only: advance_uniform_particle
  use drift_kinds, only: dp
  use drift_ohhelp_regions, only: OHHELP_PRIMARY, OHHELP_REGION_COUNT, configure_ohhelp_region_particle_ranges, &
    copy_ohhelp_primary_flux_to_local, reduce_ohhelp_region_flux, refresh_ohhelp_region_inputs, t_OhhelpRegionSet
  use drift_ohhelp_runtime, only: OHH_PRIMARY_MODE, OHH_REQUIRES_BCAST, OHH_SECONDARY_MODE, &
    configure_ohhelp_runtime_state, initialize_ohhelp_runtime_state, t_OhhelpRuntimeState, &
    transbound_ohhelp_runtime_state, update_ohhelp_particle_counts
  use drift_ohhelp_spatial, only: restore_particles_from_ohhelp_buffer, sync_particles_to_ohhelp_buffer_by_region_ranges
  use drift_particle, only: t_DustParticle
  use drift_parallel_runtime, only: configure_launch_table_parallel, configure_launch_table_spatial, &
    effective_output_directory, local_macro_count, migrate_particles_spatial, resolve_parallel_runtime
  use drift_simulation_accumulators, only: accumulate_generation, append_flux_record, &
    accumulate_grid_generation_cic, initialize_flux_accumulator, initialize_flux_records, &
    particle_weight_by_status, particle_weighted_means
  use drift_simulation_output, only: ensure_output_directory, write_accumulation_csv, write_escape_diagnostics, &
    write_flux_csv, write_generated_csv, write_trajectory_snapshot
  use drift_simulation_history, only: append_trajectory_snapshot, initialize_trajectory_history
  use drift_simulation_particles, only: advance_active_particles, advance_active_particles_for_regions
  use drift_simulation_source, only: inject_particles, initialize_random_seed
  use drift_simulation_types, only: t_ChargingTable, t_DriftSimulation, t_FieldGrid, t_FluxAccumulator, &
    t_GenerationAccumulator, t_LaunchTable, t_SurfaceMesh, t_TrajectoryHistory
  use drift_spatial_grid_slices, only: copy_field_grid_geometry, slice_charging_table_spatial, &
    slice_field_grid_spatial, slice_flux_accumulator_spatial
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
    integer :: max_records
    integer :: max_output_records
    integer :: particle_record_interval
    integer :: particle_count
    integer :: next_particle_id
    integer :: mpi_rank
    integer :: mpi_world_size
    integer :: local_macro_particles_per_step
    integer :: step
    integer :: trajectory_unit
    integer :: diagnostics_unit
    integer :: generated_this_step
    integer :: old_particle_count
    integer :: iparticle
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
    type(t_FluxAccumulator) :: flux
    type(t_FluxAccumulator) :: global_flux
    type(t_FluxAccumulator) :: flux_template
    type(t_LaunchTable) :: launch_table
    type(t_FieldGrid) :: field_grid
    type(t_FieldGrid) :: global_field_grid
    type(t_FieldGrid) :: local_field_grid
    type(t_FieldGrid) :: ownership_field_grid
    type(t_ChargingTable) :: charging_table
    type(t_ChargingTable) :: global_charging_table
    type(t_ChargingTable) :: local_charging_table
    type(t_SurfaceMesh) :: surface_mesh
    type(t_FinboundCollisionGeometry) :: finbound_geometry
    type(t_GenerationAccumulator) :: generation
    type(t_TrajectoryHistory) :: trajectory_history
    type(t_SpatialDecomposition) :: spatial_decomp
    type(t_OhhelpRuntimeState) :: ohhelp_state
    type(t_OhhelpRegionSet) :: ohhelp_regions
    character(len=512) :: trajectory_path
    character(len=512) :: diagnostics_path
    character(len=512) :: flux_path
    character(len=512) :: generated_path
    character(len=512) :: accumulation_path
    character(len=512) :: output_directory
    logical :: mpi_split_enabled
    logical :: mpi_io_enabled
    logical :: output_rank_split_enabled
    logical :: particle_records_enabled
    logical :: spatial_enabled
    logical :: ohhelp_enabled
    logical :: write_raw_csv
    logical :: ohhelp_refresh_required
    logical :: ohhelp_region_active(OHHELP_REGION_COUNT)
    integer :: size_bin_count
    integer :: ohhelp_mode
    integer :: ohhelp_region_first(OHHELP_REGION_COUNT)
    integer :: ohhelp_region_last(OHHELP_REGION_COUNT)

    field = t_UniformField(electric=config%electric_field, magnetic=config%magnetic_field)
    call resolve_parallel_runtime(config, mpi_rank, mpi_world_size, mpi_split_enabled, mpi_io_enabled)
    local_macro_particles_per_step = local_macro_count(config%macro_particles_per_step, mpi_rank, mpi_world_size, mpi_split_enabled)
    call initialize_random_seed(config%random_seed + 7919 * mpi_rank)
    call read_release_kernel_if_available(config, launch_table)
    call configure_launch_table_parallel(launch_table, mpi_rank, mpi_world_size, mpi_split_enabled)
    call read_field_snapshot_if_available(trim(config%field_snapshot), field_grid)
    if (field_grid%enabled) global_field_grid = field_grid
    spatial_enabled = is_spatial_decomposition(config) .and. field_grid%enabled
    ohhelp_enabled = is_ohhelp_decomposition(config) .and. spatial_enabled .and. mpi_world_size > 1
    output_rank_split_enabled = mpi_split_enabled .or. (is_spatial_decomposition(config) .and. mpi_world_size > 1 .and. .not. mpi_io_enabled)
    call effective_output_directory(config%output_directory, mpi_rank, mpi_world_size, output_rank_split_enabled, output_directory)
    if (spatial_enabled) then
      call initialize_spatial_decomposition(field_grid%shape, config%parallel_nodes, mpi_rank, spatial_decomp, ghost_width=1)
      call copy_field_grid_geometry(field_grid, ownership_field_grid)
      call configure_launch_table_spatial(launch_table, field_grid, mpi_rank, config%parallel_nodes)
    end if
    call read_charging_lut_if_available(config, field_grid, charging_table)
    if (charging_table%enabled) global_charging_table = charging_table
    size_bin_count = configured_size_bin_count(config, launch_table)
    if (config%force_image .or. config%force_near_surface .or. config%photoemission_explicit_charging) then
      call read_surface_mesh_if_available(trim(config%field_snapshot), surface_mesh, size_bin_count)
    end if
    call read_finbound_primitives_if_available(trim(config%field_snapshot), finbound_geometry)
    call initialize_flux_accumulator(flux, config, size_bin_count, field_grid)
    if (flux%enabled) flux_template = flux
    if (spatial_enabled) then
      call slice_field_grid_spatial(field_grid, spatial_decomp, local_field_grid, include_ghost=.true.)
      field_grid = local_field_grid
      if (charging_table%enabled) then
        call slice_charging_table_spatial(charging_table, spatial_decomp, local_charging_table, include_ghost=.true.)
        charging_table = local_charging_table
      end if
      call slice_flux_accumulator_spatial(flux, spatial_decomp, global_flux)
      flux = global_flux
    end if
    max_output_records = configured_output_record_count(config)
    call initialize_flux_records(flux, max_output_records)
    max_particles = configured_max_particles(config, launch_table, local_macro_particles_per_step)
    particle_records_enabled = config%output_particle_records > 0
    max_records = configured_particle_max_records(config)
    particle_record_interval = configured_particle_record_interval(config, max_records)
    allocate (particles(max_particles))
    call initialize_trajectory_history(trajectory_history, max_particles, max_records)
    ohhelp_mode = OHH_PRIMARY_MODE
    if (ohhelp_enabled) then
      call configure_ohhelp_runtime_state( &
        ohhelp_state, ownership_field_grid%shape, config%parallel_nodes, config%periodic_axes, &
        max_particles, nspec=size_bin_count &
      )
      call initialize_ohhelp_runtime_state(ohhelp_state)
      call refresh_ohhelp_region_inputs( &
        ohhelp_regions, ownership_field_grid%shape, config%parallel_nodes, ohhelp_state%sdid, ohhelp_state%sdoms, &
        global_field_grid, global_charging_table, flux_template, finbound_geometry, ghost_width=1, include_ghost=.true. &
      )
    end if
    particle_count = 0
    next_particle_id = mpi_rank * configured_particle_id_stride(config, local_macro_particles_per_step) + 1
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
    trajectory_path = trim(output_directory)//"/dust_trajectories.csv"
    diagnostics_path = trim(output_directory)//"/drift_diagnostics.txt"
    flux_path = trim(output_directory)//"/dust_flux.csv"
    generated_path = trim(output_directory)//"/generated_dust.csv"
    accumulation_path = trim(output_directory)//"/accumulation_map.csv"
    write_raw_csv = config%output_raw_csv
    if (write_raw_csv) then
      open (newunit=trajectory_unit, file=trim(trajectory_path), status="replace", action="write")
      write (trajectory_unit, "(A)") "particle_id,step,t,x,y,z,vx,vy,vz,Q,psi,cell_id,weight,radius,mass,"// &
        "source_time,source_face,size_bin,status"
    end if

    do step = 0, config%max_steps
      old_particle_count = particle_count
      call inject_particles( &
        config, launch_table, particles, particle_count, next_particle_id, step, generated_this_step, &
        local_macro_particles_per_step, particle_weight, step_generated_weight, step_generated_charge, step_generated_volume &
      )
      if (generated_this_step > 0) then
        total_generated_weight = total_generated_weight + step_generated_weight
        generated_charge = generated_charge + step_generated_charge
        generated_volume = generated_volume + step_generated_volume
        do iparticle = old_particle_count + 1, particle_count
          call accumulate_generation(generation, particles(iparticle))
          if (ohhelp_enabled) then
            call accumulate_grid_generation_cic(ohhelp_regions%flux(OHHELP_PRIMARY), particles(iparticle), use_atomic=.false.)
          else
            call accumulate_grid_generation_cic(flux, particles(iparticle), use_atomic=.false.)
          end if
        end do
      end if

      if (ohhelp_enabled) call prepare_ohhelp_flux_for_output(ohhelp_regions, flux)
      if (particle_records_enabled .and. should_record_particle_step(step, config%max_steps, particle_record_interval)) then
        call append_trajectory_snapshot(trajectory_history, particles, particle_count, real(step, dp) * config%dt, flux)
      end if
      if (mod(step, max(1, config%output_interval)) == 0) then
        call append_flux_record(flux, step)
        call flush_hdf5_record_if_requested( &
          config, trim(output_directory), output_rank_split_enabled, mpi_io_enabled, spatial_enabled, ownership_field_grid, flux, step &
        )
        if (write_raw_csv) then
          call write_trajectory_snapshot(trajectory_unit, particles, particle_count, step, real(step, dp) * config%dt, flux)
        end if
      else if (step == config%max_steps) then
        call append_flux_record(flux, step)
        call flush_hdf5_record_if_requested( &
          config, trim(output_directory), output_rank_split_enabled, mpi_io_enabled, spatial_enabled, ownership_field_grid, flux, step &
        )
      end if
      if (step == config%max_steps) exit

      if (ohhelp_enabled) then
        call sync_ohhelp_particles_before_advance( &
          ohhelp_state, particles, particle_count, ownership_field_grid, config%parallel_nodes, config%dt, &
          ohhelp_regions, old_particle_count + 1, ohhelp_region_active, ohhelp_region_first, ohhelp_region_last &
        )
        call advance_active_particles_for_regions( &
          particles, particle_count, ohhelp_region_active, ohhelp_region_first, ohhelp_region_last, &
          field, config%gravity, config%dt, config%surface_detection_substep, config%particle_parallel, &
          ohhelp_regions%field_grid, ohhelp_regions%charging_table, trim(config%charging_mode), &
          surface_mesh, ohhelp_regions%finbound_geometry, &
          config%photoemission_explicit_charging, config%photoemission_current_density, config%force_electrostatic, &
          config%force_polarization, config%polarization_factor, config%polarization_step, &
          config%force_image, config%image_force_factor, config%image_force_min_distance, &
          config%force_ion_drag, config%ion_drag_velocity, config%ion_drag_density, &
          config%ion_drag_ion_mass, config%ion_drag_coefficient, config%ion_drag_thermal_speed, &
          config%force_near_surface, config%near_surface_factor, config%near_surface_debye_length, &
          config%near_surface_cutoff_distance, &
          config%domain_configured, config%domain_lower, config%domain_upper, config%periodic_axes, &
          escape_boundary_count, escape_boundary_charge, total_escape_weight, &
          impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, &
          trim(config%collision_mode), ohhelp_regions%flux &
        )
      else
        call advance_active_particles( &
          particles, particle_count, field, config%gravity, config%dt, config%surface_detection_substep, &
          config%particle_parallel, &
          field_grid, charging_table, trim(config%charging_mode), surface_mesh, finbound_geometry, &
          config%photoemission_explicit_charging, config%photoemission_current_density, config%force_electrostatic, &
          config%force_polarization, config%polarization_factor, config%polarization_step, &
          config%force_image, config%image_force_factor, config%image_force_min_distance, &
          config%force_ion_drag, config%ion_drag_velocity, config%ion_drag_density, &
          config%ion_drag_ion_mass, config%ion_drag_coefficient, config%ion_drag_thermal_speed, &
          config%force_near_surface, config%near_surface_factor, config%near_surface_debye_length, &
          config%near_surface_cutoff_distance, &
          config%domain_configured, config%domain_lower, config%domain_upper, config%periodic_axes, &
          escape_boundary_count, escape_boundary_charge, total_escape_weight, &
          impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, &
          trim(config%collision_mode), flux &
        )
      end if
      if (spatial_enabled) then
        if (ohhelp_enabled) then
          call transbound_particles_ohhelp( &
            ohhelp_state, particles, particle_count, ownership_field_grid, config%parallel_nodes, config%dt, &
            ohhelp_region_active, ohhelp_region_first, ohhelp_region_last, ohhelp_mode, ohhelp_refresh_required &
          )
          if (ohhelp_refresh_required) then
            call refresh_ohhelp_region_inputs( &
              ohhelp_regions, ownership_field_grid%shape, config%parallel_nodes, ohhelp_state%sdid, ohhelp_state%sdoms, &
              global_field_grid, global_charging_table, flux_template, finbound_geometry, ghost_width=1, include_ghost=.true. &
            )
            ohhelp_regions%flux(OHHELP_PRIMARY) = flux
          end if
        else
          call migrate_particles_spatial( &
            particles, particle_count, ownership_field_grid, mpi_rank, mpi_world_size, config%parallel_nodes &
          )
        end if
      end if
      if (config%max_active_particles > 0 .and. .not. particle_records_enabled .and. .not. ohhelp_enabled) then
        call compact_inactive_particles(particles, particle_count)
      end if
    end do

    if (write_raw_csv) then
      close (trajectory_unit)
      if (flux%enabled) call write_flux_csv(trim(flux_path), flux)
      call write_generated_csv(trim(generated_path), generation, surface_mesh)
      if (config%domain_configured) then
        call write_accumulation_csv( &
          trim(accumulation_path), config%domain_lower, config%domain_upper, &
          impact_boundary_count, impact_boundary_charge, impact_boundary_volume &
        )
      end if
    end if
    total_active_weight = particle_weight_by_status(particles, particle_count, 0)
    call particle_weighted_means( &
      particles, particle_count, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity &
    )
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
    write (diagnostics_unit, "(A,I0)") "max_steps=", config%max_steps
    write (diagnostics_unit, "(A,ES24.16)") "dt=", config%dt
    close (diagnostics_unit)
    call write_hdf5_output_if_requested( &
      config, trim(output_directory), output_rank_split_enabled, mpi_io_enabled, particles, particle_count, trajectory_history, &
      flux, &
      total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
      total_generated_weight - total_impact_weight - total_escape_weight - total_active_weight, &
      mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
      escape_boundary_count, escape_boundary_charge &
    )
    call destroy_finbound_geometry(finbound_geometry)
  end subroutine run_configured_simulation

  subroutine read_release_kernel_if_available(config, launch_table)
    type(t_DriftConfig), intent(in) :: config
    type(t_LaunchTable), intent(inout) :: launch_table
    logical :: release_exists
    integer :: nlaunch
    real(dp) :: source_scale

    if (launch_table%enabled) return
    if (len_trim(config%source_release_kernel) == 0) return
    inquire (file=trim(config%source_release_kernel), exist=release_exists)
    if (.not. release_exists) return

    nlaunch = max(config%run_n_particles, config%macro_particles_per_step)
    if (nlaunch <= 0) nlaunch = 1
    source_scale = 1.0_dp
    if (config%source_flux > 0.0_dp) source_scale = config%source_flux
    call read_release_kernel_launch_table_hdf5( &
      trim(config%source_release_kernel), config%dust_density, config%dust_mass, nlaunch, source_scale, launch_table &
    )
  end subroutine read_release_kernel_if_available

  logical function is_spatial_decomposition(config) result(spatial)
    type(t_DriftConfig), intent(in) :: config

    spatial = trim(config%parallel_decomposition) == "spatial_ohhelp" .or. &
      trim(config%parallel_decomposition) == "spatial"
  end function is_spatial_decomposition

  logical function is_ohhelp_decomposition(config) result(ohhelp)
    type(t_DriftConfig), intent(in) :: config

    ohhelp = trim(config%parallel_decomposition) == "spatial_ohhelp"
  end function is_ohhelp_decomposition

  subroutine prepare_ohhelp_flux_for_output(regions, flux)
    type(t_OhhelpRegionSet), intent(inout) :: regions
    type(t_FluxAccumulator), intent(inout) :: flux

    call reduce_ohhelp_region_flux(regions)
    call copy_ohhelp_primary_flux_to_local(regions, flux)
  end subroutine prepare_ohhelp_flux_for_output

  subroutine sync_ohhelp_particles_before_advance( &
    ohhelp_state, particles, particle_count, field_grid, nodes, dt, regions, primary_append_first, &
    region_active, region_first, region_last &
  )
    type(t_OhhelpRuntimeState), intent(inout) :: ohhelp_state
    type(t_DustParticle), intent(inout) :: particles(:)
    integer, intent(inout) :: particle_count
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: nodes(3)
    real(dp), intent(in) :: dt
    type(t_OhhelpRegionSet), intent(in) :: regions
    integer, intent(in) :: primary_append_first
    logical, intent(out) :: region_active(OHHELP_REGION_COUNT)
    integer, intent(out) :: region_first(OHHELP_REGION_COUNT)
    integer, intent(out) :: region_last(OHHELP_REGION_COUNT)

    call configure_ohhelp_region_particle_ranges(regions, ohhelp_state%pbase, region_active, region_first, region_last)
    call sync_particles_to_ohhelp_buffer_by_region_ranges( &
      particles, particle_count, field_grid, nodes, ohhelp_state%pbuf, ohhelp_state%pbase, &
      region_active, region_first, region_last, primary_append_first=primary_append_first, dt=dt &
    )
    call update_ohhelp_particle_counts(ohhelp_state)
    call restore_particles_from_ohhelp_buffer( &
      ohhelp_state%pbuf, ohhelp_state%pbase, field_grid, particles, particle_count, dt=dt &
    )
    call configure_ohhelp_region_particle_ranges(regions, ohhelp_state%pbase, region_active, region_first, region_last)
  end subroutine sync_ohhelp_particles_before_advance

  subroutine transbound_particles_ohhelp( &
    ohhelp_state, particles, particle_count, field_grid, nodes, dt, region_active, region_first, region_last, currmode, &
    refresh_required &
  )
    type(t_OhhelpRuntimeState), intent(inout) :: ohhelp_state
    type(t_DustParticle), intent(inout) :: particles(:)
    integer, intent(inout) :: particle_count
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: nodes(3)
    real(dp), intent(in) :: dt
    logical, intent(in) :: region_active(OHHELP_REGION_COUNT)
    integer, intent(in) :: region_first(OHHELP_REGION_COUNT)
    integer, intent(in) :: region_last(OHHELP_REGION_COUNT)
    integer, intent(inout) :: currmode
    logical, intent(out) :: refresh_required
    integer :: newmode

    refresh_required = .false.
    call sync_particles_to_ohhelp_buffer_by_region_ranges( &
      particles, particle_count, field_grid, nodes, ohhelp_state%pbuf, ohhelp_state%pbase, &
      region_active, region_first, region_last, dt=dt &
    )
    call update_ohhelp_particle_counts(ohhelp_state)
    newmode = transbound_ohhelp_runtime_state(ohhelp_state, currmode)
    call restore_particles_from_ohhelp_buffer( &
      ohhelp_state%pbuf, ohhelp_state%pbase, field_grid, particles, particle_count, dt=dt &
    )
    if (newmode == OHH_REQUIRES_BCAST) then
      refresh_required = .true.
      currmode = OHH_SECONDARY_MODE
    else
      currmode = newmode
    end if
  end subroutine transbound_particles_ohhelp

  subroutine read_field_snapshot_if_available(path, field_grid)
    character(len=*), intent(in) :: path
    type(t_FieldGrid), intent(inout) :: field_grid
    logical :: exists

    if (field_grid%enabled) return
    if (len_trim(path) == 0) return
    inquire (file=trim(path), exist=exists)
    if (.not. exists) return

    call read_field_snapshot_hdf5(trim(path), field_grid)
  end subroutine read_field_snapshot_if_available

  subroutine read_charging_lut_if_available(config, field_grid, charging_table)
    type(t_DriftConfig), intent(in) :: config
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_ChargingTable), intent(inout) :: charging_table
    logical :: lut_exists
    logical :: release_exists

    if (charging_table%enabled) return
    if (.not. field_grid%enabled) return
    if (len_trim(config%charging_lut) == 0 .or. len_trim(config%source_release_kernel) == 0) return
    inquire (file=trim(config%charging_lut), exist=lut_exists)
    inquire (file=trim(config%source_release_kernel), exist=release_exists)
    if (.not. lut_exists .or. .not. release_exists) return

    call read_charging_lut_table_hdf5(trim(config%charging_lut), trim(config%source_release_kernel), field_grid, charging_table)
  end subroutine read_charging_lut_if_available

  subroutine read_surface_mesh_if_available(path, surface_mesh, size_bin_count)
    character(len=*), intent(in) :: path
    type(t_SurfaceMesh), intent(inout) :: surface_mesh
    integer, intent(in) :: size_bin_count
    logical :: exists

    if (surface_mesh%enabled) return
    if (len_trim(path) == 0) return
    inquire (file=trim(path), exist=exists)
    if (.not. exists) return

    call read_surface_mesh_hdf5(trim(path), surface_mesh, size_bin_count)
  end subroutine read_surface_mesh_if_available

  subroutine read_finbound_primitives_if_available(path, finbound_geometry)
    character(len=*), intent(in) :: path
    type(t_FinboundCollisionGeometry), intent(inout) :: finbound_geometry
    logical :: exists

    if (finbound_geometry%enabled) return
    if (len_trim(path) == 0) return
    inquire (file=trim(path), exist=exists)
    if (.not. exists) return

    call read_finbound_primitives_hdf5(trim(path), finbound_geometry)
  end subroutine read_finbound_primitives_if_available

  subroutine compact_inactive_particles(particles, particle_count)
    type(t_DustParticle), intent(inout) :: particles(:)
    integer, intent(inout) :: particle_count
    integer :: read_slot
    integer :: write_slot

    write_slot = 0
    do read_slot = 1, particle_count
      if (particles(read_slot)%status == 0) then
        write_slot = write_slot + 1
        if (write_slot /= read_slot) particles(write_slot) = particles(read_slot)
      end if
    end do
    particle_count = write_slot
  end subroutine compact_inactive_particles

  subroutine flush_hdf5_record_if_requested(config, output_directory, mpi_split_enabled, mpi_io_enabled, spatial_enabled, global_field_grid, flux, step)
    type(t_DriftConfig), intent(in) :: config
    character(len=*), intent(in) :: output_directory
    logical, intent(in) :: mpi_split_enabled
    logical, intent(in) :: mpi_io_enabled
    logical, intent(in) :: spatial_enabled
    type(t_FieldGrid), intent(in) :: global_field_grid
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: step
    character(len=512) :: output_path
    character(len=512) :: output_parent

    if (.not. flux%enabled) return
    if (flux%record_count <= 0) return

    if (spatial_enabled .and. global_field_grid%enabled .and. hdf5_parallel_is_enabled()) then
      output_path = resolved_hdf5_output_path(config, config%output_directory, .false., .true.)
    else
      output_path = resolved_hdf5_output_path(config, output_directory, mpi_split_enabled, mpi_io_enabled)
    end if
    output_parent = parent_directory(trim(output_path))
    if (len_trim(output_parent) > 0) call ensure_output_directory(trim(output_parent))
    if (spatial_enabled .and. global_field_grid%enabled .and. hdf5_parallel_is_enabled()) then
      call flush_dust_record_hdf5_spatial_mpi( &
        trim(output_path), flux, global_field_grid%shape, global_field_grid%lower, global_field_grid%spacing, &
        step, flux%record_count - 1 &
      )
    else if (mpi_io_enabled .and. hdf5_parallel_is_enabled()) then
      call flush_dust_record_hdf5_mpi(trim(output_path), flux, step, flux%record_count - 1)
    else
      call flush_dust_record_hdf5(trim(output_path), flux, step, flux%record_count - 1)
    end if
  end subroutine flush_hdf5_record_if_requested

  subroutine write_hdf5_output_if_requested( &
    config, output_directory, mpi_split_enabled, mpi_io_enabled, particles, particle_count, history, flux, &
    total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
    conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
    escape_boundary_count, escape_boundary_charge &
  )
    type(t_DriftConfig), intent(in) :: config
    character(len=*), intent(in) :: output_directory
    logical, intent(in) :: mpi_split_enabled
    logical, intent(in) :: mpi_io_enabled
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
    character(len=512) :: output_path
    character(len=512) :: output_parent

    output_path = resolved_hdf5_output_path(config, output_directory, mpi_split_enabled, mpi_io_enabled)
    output_parent = parent_directory(trim(output_path))
    if (len_trim(output_parent) > 0) call ensure_output_directory(trim(output_parent))
    if (mpi_io_enabled .and. hdf5_parallel_is_enabled()) then
      call write_dust_output_hdf5_mpi( &
        trim(output_path), particles, particle_count, history, flux, &
        total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
        conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
        escape_boundary_count, escape_boundary_charge &
      )
    else
      call write_dust_output_hdf5( &
        trim(output_path), particles, particle_count, history, flux, &
        total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
        conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
        escape_boundary_count, escape_boundary_charge &
      )
    end if
  end subroutine write_hdf5_output_if_requested

  pure function resolved_hdf5_output_path(config, output_directory, mpi_split_enabled, mpi_io_enabled) result(output_path)
    type(t_DriftConfig), intent(in) :: config
    character(len=*), intent(in) :: output_directory
    logical, intent(in) :: mpi_split_enabled
    logical, intent(in) :: mpi_io_enabled
    character(len=512) :: output_path

    if (len_trim(config%output_hdf5) == 0) then
      if (mpi_io_enabled) then
        output_path = trim(config%output_directory)//"/dust_output.h5"
      else
        output_path = trim(output_directory)//"/dust_output.h5"
      end if
    else if (mpi_split_enabled .and. .not. mpi_io_enabled) then
      output_path = trim(output_directory)//"/"//trim(basename(config%output_hdf5))
    else
      output_path = trim(config%output_hdf5)
    end if
  end function resolved_hdf5_output_path

  integer function configured_max_particles(config, launch_table, local_macro_particles_per_step) result(max_particles)
    type(t_DriftConfig), intent(in) :: config
    type(t_LaunchTable), intent(in) :: launch_table
    integer, intent(in) :: local_macro_particles_per_step
    integer :: end_step
    integer :: source_steps

    end_step = config%source_end_step
    if (end_step < 0) end_step = config%max_steps
    source_steps = max(0, end_step - config%source_start_step + 1)
    max_particles = max(1, local_macro_particles_per_step * source_steps)
    if (config%max_active_particles > 0) max_particles = max(1, config%max_active_particles)
  end function configured_max_particles

  integer function configured_particle_id_stride(config, local_macro_particles_per_step) result(stride)
    type(t_DriftConfig), intent(in) :: config
    integer, intent(in) :: local_macro_particles_per_step
    integer :: end_step
    integer :: source_steps

    end_step = config%source_end_step
    if (end_step < 0) end_step = config%max_steps
    source_steps = max(0, end_step - config%source_start_step + 1)
    stride = max(1, local_macro_particles_per_step * source_steps)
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

  integer function configured_size_bin_count(config, launch_table) result(nsize)
    type(t_DriftConfig), intent(in) :: config
    type(t_LaunchTable), intent(in) :: launch_table

    nsize = 1
    if (allocated(config%dust_radius_bins)) nsize = max(nsize, size(config%dust_radius_bins))
    if (allocated(config%dust_size_weights)) nsize = max(nsize, size(config%dust_size_weights))
    if (launch_table%enabled .and. launch_table%count > 0) then
      nsize = max(nsize, maxval(launch_table%size_bin(1:launch_table%count)) + 1)
    end if
  end function configured_size_bin_count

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

end module drift_simulator
