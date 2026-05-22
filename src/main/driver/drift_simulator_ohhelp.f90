module drift_simulator_ohhelp
  use drift_config, only: t_DriftConfig
  use drift_field, only: t_UniformField
  use drift_finbound_collision, only: t_FinboundCollisionGeometry
  use drift_kinds, only: dp
  use drift_ohhelp, only: oh_particle, oh2_inject_particle, oh2_set_total_particles
  use drift_ohhelp_constants, only: OHHELP_REGION_COUNT, OHH_REQUIRES_BCAST, OHH_SECONDARY_MODE
  use drift_ohhelp_regions, only: configure_ohhelp_region_particle_ranges, &
    copy_ohhelp_primary_diagnostics_to_local, copy_ohhelp_primary_flux_to_local, merge_ohhelp_region_diagnostics, &
    reduce_ohhelp_region_flux, t_OhhelpRegionSet
  use drift_ohhelp_runtime, only: t_OhhelpRuntimeState, transbound_ohhelp_runtime_state, update_ohhelp_particle_counts
  use drift_ohhelp_particle_advance, only: advance_ohhelp_particle_state
  use drift_ohhelp_spatial, only: append_ohhelp_particle_to_primary, append_particles_to_ohhelp_primary, &
    dust_particle_to_ohhelp, &
    restore_dust_particle_payload_from_ohhelp, &
    restore_particles_from_ohhelp_buffer
  use drift_particle, only: t_DustParticle
  use drift_particle_storage, only: ensure_particle_capacity
  use drift_simulation_accumulators, only: accumulate_grid_generation_cic, particle_solid_volume
  use drift_simulation_particles, only: t_ParticleAdvanceOptions
  use drift_simulation_source, only: fill_particle_from_launch_table
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator, t_LaunchTable, t_SurfaceMesh
  implicit none
  private

  public :: advance_ohhelp_particle_buffer
  public :: compact_ohhelp_particle_view_to_inactive
  public :: inject_ohhelp_particles_to_primary
  public :: materialize_ohhelp_particle_view
  public :: prepare_ohhelp_for_output
  public :: sync_ohhelp_particles_before_advance
  public :: transbound_ohhelp_particle_buffer

contains

  subroutine prepare_ohhelp_for_output( &
    regions, flux, escape_boundary_count, escape_boundary_charge, total_escape_weight, &
    impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight &
  )
    type(t_OhhelpRegionSet), intent(inout) :: regions
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(inout) :: escape_boundary_count(6)
    real(dp), intent(inout) :: escape_boundary_charge(6)
    real(dp), intent(inout) :: total_escape_weight
    real(dp), intent(inout) :: impact_boundary_count(6)
    real(dp), intent(inout) :: impact_boundary_charge(6)
    real(dp), intent(inout) :: impact_boundary_volume(6)
    real(dp), intent(inout) :: total_impact_weight

    call reduce_ohhelp_region_flux(regions)
    call merge_ohhelp_region_diagnostics(regions)
    call copy_ohhelp_primary_flux_to_local(regions, flux)
    call copy_ohhelp_primary_diagnostics_to_local( &
      regions, escape_boundary_count, escape_boundary_charge, total_escape_weight, &
      impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight &
    )
  end subroutine prepare_ohhelp_for_output

  subroutine inject_ohhelp_particles_to_primary( &
    config, launch_table, ohhelp_state, ownership_field_grid, nodes, next_particle_id, step, generated_count, &
    local_macro_particles_per_step, particle_weight, generated_weight, generated_charge, generated_volume, flux &
  )
    type(t_DriftConfig), intent(in) :: config
    type(t_LaunchTable), intent(inout) :: launch_table
    type(t_OhhelpRuntimeState), intent(inout) :: ohhelp_state
    type(t_FieldGrid), intent(in) :: ownership_field_grid
    integer, intent(in) :: nodes(3)
    integer, intent(inout) :: next_particle_id
    integer, intent(in) :: step
    integer, intent(out) :: generated_count
    integer, intent(in) :: local_macro_particles_per_step
    real(dp), intent(out) :: particle_weight
    real(dp), intent(out) :: generated_weight
    real(dp), intent(out) :: generated_charge
    real(dp), intent(out) :: generated_volume
    type(t_FluxAccumulator), intent(inout) :: flux
    type(t_DustParticle) :: particle
    type(oh_particle) :: packed_particle
    integer :: emit_count
    integer :: end_step
    integer :: i

    generated_count = 0
    particle_weight = 0.0_dp
    generated_weight = 0.0_dp
    generated_charge = 0.0_dp
    generated_volume = 0.0_dp
    if (.not. allocated(ohhelp_state%pbuf)) error stop "OhHelp particle buffer is not allocated"
    call update_ohhelp_particle_counts(ohhelp_state)
    call oh2_set_total_particles()

    if (config%macro_particles_per_step <= 0 .or. local_macro_particles_per_step <= 0) return
    if (.not. launch_table%enabled) error stop "source.release_kernels is required for dust release"
    if (launch_table%count <= 0 .or. launch_table%total_rate <= 0.0_dp) return
    if (step < config%source_start_step) return
    end_step = config%source_end_step
    if (end_step < 0) end_step = config%max_steps
    if (step > end_step) return

    emit_count = local_macro_particles_per_step
    do i = 1, emit_count
      particle = t_DustParticle()
      call fill_particle_from_launch_table(config, launch_table, particle, particle_weight, local_macro_particles_per_step)
      if (particle_weight < 0.0_dp) exit
      particle%id = next_particle_id
      particle%weight = particle_weight
      particle%source_time = real(step, dp) * config%dt
      particle%flight_time = 0.0_dp
      particle%flight_distance = 0.0_dp
      particle%status = 0
      call accumulate_grid_generation_cic(flux, particle, use_atomic=.false.)
      generated_weight = generated_weight + particle_weight
      generated_charge = generated_charge + particle_weight * particle%charge
      generated_volume = generated_volume + particle_weight * particle_solid_volume(particle%radius)
      call dust_particle_to_ohhelp(particle, ownership_field_grid, nodes, packed_particle, dt=config%dt)
      call oh2_inject_particle(packed_particle)
      next_particle_id = next_particle_id + 1
      generated_count = generated_count + 1
    end do
  end subroutine inject_ohhelp_particles_to_primary

  subroutine sync_ohhelp_particles_before_advance( &
    ohhelp_state, particles, particle_count, field_grid, nodes, dt, regions, primary_append_first, &
    region_active, region_first, region_last &
  )
    type(t_OhhelpRuntimeState), intent(inout) :: ohhelp_state
    type(t_DustParticle), allocatable, intent(inout) :: particles(:)
    integer, intent(inout) :: particle_count
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: nodes(3)
    real(dp), intent(in) :: dt
    type(t_OhhelpRegionSet), intent(in) :: regions
    integer, intent(in) :: primary_append_first
    logical, intent(out) :: region_active(OHHELP_REGION_COUNT)
    integer, intent(out) :: region_first(OHHELP_REGION_COUNT)
    integer, intent(out) :: region_last(OHHELP_REGION_COUNT)

    call append_particles_to_ohhelp_primary( &
      particles, primary_append_first, particle_count, field_grid, nodes, ohhelp_state%pbuf, ohhelp_state%pbase, dt=dt &
    )
    call update_ohhelp_particle_counts(ohhelp_state)
    call configure_ohhelp_region_particle_ranges(regions, ohhelp_state%pbase, region_active, region_first, region_last)
  end subroutine sync_ohhelp_particles_before_advance

  subroutine advance_ohhelp_particle_buffer( &
    ohhelp_state, particles, particle_count, ownership_field_grid, nodes, dt, region_active, region_first, region_last, &
    field, options, field_grid, charging_table, charging_mode, surface_mesh, finbound_geometry, &
    escape_boundary_count, escape_boundary_charge, total_escape_weight, &
    impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, flux &
  )
    type(t_OhhelpRuntimeState), intent(inout) :: ohhelp_state
    type(t_DustParticle), allocatable, intent(inout) :: particles(:)
    integer, intent(inout) :: particle_count
    type(t_FieldGrid), intent(in) :: ownership_field_grid
    integer, intent(in) :: nodes(3)
    real(dp), intent(in) :: dt
    logical, intent(in) :: region_active(OHHELP_REGION_COUNT)
    integer, intent(in) :: region_first(OHHELP_REGION_COUNT)
    integer, intent(in) :: region_last(OHHELP_REGION_COUNT)
    type(t_UniformField), intent(in) :: field
    type(t_ParticleAdvanceOptions), intent(in) :: options
    type(t_FieldGrid), intent(in) :: field_grid(OHHELP_REGION_COUNT)
    type(t_ChargingTable), intent(in) :: charging_table(OHHELP_REGION_COUNT)
    character(len=*), intent(in) :: charging_mode
    type(t_SurfaceMesh), intent(inout) :: surface_mesh
    type(t_FinboundCollisionGeometry), intent(in) :: finbound_geometry(OHHELP_REGION_COUNT)
    real(dp), intent(inout) :: escape_boundary_count(6, OHHELP_REGION_COUNT)
    real(dp), intent(inout) :: escape_boundary_charge(6, OHHELP_REGION_COUNT)
    real(dp), intent(inout) :: total_escape_weight(OHHELP_REGION_COUNT)
    real(dp), intent(inout) :: impact_boundary_count(6, OHHELP_REGION_COUNT)
    real(dp), intent(inout) :: impact_boundary_charge(6, OHHELP_REGION_COUNT)
    real(dp), intent(inout) :: impact_boundary_volume(6, OHHELP_REGION_COUNT)
    real(dp), intent(inout) :: total_impact_weight(OHHELP_REGION_COUNT)
    type(t_FluxAccumulator), intent(inout) :: flux(OHHELP_REGION_COUNT)
    type(t_DustParticle), allocatable :: inactive_particles(:)
    type(t_DustParticle) :: inactive_particle
    integer :: active_count
    integer :: inactive_count
    integer :: primary_count
    integer :: region
    integer :: iparticle
    integer :: first_particle
    integer :: last_particle
    logical :: active_after_advance

    if (.not. allocated(ohhelp_state%pbuf)) error stop "OhHelp particle buffer is not allocated"
    if (any(ohhelp_state%pbase < 0) .or. ohhelp_state%pbase(2) > ohhelp_state%pbase(3)) then
      error stop "invalid OhHelp particle bases"
    end if
    if (ohhelp_state%pbase(3) > size(ohhelp_state%pbuf)) error stop "OhHelp particle count outside buffer"

    allocate (inactive_particles(max(1, particle_count + ohhelp_state%pbase(3))))
    inactive_count = 0
    call preserve_inactive_particles(particles, particle_count, inactive_particles, inactive_count)

    active_count = 0
    primary_count = 0
    do region = 1, OHHELP_REGION_COUNT
      if (.not. region_active(region)) cycle
      first_particle = max(1, region_first(region))
      last_particle = min(ohhelp_state%pbase(3), region_last(region))
      if (last_particle < first_particle) cycle
      do iparticle = first_particle, last_particle
        call advance_ohhelp_particle_state( &
          ohhelp_state%pbuf(iparticle), inactive_particle, active_after_advance, ownership_field_grid, nodes, dt, &
          field, options, field_grid(region), charging_table(region), charging_mode, surface_mesh, finbound_geometry(region), &
          escape_boundary_count(:, region), escape_boundary_charge(:, region), total_escape_weight(region), &
          impact_boundary_count(:, region), impact_boundary_charge(:, region), impact_boundary_volume(:, region), &
          total_impact_weight(region), flux(region) &
        )
        if (active_after_advance) then
          active_count = active_count + 1
          if (active_count > size(ohhelp_state%pbuf)) error stop "OhHelp particle buffer is too small"
          ohhelp_state%pbuf(active_count) = ohhelp_state%pbuf(iparticle)
        else
          inactive_count = inactive_count + 1
          if (inactive_count > size(inactive_particles)) error stop "OhHelp inactive particle buffer is too small"
          inactive_particles(inactive_count) = inactive_particle
        end if
      end do
      if (region == 1) primary_count = active_count
    end do

    ohhelp_state%pbase = [0, primary_count, active_count]
    call update_ohhelp_particle_counts(ohhelp_state)
    call store_inactive_particle_view(particles, particle_count, inactive_particles, inactive_count)
  end subroutine advance_ohhelp_particle_buffer

  subroutine transbound_ohhelp_particle_buffer( &
    ohhelp_state, particles, particle_count, field_grid, dt, currmode, refresh_required, refresh_counts &
  )
    type(t_OhhelpRuntimeState), intent(inout) :: ohhelp_state
    type(t_DustParticle), allocatable, intent(inout) :: particles(:)
    integer, intent(inout) :: particle_count
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: dt
    integer, intent(inout) :: currmode
    logical, intent(out) :: refresh_required
    logical, intent(in), optional :: refresh_counts
    type(t_DustParticle), allocatable :: inactive_particles(:)
    integer :: inactive_count
    integer :: newmode
    logical :: update_counts_before_transbound

    refresh_required = .false.
    update_counts_before_transbound = .true.
    if (present(refresh_counts)) update_counts_before_transbound = refresh_counts
    if (update_counts_before_transbound) call update_ohhelp_particle_counts(ohhelp_state)
    allocate (inactive_particles(max(1, particle_count)))
    inactive_count = 0
    call preserve_inactive_particles(particles, particle_count, inactive_particles, inactive_count)
    newmode = transbound_ohhelp_runtime_state(ohhelp_state, currmode)
    call store_inactive_particle_view(particles, particle_count, inactive_particles, inactive_count)
    if (newmode == OHH_REQUIRES_BCAST) then
      refresh_required = .true.
      currmode = OHH_SECONDARY_MODE
    else
      currmode = newmode
    end if
  end subroutine transbound_ohhelp_particle_buffer

  subroutine materialize_ohhelp_particle_view(ohhelp_state, field_grid, particles, particle_count, dt)
    type(t_OhhelpRuntimeState), intent(in) :: ohhelp_state
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_DustParticle), allocatable, intent(inout) :: particles(:)
    integer, intent(inout) :: particle_count
    real(dp), intent(in) :: dt
    type(t_DustParticle), allocatable :: inactive_particles(:)
    integer :: inactive_count

    allocate (inactive_particles(max(1, particle_count)))
    inactive_count = 0
    call preserve_inactive_particles(particles, particle_count, inactive_particles, inactive_count)
    call ensure_particle_capacity(particles, ohhelp_state%pbase(3) + inactive_count)
    particle_count = inactive_count
    call restore_particles_from_ohhelp_buffer(ohhelp_state%pbuf, ohhelp_state%pbase, field_grid, particles, particle_count, dt=dt)
  end subroutine materialize_ohhelp_particle_view

  subroutine compact_ohhelp_particle_view_to_inactive(particles, particle_count)
    type(t_DustParticle), allocatable, intent(inout) :: particles(:)
    integer, intent(inout) :: particle_count
    type(t_DustParticle), allocatable :: inactive_particles(:)
    integer :: inactive_count

    allocate (inactive_particles(max(1, particle_count)))
    inactive_count = 0
    call preserve_inactive_particles(particles, particle_count, inactive_particles, inactive_count)
    call store_inactive_particle_view(particles, particle_count, inactive_particles, inactive_count)
  end subroutine compact_ohhelp_particle_view_to_inactive

  subroutine store_inactive_particle_view(particles, particle_count, inactive_particles, inactive_count)
    type(t_DustParticle), allocatable, intent(inout) :: particles(:)
    integer, intent(inout) :: particle_count
    type(t_DustParticle), intent(in) :: inactive_particles(:)
    integer, intent(in) :: inactive_count

    call ensure_particle_capacity(particles, inactive_count)
    if (inactive_count > 0) particles(1:inactive_count) = inactive_particles(1:inactive_count)
    particle_count = inactive_count
  end subroutine store_inactive_particle_view

  subroutine preserve_inactive_particles(particles, particle_count, inactive_particles, inactive_count)
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    type(t_DustParticle), intent(inout) :: inactive_particles(:)
    integer, intent(inout) :: inactive_count
    integer :: iparticle

    if (particle_count < 0 .or. particle_count > size(particles)) error stop "particle_count outside particle array"
    do iparticle = 1, particle_count
      if (particles(iparticle)%status == 0) cycle
      inactive_count = inactive_count + 1
      if (inactive_count > size(inactive_particles)) error stop "inactive particle buffer is too small"
      inactive_particles(inactive_count) = particles(iparticle)
    end do
  end subroutine preserve_inactive_particles

end module drift_simulator_ohhelp
