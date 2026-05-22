module drift_simulator_ohhelp
  use drift_kinds, only: dp
  use drift_ohhelp_constants, only: OHHELP_REGION_COUNT, OHH_REQUIRES_BCAST, OHH_SECONDARY_MODE
  use drift_ohhelp_regions, only: configure_ohhelp_region_particle_ranges, &
    copy_ohhelp_primary_diagnostics_to_local, copy_ohhelp_primary_flux_to_local, merge_ohhelp_region_diagnostics, &
    reduce_ohhelp_region_flux, t_OhhelpRegionSet
  use drift_ohhelp_runtime, only: t_OhhelpRuntimeState, transbound_ohhelp_runtime_state, update_ohhelp_particle_counts
  use drift_ohhelp_spatial, only: restore_particles_from_ohhelp_buffer, sync_particles_to_ohhelp_buffer_by_region_ranges
  use drift_particle, only: t_DustParticle
  use drift_particle_storage, only: ensure_particle_capacity
  use drift_simulation_types, only: t_FieldGrid, t_FluxAccumulator
  implicit none
  private

  public :: prepare_ohhelp_for_output
  public :: sync_ohhelp_particles_before_advance
  public :: transbound_particles_ohhelp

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

    call configure_ohhelp_region_particle_ranges(regions, ohhelp_state%pbase, region_active, region_first, region_last)
    call sync_particles_to_ohhelp_buffer_by_region_ranges( &
      particles, particle_count, field_grid, nodes, ohhelp_state%pbuf, ohhelp_state%pbase, &
      region_active, region_first, region_last, primary_append_first=primary_append_first, dt=dt &
    )
    call update_ohhelp_particle_counts(ohhelp_state)
    call ensure_ohhelp_restore_capacity(particles, particle_count, ohhelp_state%pbase)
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
    type(t_DustParticle), allocatable, intent(inout) :: particles(:)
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
    call ensure_ohhelp_restore_capacity(particles, particle_count, ohhelp_state%pbase)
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

  subroutine ensure_ohhelp_restore_capacity(particles, particle_count, pbase)
    type(t_DustParticle), allocatable, intent(inout) :: particles(:)
    integer, intent(in) :: particle_count
    integer, intent(in) :: pbase(3)
    integer :: inactive_count
    integer :: iparticle

    if (any(pbase < 0) .or. pbase(2) > pbase(3)) error stop "invalid OhHelp particle bases"
    inactive_count = 0
    do iparticle = 1, particle_count
      if (particles(iparticle)%status /= 0) inactive_count = inactive_count + 1
    end do
    call ensure_particle_capacity(particles, pbase(3) + inactive_count)
  end subroutine ensure_ohhelp_restore_capacity

end module drift_simulator_ohhelp
