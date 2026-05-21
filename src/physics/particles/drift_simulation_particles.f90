module drift_simulation_particles
  use drift_field, only: t_UniformField
  use drift_finbound_collision, only: first_finbound_intersection, t_FinboundCollisionGeometry
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_accumulators, only: accumulate_flux_segment, accumulate_grid_impact_cic, &
    destroy_flux_accumulator, initialize_flux_accumulator_like, merge_flux_accumulator, &
    particle_solid_volume
  use drift_simulation_forces, only: advance_particle_with_runtime_field, update_particle_charge
  use drift_simulation_geometry, only: apply_domain_boundary, first_surface_intersection, is_sticking_boundary, &
    vector_norm
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator, t_SurfaceMesh
  implicit none
  private
  public :: advance_active_particles
  public :: advance_active_particles_for_regions

contains

  subroutine advance_active_particles( &
    particles, particle_count, field, gravity, dt, surface_detection_substep, particle_parallel, &
    field_grid, charging_table, charging_mode, surface_mesh, finbound_geometry, &
    explicit_photoemission, photoemission_current_density, photoemission_decrease_current, electrostatic_enabled, &
    polarization_enabled, polarization_factor, polarization_step, &
    image_enabled, image_factor, image_min_distance, &
    ion_drag_enabled, ion_drag_velocity, ion_drag_density, ion_drag_ion_mass, &
    ion_drag_coefficient, ion_drag_thermal_speed, &
    near_surface_enabled, near_surface_factor, near_surface_debye_length, near_surface_cutoff_distance, &
    domain_configured, domain_lower, domain_upper, periodic_axes, &
    escape_boundary_count, escape_boundary_charge, total_escape_weight, &
    impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, &
    collision_mode, flux, first_particle, last_particle &
  )
    type(t_DustParticle), intent(inout) :: particles(:)
    integer, intent(in) :: particle_count
    type(t_UniformField), intent(in) :: field
    real(dp), intent(in) :: gravity(3)
    real(dp), intent(in) :: dt
    real(dp), intent(in) :: surface_detection_substep
    logical, intent(in) :: particle_parallel
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_ChargingTable), intent(in) :: charging_table
    character(len=*), intent(in) :: charging_mode
    type(t_SurfaceMesh), intent(inout) :: surface_mesh
    type(t_FinboundCollisionGeometry), intent(in) :: finbound_geometry
    logical, intent(in) :: explicit_photoemission
    real(dp), intent(in) :: photoemission_current_density
    logical, intent(in) :: photoemission_decrease_current
    logical, intent(in) :: electrostatic_enabled
    logical, intent(in) :: polarization_enabled
    real(dp), intent(in) :: polarization_factor
    real(dp), intent(in) :: polarization_step
    logical, intent(in) :: image_enabled
    real(dp), intent(in) :: image_factor
    real(dp), intent(in) :: image_min_distance
    logical, intent(in) :: ion_drag_enabled
    real(dp), intent(in) :: ion_drag_velocity(3)
    real(dp), intent(in) :: ion_drag_density
    real(dp), intent(in) :: ion_drag_ion_mass
    real(dp), intent(in) :: ion_drag_coefficient
    real(dp), intent(in) :: ion_drag_thermal_speed
    logical, intent(in) :: near_surface_enabled
    real(dp), intent(in) :: near_surface_factor
    real(dp), intent(in) :: near_surface_debye_length
    real(dp), intent(in) :: near_surface_cutoff_distance
    logical, intent(in) :: domain_configured
    real(dp), intent(in) :: domain_lower(3)
    real(dp), intent(in) :: domain_upper(3)
    logical, intent(in) :: periodic_axes(3)
    real(dp), intent(inout) :: escape_boundary_count(6)
    real(dp), intent(inout) :: escape_boundary_charge(6)
    real(dp), intent(inout) :: total_escape_weight
    real(dp), intent(inout) :: impact_boundary_count(6)
    real(dp), intent(inout) :: impact_boundary_charge(6)
    real(dp), intent(inout) :: impact_boundary_volume(6)
    real(dp), intent(inout) :: total_impact_weight
    character(len=*), intent(in) :: collision_mode
    type(t_FluxAccumulator), intent(inout) :: flux
    integer, intent(in), optional :: first_particle
    integer, intent(in), optional :: last_particle
    integer :: iparticle
    integer :: first_active_particle
    integer :: last_active_particle
    type(t_FluxAccumulator) :: thread_flux
    real(dp) :: thread_escape_boundary_count(6)
    real(dp) :: thread_escape_boundary_charge(6)
    real(dp) :: thread_impact_boundary_count(6)
    real(dp) :: thread_impact_boundary_charge(6)
    real(dp) :: thread_impact_boundary_volume(6)
    real(dp) :: thread_total_escape_weight
    real(dp) :: thread_total_impact_weight

    first_active_particle = 1
    last_active_particle = particle_count
    if (present(first_particle)) first_active_particle = max(1, first_particle)
    if (present(last_particle)) last_active_particle = min(particle_count, last_particle)
    if (last_active_particle < first_active_particle) return

    if (particle_parallel) then
      !$omp parallel default(none) &
      !$omp& shared(particles, particle_count, field, gravity, dt, surface_detection_substep, &
      !$omp& field_grid, charging_table, charging_mode, surface_mesh, finbound_geometry, &
      !$omp& explicit_photoemission, photoemission_current_density, photoemission_decrease_current, electrostatic_enabled, &
      !$omp& polarization_enabled, polarization_factor, polarization_step, image_enabled, image_factor, image_min_distance, &
      !$omp& ion_drag_enabled, ion_drag_velocity, ion_drag_density, ion_drag_ion_mass, ion_drag_coefficient, &
      !$omp& ion_drag_thermal_speed, near_surface_enabled, near_surface_factor, near_surface_debye_length, &
      !$omp& near_surface_cutoff_distance, domain_configured, domain_lower, domain_upper, periodic_axes, collision_mode, &
      !$omp& first_active_particle, last_active_particle, &
      !$omp& escape_boundary_count, escape_boundary_charge, total_escape_weight, &
      !$omp& impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, flux) &
      !$omp& private(iparticle, thread_flux, thread_escape_boundary_count, thread_escape_boundary_charge, &
      !$omp& thread_impact_boundary_count, thread_impact_boundary_charge, thread_impact_boundary_volume, &
      !$omp& thread_total_escape_weight, thread_total_impact_weight)
      call initialize_flux_accumulator_like(flux, thread_flux)
      thread_escape_boundary_count = 0.0_dp
      thread_escape_boundary_charge = 0.0_dp
      thread_impact_boundary_count = 0.0_dp
      thread_impact_boundary_charge = 0.0_dp
      thread_impact_boundary_volume = 0.0_dp
      thread_total_escape_weight = 0.0_dp
      thread_total_impact_weight = 0.0_dp

      !$omp do
      do iparticle = first_active_particle, last_active_particle
        call advance_one_particle( &
          iparticle, thread_flux, thread_escape_boundary_count, thread_escape_boundary_charge, thread_total_escape_weight, &
          thread_impact_boundary_count, thread_impact_boundary_charge, thread_impact_boundary_volume, &
          thread_total_impact_weight, .false. &
        )
      end do
      !$omp end do

      !$omp critical(drift_accumulator_merge)
      escape_boundary_count = escape_boundary_count + thread_escape_boundary_count
      escape_boundary_charge = escape_boundary_charge + thread_escape_boundary_charge
      total_escape_weight = total_escape_weight + thread_total_escape_weight
      impact_boundary_count = impact_boundary_count + thread_impact_boundary_count
      impact_boundary_charge = impact_boundary_charge + thread_impact_boundary_charge
      impact_boundary_volume = impact_boundary_volume + thread_impact_boundary_volume
      total_impact_weight = total_impact_weight + thread_total_impact_weight
      call merge_flux_accumulator(flux, thread_flux)
      !$omp end critical(drift_accumulator_merge)

      call destroy_flux_accumulator(thread_flux)
      !$omp end parallel
    else
      do iparticle = first_active_particle, last_active_particle
        call advance_one_particle( &
          iparticle, flux, escape_boundary_count, escape_boundary_charge, total_escape_weight, &
          impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, .false. &
        )
      end do
    end if

  contains

    subroutine advance_one_particle( &
      iparticle, accum_flux, local_escape_count, local_escape_charge, local_escape_weight, &
      local_impact_count, local_impact_charge, local_impact_volume, local_impact_weight, atomic_updates &
    )
      integer, intent(in) :: iparticle
      type(t_FluxAccumulator), intent(inout) :: accum_flux
      real(dp), intent(inout) :: local_escape_count(6)
      real(dp), intent(inout) :: local_escape_charge(6)
      real(dp), intent(inout) :: local_escape_weight
      real(dp), intent(inout) :: local_impact_count(6)
      real(dp), intent(inout) :: local_impact_charge(6)
      real(dp), intent(inout) :: local_impact_volume(6)
      real(dp), intent(inout) :: local_impact_weight
      logical, intent(in) :: atomic_updates
      integer :: boundary
      integer :: hit_face
      integer :: finbound_tag
      real(dp) :: old_position(3)
      real(dp) :: hit_position(3)
      real(dp) :: displacement(3)
      real(dp) :: segment_length
      real(dp) :: segment_dt
      real(dp) :: hit_fraction

      if (particles(iparticle)%status /= 0) return

      old_position = particles(iparticle)%position
      call update_particle_charge( &
        particles(iparticle), charging_table, charging_mode, surface_mesh, explicit_photoemission, &
        photoemission_current_density, photoemission_decrease_current, dt &
      )
      call advance_particle_with_runtime_field( &
        particles(iparticle), field, field_grid, surface_mesh, gravity, dt, electrostatic_enabled, &
        polarization_enabled, polarization_factor, polarization_step, image_enabled, image_factor, image_min_distance, &
        ion_drag_enabled, ion_drag_velocity, ion_drag_density, ion_drag_ion_mass, ion_drag_coefficient, ion_drag_thermal_speed, &
        near_surface_enabled, near_surface_factor, near_surface_debye_length, near_surface_cutoff_distance &
      )
      if (finbound_geometry%enabled) then
        call first_finbound_intersection( &
          finbound_geometry, old_position, particles(iparticle)%position, finbound_tag, hit_position, hit_fraction &
        )
        if (finbound_tag > 0) then
          call record_surface_impact( &
            particles(iparticle), accum_flux, old_position, hit_position, hit_fraction, dt, periodic_axes, &
            local_impact_weight, atomic_updates &
          )
          return
        end if
      else if (surface_mesh%enabled) then
        call first_surface_intersection_with_substeps( &
          surface_mesh, old_position, particles(iparticle)%position, dt, surface_detection_substep, &
          hit_face, hit_position, segment_dt &
        )
        if (hit_face > 0) then
          call record_surface_impact( &
            particles(iparticle), accum_flux, old_position, hit_position, segment_dt, dt, periodic_axes, &
            local_impact_weight, atomic_updates &
          )
          return
        end if
      end if

      if (domain_configured) then
        call first_domain_boundary_intersection( &
          old_position, particles(iparticle)%position, domain_lower, domain_upper, periodic_axes, &
          boundary, hit_position, hit_fraction &
        )
        if (boundary > 0) then
          particles(iparticle)%position = hit_position
          displacement = hit_position - old_position
          segment_dt = max(0.0_dp, min(1.0_dp, hit_fraction)) * dt
          particles(iparticle)%flight_time = particles(iparticle)%flight_time + segment_dt
          particles(iparticle)%flight_distance = particles(iparticle)%flight_distance + vector_norm(displacement)
          call accumulate_flux_segment(accum_flux, old_position, particles(iparticle), segment_dt, periodic_axes, atomic_updates)
          call record_domain_boundary_event( &
            particles(iparticle), accum_flux, hit_position, boundary, local_escape_count, local_escape_charge, &
            local_escape_weight, local_impact_count, local_impact_charge, local_impact_volume, local_impact_weight, &
            atomic_updates &
          )
          return
        end if
      end if

      displacement = particles(iparticle)%position - old_position
      segment_length = vector_norm(displacement)
      particles(iparticle)%flight_time = particles(iparticle)%flight_time + dt
      particles(iparticle)%flight_distance = particles(iparticle)%flight_distance + segment_length
      call accumulate_flux_segment(accum_flux, old_position, particles(iparticle), dt, periodic_axes, atomic_updates)
      if (.not. domain_configured) return

      call apply_domain_boundary(particles(iparticle), domain_lower, domain_upper, periodic_axes, boundary)
      if (boundary <= 0) return
      hit_position = max(domain_lower, min(domain_upper, particles(iparticle)%position))
      call record_domain_boundary_event( &
        particles(iparticle), accum_flux, hit_position, boundary, local_escape_count, local_escape_charge, &
        local_escape_weight, local_impact_count, local_impact_charge, local_impact_volume, local_impact_weight, &
        atomic_updates &
      )
    end subroutine advance_one_particle

    subroutine record_domain_boundary_event( &
      particle, accum_flux, hit_position, boundary, local_escape_count, local_escape_charge, local_escape_weight, &
      local_impact_count, local_impact_charge, local_impact_volume, local_impact_weight, atomic_updates &
    )
      type(t_DustParticle), intent(inout) :: particle
      type(t_FluxAccumulator), intent(inout) :: accum_flux
      real(dp), intent(in) :: hit_position(3)
      integer, intent(in) :: boundary
      real(dp), intent(inout) :: local_escape_count(6)
      real(dp), intent(inout) :: local_escape_charge(6)
      real(dp), intent(inout) :: local_escape_weight
      real(dp), intent(inout) :: local_impact_count(6)
      real(dp), intent(inout) :: local_impact_charge(6)
      real(dp), intent(inout) :: local_impact_volume(6)
      real(dp), intent(inout) :: local_impact_weight
      logical, intent(in) :: atomic_updates

      particle%position = hit_position
      if (is_sticking_boundary(boundary, collision_mode)) then
        particle%status = 2
        local_impact_count(boundary) = local_impact_count(boundary) + particle%weight
        local_impact_charge(boundary) = local_impact_charge(boundary) + particle%weight * particle%charge
        local_impact_volume(boundary) = local_impact_volume(boundary) + particle%weight * particle_solid_volume(particle%radius)
        call accumulate_grid_impact_cic(accum_flux, hit_position, particle, local_impact_weight, atomic_updates)
      else
        particle%status = 1
        local_escape_count(boundary) = local_escape_count(boundary) + particle%weight
        local_escape_charge(boundary) = local_escape_charge(boundary) + particle%weight * particle%charge
        local_escape_weight = local_escape_weight + particle%weight
      end if
    end subroutine record_domain_boundary_event

    subroutine first_domain_boundary_intersection( &
      start, finish, lower, upper, periodic, boundary, hit_position, hit_fraction &
    )
      real(dp), intent(in) :: start(3)
      real(dp), intent(in) :: finish(3)
      real(dp), intent(in) :: lower(3)
      real(dp), intent(in) :: upper(3)
      logical, intent(in) :: periodic(3)
      integer, intent(out) :: boundary
      real(dp), intent(out) :: hit_position(3)
      real(dp), intent(out) :: hit_fraction
      integer :: axis
      real(dp) :: delta
      real(dp) :: candidate

      boundary = 0
      hit_fraction = 1.0_dp
      hit_position = finish
      do axis = 1, 3
        if (periodic(axis)) cycle
        delta = finish(axis) - start(axis)
        if (delta > 0.0_dp .and. start(axis) <= upper(axis) .and. finish(axis) > upper(axis)) then
          candidate = (upper(axis) - start(axis)) / delta
          if (candidate >= 0.0_dp .and. candidate <= 1.0_dp) then
            if (boundary == 0 .or. candidate < hit_fraction) then
              boundary = 2 * axis
              hit_fraction = candidate
            end if
          end if
        else if (delta < 0.0_dp .and. start(axis) >= lower(axis) .and. finish(axis) < lower(axis)) then
          candidate = (lower(axis) - start(axis)) / delta
          if (candidate >= 0.0_dp .and. candidate <= 1.0_dp) then
            if (boundary == 0 .or. candidate < hit_fraction) then
              boundary = 2 * axis - 1
              hit_fraction = candidate
            end if
          end if
        end if
      end do
      if (boundary > 0) hit_position = start + hit_fraction * (finish - start)
    end subroutine first_domain_boundary_intersection

    subroutine record_surface_impact( &
      particle, accum_flux, old_position, hit_position, hit_fraction, dt, periodic_axes, local_impact_weight, atomic_updates &
    )
      type(t_DustParticle), intent(inout) :: particle
      type(t_FluxAccumulator), intent(inout) :: accum_flux
      real(dp), intent(in) :: old_position(3)
      real(dp), intent(in) :: hit_position(3)
      real(dp), intent(in) :: hit_fraction
      real(dp), intent(in) :: dt
      logical, intent(in) :: periodic_axes(3)
      real(dp), intent(inout) :: local_impact_weight
      logical, intent(in) :: atomic_updates
      real(dp) :: displacement(3)
      real(dp) :: segment_dt

      particle%position = hit_position
      displacement = hit_position - old_position
      segment_dt = max(0.0_dp, min(1.0_dp, hit_fraction)) * dt
      particle%flight_time = particle%flight_time + segment_dt
      particle%flight_distance = particle%flight_distance + vector_norm(displacement)
      call accumulate_flux_segment(accum_flux, old_position, particle, segment_dt, periodic_axes, atomic_updates)
      particle%status = 2
      call accumulate_grid_impact_cic(accum_flux, hit_position, particle, local_impact_weight, atomic_updates)
    end subroutine record_surface_impact
  end subroutine advance_active_particles

  subroutine advance_active_particles_for_regions( &
    particles, particle_count, region_active, region_first, region_last, field, gravity, dt, surface_detection_substep, &
    particle_parallel, field_grid, charging_table, charging_mode, surface_mesh, finbound_geometry, &
    explicit_photoemission, photoemission_current_density, photoemission_decrease_current, electrostatic_enabled, &
    polarization_enabled, polarization_factor, polarization_step, &
    image_enabled, image_factor, image_min_distance, &
    ion_drag_enabled, ion_drag_velocity, ion_drag_density, ion_drag_ion_mass, &
    ion_drag_coefficient, ion_drag_thermal_speed, &
    near_surface_enabled, near_surface_factor, near_surface_debye_length, near_surface_cutoff_distance, &
    domain_configured, domain_lower, domain_upper, periodic_axes, &
    escape_boundary_count, escape_boundary_charge, total_escape_weight, &
    impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, &
    collision_mode, flux &
  )
    type(t_DustParticle), intent(inout) :: particles(:)
    integer, intent(in) :: particle_count
    logical, intent(in) :: region_active(:)
    integer, intent(in) :: region_first(:)
    integer, intent(in) :: region_last(:)
    type(t_UniformField), intent(in) :: field
    real(dp), intent(in) :: gravity(3)
    real(dp), intent(in) :: dt
    real(dp), intent(in) :: surface_detection_substep
    logical, intent(in) :: particle_parallel
    type(t_FieldGrid), intent(in) :: field_grid(:)
    type(t_ChargingTable), intent(in) :: charging_table(:)
    character(len=*), intent(in) :: charging_mode
    type(t_SurfaceMesh), intent(inout) :: surface_mesh
    type(t_FinboundCollisionGeometry), intent(in) :: finbound_geometry(:)
    logical, intent(in) :: explicit_photoemission
    real(dp), intent(in) :: photoemission_current_density
    logical, intent(in) :: photoemission_decrease_current
    logical, intent(in) :: electrostatic_enabled
    logical, intent(in) :: polarization_enabled
    real(dp), intent(in) :: polarization_factor
    real(dp), intent(in) :: polarization_step
    logical, intent(in) :: image_enabled
    real(dp), intent(in) :: image_factor
    real(dp), intent(in) :: image_min_distance
    logical, intent(in) :: ion_drag_enabled
    real(dp), intent(in) :: ion_drag_velocity(3)
    real(dp), intent(in) :: ion_drag_density
    real(dp), intent(in) :: ion_drag_ion_mass
    real(dp), intent(in) :: ion_drag_coefficient
    real(dp), intent(in) :: ion_drag_thermal_speed
    logical, intent(in) :: near_surface_enabled
    real(dp), intent(in) :: near_surface_factor
    real(dp), intent(in) :: near_surface_debye_length
    real(dp), intent(in) :: near_surface_cutoff_distance
    logical, intent(in) :: domain_configured
    real(dp), intent(in) :: domain_lower(3)
    real(dp), intent(in) :: domain_upper(3)
    logical, intent(in) :: periodic_axes(3)
    real(dp), intent(inout) :: escape_boundary_count(:, :)
    real(dp), intent(inout) :: escape_boundary_charge(:, :)
    real(dp), intent(inout) :: total_escape_weight(:)
    real(dp), intent(inout) :: impact_boundary_count(:, :)
    real(dp), intent(inout) :: impact_boundary_charge(:, :)
    real(dp), intent(inout) :: impact_boundary_volume(:, :)
    real(dp), intent(inout) :: total_impact_weight(:)
    character(len=*), intent(in) :: collision_mode
    type(t_FluxAccumulator), intent(inout) :: flux(:)
    integer :: region
    integer :: region_count

    region_count = size(region_active)
    if (size(region_first) /= region_count .or. size(region_last) /= region_count .or. &
      size(field_grid) /= region_count .or. size(charging_table) /= region_count .or. &
      size(finbound_geometry) /= region_count .or. size(flux) /= region_count .or. &
      size(escape_boundary_count, 2) /= region_count .or. size(escape_boundary_charge, 2) /= region_count .or. &
      size(impact_boundary_count, 2) /= region_count .or. size(impact_boundary_charge, 2) /= region_count .or. &
      size(impact_boundary_volume, 2) /= region_count .or. size(total_escape_weight) /= region_count .or. &
      size(total_impact_weight) /= region_count) then
      error stop "region particle advancement arrays must have matching sizes"
    end if
    if (size(escape_boundary_count, 1) /= 6 .or. size(escape_boundary_charge, 1) /= 6 .or. &
      size(impact_boundary_count, 1) /= 6 .or. size(impact_boundary_charge, 1) /= 6 .or. &
      size(impact_boundary_volume, 1) /= 6) then
      error stop "region boundary diagnostic arrays must have six boundary slots"
    end if
    do region = 1, region_count
      if (.not. region_active(region)) cycle
      if (region_last(region) < region_first(region)) cycle
      call advance_active_particles( &
        particles, particle_count, field, gravity, dt, surface_detection_substep, particle_parallel, &
        field_grid(region), charging_table(region), charging_mode, surface_mesh, finbound_geometry(region), &
        explicit_photoemission, photoemission_current_density, photoemission_decrease_current, electrostatic_enabled, &
        polarization_enabled, polarization_factor, polarization_step, &
        image_enabled, image_factor, image_min_distance, &
        ion_drag_enabled, ion_drag_velocity, ion_drag_density, ion_drag_ion_mass, ion_drag_coefficient, ion_drag_thermal_speed, &
        near_surface_enabled, near_surface_factor, near_surface_debye_length, near_surface_cutoff_distance, &
        domain_configured, domain_lower, domain_upper, periodic_axes, &
        escape_boundary_count(:, region), escape_boundary_charge(:, region), total_escape_weight(region), &
        impact_boundary_count(:, region), impact_boundary_charge(:, region), impact_boundary_volume(:, region), &
        total_impact_weight(region), &
        collision_mode, flux(region), first_particle=region_first(region), last_particle=region_last(region) &
      )
    end do
  end subroutine advance_active_particles_for_regions

  subroutine first_surface_intersection_with_substeps( &
    surface, start, finish, dt, max_substep, hit_face, hit_position, hit_fraction &
  )
    type(t_SurfaceMesh), intent(in) :: surface
    real(dp), intent(in) :: start(3)
    real(dp), intent(in) :: finish(3)
    real(dp), intent(in) :: dt
    real(dp), intent(in) :: max_substep
    integer, intent(out) :: hit_face
    real(dp), intent(out) :: hit_position(3)
    real(dp), intent(out) :: hit_fraction
    integer :: isegment
    integer :: nsegment
    integer :: candidate_face
    real(dp) :: start_fraction
    real(dp) :: finish_fraction
    real(dp) :: local_fraction
    real(dp) :: segment_start(3)
    real(dp) :: segment_finish(3)
    real(dp) :: candidate_position(3)

    if (dt <= 0.0_dp .or. max_substep <= 0.0_dp .or. max_substep >= dt) then
      call first_surface_intersection(surface, start, finish, hit_face, hit_position, hit_fraction)
      return
    end if

    hit_face = 0
    hit_position = finish
    hit_fraction = 1.0_dp
    nsegment = max(1, ceiling(dt / max_substep))
    do isegment = 1, nsegment
      start_fraction = real(isegment - 1, dp) / real(nsegment, dp)
      finish_fraction = real(isegment, dp) / real(nsegment, dp)
      segment_start = start + start_fraction * (finish - start)
      segment_finish = start + finish_fraction * (finish - start)
      call first_surface_intersection( &
        surface, segment_start, segment_finish, candidate_face, candidate_position, local_fraction &
      )
      if (candidate_face > 0) then
        hit_face = candidate_face
        hit_position = candidate_position
        hit_fraction = start_fraction + max(0.0_dp, min(1.0_dp, local_fraction)) * &
          (finish_fraction - start_fraction)
        return
      end if
    end do
  end subroutine first_surface_intersection_with_substeps
end module drift_simulation_particles
