module drift_simulation_particles
  use drift_field, only: t_UniformField
  use drift_finbound_collision, only: first_finbound_intersection, t_FinboundCollisionGeometry
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_accumulators, only: accumulate_flux_segment, accumulate_surface_impact, particle_solid_volume
  use drift_simulation_forces, only: advance_particle_with_runtime_field, update_particle_charge
  use drift_simulation_geometry, only: apply_domain_boundary, first_surface_intersection, is_sticking_boundary, &
    nearest_surface_point, vector_norm
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator, t_SurfaceMesh
  implicit none
  private
  public :: advance_active_particles

contains

  subroutine advance_active_particles( &
    particles, particle_count, field, gravity, dt, surface_detection_substep, particle_parallel, &
    field_grid, charging_table, charging_mode, surface_mesh, finbound_geometry, &
    explicit_photoemission, photoemission_current_density, electrostatic_enabled, &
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
    integer :: iparticle
    integer :: boundary
    integer :: hit_face
    integer :: finbound_tag
    real(dp) :: old_position(3)
    real(dp) :: hit_position(3)
    real(dp) :: closest_position(3)
    real(dp) :: closest_vector(3)
    real(dp) :: closest_distance
    real(dp) :: closest_normal(3)
    real(dp) :: segment_length
    real(dp) :: segment_dt
    real(dp) :: hit_fraction
    logical :: found_surface_face

    !$omp parallel do default(none) &
    !$omp& shared(particles, particle_count, field, gravity, dt, surface_detection_substep, &
    !$omp& particle_parallel, field_grid, charging_table, charging_mode, surface_mesh, finbound_geometry, &
    !$omp& explicit_photoemission, photoemission_current_density, &
    !$omp& electrostatic_enabled, domain_configured, domain_lower, &
    !$omp& polarization_enabled, polarization_factor, polarization_step, &
    !$omp& image_enabled, image_factor, image_min_distance, &
    !$omp& ion_drag_enabled, ion_drag_velocity, ion_drag_density, ion_drag_ion_mass, &
    !$omp& ion_drag_coefficient, ion_drag_thermal_speed, &
    !$omp& near_surface_enabled, near_surface_factor, near_surface_debye_length, near_surface_cutoff_distance, &
    !$omp& domain_upper, periodic_axes, escape_boundary_count, escape_boundary_charge, total_escape_weight, &
    !$omp& impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, &
    !$omp& collision_mode, flux) &
    !$omp& private(iparticle, boundary, hit_face, finbound_tag, old_position, hit_position, &
    !$omp& closest_position, closest_vector, closest_distance, closest_normal, segment_length, &
    !$omp& segment_dt, hit_fraction, found_surface_face) if(particle_parallel)
    do iparticle = 1, particle_count
      if (particles(iparticle)%status == 0) then
        old_position = particles(iparticle)%position
        call update_particle_charge( &
          particles(iparticle), charging_table, charging_mode, surface_mesh, &
          explicit_photoemission, photoemission_current_density, dt &
        )
        call advance_particle_with_runtime_field( &
          particles(iparticle), field, field_grid, surface_mesh, gravity, dt, electrostatic_enabled, &
          polarization_enabled, polarization_factor, polarization_step, &
          image_enabled, image_factor, image_min_distance, &
          ion_drag_enabled, ion_drag_velocity, ion_drag_density, ion_drag_ion_mass, &
          ion_drag_coefficient, ion_drag_thermal_speed, &
          near_surface_enabled, near_surface_factor, near_surface_debye_length, near_surface_cutoff_distance &
        )
        if (finbound_geometry%enabled) then
          call first_finbound_intersection( &
            finbound_geometry, old_position, particles(iparticle)%position, &
            finbound_tag, hit_position, hit_fraction &
          )
          if (finbound_tag > 0) then
            particles(iparticle)%position = hit_position
            segment_length = vector_norm(hit_position - old_position)
            segment_dt = max(0.0_dp, min(1.0_dp, hit_fraction)) * dt
            particles(iparticle)%flight_time = particles(iparticle)%flight_time + segment_dt
            particles(iparticle)%flight_distance = particles(iparticle)%flight_distance + segment_length
            call accumulate_flux_segment(flux, old_position, particles(iparticle), segment_dt, periodic_axes)
            particles(iparticle)%status = 2
            if (surface_mesh%enabled) then
              call nearest_surface_point( &
                surface_mesh, hit_position, closest_position, closest_vector, closest_distance, &
                closest_normal, hit_face, found_surface_face &
              )
              if (found_surface_face) then
                call accumulate_surface_impact(surface_mesh, hit_face, particles(iparticle), total_impact_weight)
              else
                call accumulate_direct_impact(particles(iparticle), total_impact_weight)
              end if
            else
              call accumulate_direct_impact(particles(iparticle), total_impact_weight)
            end if
            cycle
          end if
        else if (surface_mesh%enabled) then
          call first_surface_intersection_with_substeps( &
            surface_mesh, old_position, particles(iparticle)%position, dt, surface_detection_substep, &
            hit_face, hit_position, segment_dt &
          )
          if (hit_face > 0) then
            particles(iparticle)%position = hit_position
            segment_length = vector_norm(hit_position - old_position)
            segment_dt = max(0.0_dp, min(1.0_dp, segment_dt)) * dt
            particles(iparticle)%flight_time = particles(iparticle)%flight_time + segment_dt
            particles(iparticle)%flight_distance = particles(iparticle)%flight_distance + segment_length
            call accumulate_flux_segment(flux, old_position, particles(iparticle), segment_dt, periodic_axes)
            particles(iparticle)%status = 2
            call accumulate_surface_impact(surface_mesh, hit_face, particles(iparticle), total_impact_weight)
            cycle
          end if
        end if
        segment_length = vector_norm(particles(iparticle)%position - old_position)
        particles(iparticle)%flight_time = particles(iparticle)%flight_time + dt
        particles(iparticle)%flight_distance = particles(iparticle)%flight_distance + segment_length
        call accumulate_flux_segment(flux, old_position, particles(iparticle), dt, periodic_axes)
        if (domain_configured) then
          call apply_domain_boundary(particles(iparticle), domain_lower, domain_upper, periodic_axes, boundary)
          if (boundary > 0) then
            if (is_sticking_boundary(boundary, collision_mode)) then
              particles(iparticle)%status = 2
              !$omp atomic update
              impact_boundary_count(boundary) = impact_boundary_count(boundary) + particles(iparticle)%weight
              !$omp atomic update
              impact_boundary_charge(boundary) = impact_boundary_charge(boundary) + &
                particles(iparticle)%weight * particles(iparticle)%charge
              !$omp atomic update
              impact_boundary_volume(boundary) = impact_boundary_volume(boundary) + &
                particles(iparticle)%weight * particle_solid_volume(particles(iparticle)%radius)
              !$omp atomic update
              total_impact_weight = total_impact_weight + particles(iparticle)%weight
            else
              particles(iparticle)%status = 1
              !$omp atomic update
              escape_boundary_count(boundary) = escape_boundary_count(boundary) + particles(iparticle)%weight
              !$omp atomic update
              escape_boundary_charge(boundary) = escape_boundary_charge(boundary) + &
                particles(iparticle)%weight * particles(iparticle)%charge
              !$omp atomic update
              total_escape_weight = total_escape_weight + particles(iparticle)%weight
            end if
          end if
        end if
      end if
    end do
    !$omp end parallel do
  end subroutine advance_active_particles

  subroutine accumulate_direct_impact(particle, total_impact_weight)
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(inout) :: total_impact_weight

    !$omp atomic update
    total_impact_weight = total_impact_weight + particle%weight
  end subroutine accumulate_direct_impact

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
