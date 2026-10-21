module drift_ohhelp_particle_advance
  use drift_charging_transient, only: advance_transient_charge, record_equilibrium_status
  use drift_field, only: t_UniformField
  use drift_finbound_collision, only: first_finbound_intersection, t_FinboundCollisionGeometry
  use drift_kinds, only: dp
  use drift_ohhelp, only: oh_particle
  use drift_ohhelp_particle_codec, only: ohhelp_owner_rank_for_coordinate
  use drift_internal_units, only: configure_grid_step_units, grid_coordinate_to_si_position, &
    grid_displacement_to_si_displacement, si_position_to_grid_coordinate, si_velocity_to_step_velocity, &
    step_velocity_to_si_velocity, t_InternalUnitSystem
  use drift_integrator, only: boris_leapfrog_velocity_update
  use drift_simulation_accumulators, only: accumulate_flux_segment_values, accumulate_grid_impact_values, &
    particle_solid_volume
  use drift_simulation_fields, only: charging_status_at, charging_values_at_grid_coordinate, electric_at_grid_coordinate
  use drift_simulation_geometry, only: nearest_surface_point, vector_norm
  use drift_simulation_particles, only: t_ParticleAdvanceOptions
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator, t_SurfaceMesh
  implicit none
  private

  public :: advance_ohhelp_particle_state

contains

  subroutine advance_ohhelp_particle_state( &
    packed_particle, ownership_field_grid, nodes, dt, field, options, &
    field_grid, charging_table, charging_mode, surface_mesh, finbound_geometry, escape_boundary_count, &
    escape_boundary_charge, total_escape_weight, impact_boundary_count, impact_boundary_charge, impact_boundary_volume, &
    total_impact_weight, flux &
  )
    type(oh_particle), intent(inout) :: packed_particle
    type(t_FieldGrid), intent(in) :: ownership_field_grid
    integer, intent(in) :: nodes(3)
    real(dp), intent(in) :: dt
    type(t_UniformField), intent(in) :: field
    type(t_ParticleAdvanceOptions), intent(in) :: options
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_ChargingTable), intent(in) :: charging_table
    character(len=*), intent(in) :: charging_mode
    type(t_SurfaceMesh), intent(inout) :: surface_mesh
    type(t_FinboundCollisionGeometry), intent(in) :: finbound_geometry
    real(dp), intent(inout) :: escape_boundary_count(6)
    real(dp), intent(inout) :: escape_boundary_charge(6)
    real(dp), intent(inout) :: total_escape_weight
    real(dp), intent(inout) :: impact_boundary_count(6)
    real(dp), intent(inout) :: impact_boundary_charge(6)
    real(dp), intent(inout) :: impact_boundary_volume(6)
    real(dp), intent(inout) :: total_impact_weight
    type(t_FluxAccumulator), intent(inout) :: flux
    type(t_InternalUnitSystem) :: units
    real(dp) :: old_coordinate(3)
    real(dp) :: new_coordinate(3)
    real(dp) :: old_position_si(3)
    real(dp) :: new_position_si(3)
    real(dp) :: hit_position(3)
    real(dp) :: hit_coordinate(3)
    real(dp) :: step_velocity(3)
    real(dp) :: velocity(3)
    real(dp) :: electric(3)
    real(dp) :: acceleration(3)
    real(dp) :: surface_position_si(3)
    real(dp) :: displacement(3)
    real(dp) :: displacement_si(3)
    real(dp) :: domain_lower_coordinate(3)
    real(dp) :: domain_upper_coordinate(3)
    real(dp) :: segment_dt
    real(dp) :: hit_fraction
    integer :: boundary
    integer :: finbound_tag

    if (packed_particle%status /= 0) return

    units = configure_grid_step_units(ownership_field_grid, dt)
    old_coordinate = [packed_particle%x, packed_particle%y, packed_particle%z]
    step_velocity = [packed_particle%vx, packed_particle%vy, packed_particle%vz]
    velocity = step_velocity_to_si_velocity(units, step_velocity)
    new_coordinate = old_coordinate + step_velocity

    call update_ohhelp_particle_charge(packed_particle, charging_table, charging_mode, ownership_field_grid, new_coordinate, dt, &
      options%stochastic_max_mean_per_substep)
    electric = electric_at_grid_coordinate(field, field_grid, ownership_field_grid, new_coordinate)
    if (.not. options%electrostatic_enabled) electric = 0.0_dp

    acceleration = options%gravity
    if (options%polarization_enabled) then
      acceleration = acceleration + polarization_acceleration_values( &
        ownership_field_grid, new_coordinate, packed_particle%radius, packed_particle%mass, field, field_grid, &
        options%polarization_factor, options%polarization_step &
      )
    end if
    if (surface_mesh%enabled .and. (options%image_enabled .or. options%near_surface_enabled)) then
      surface_position_si = grid_coordinate_to_si_position(units, new_coordinate)
      if (options%image_enabled) then
        acceleration = acceleration + image_force_acceleration_values( &
          surface_mesh, surface_position_si, packed_particle%charge, packed_particle%mass, options%image_factor, &
          options%image_min_distance &
        )
      end if
      if (options%near_surface_enabled) then
        acceleration = acceleration + near_surface_acceleration_values( &
          surface_mesh, surface_position_si, packed_particle%charge, packed_particle%mass, options%near_surface_factor, &
          options%near_surface_debye_length, options%near_surface_cutoff_distance &
        )
      end if
    end if
    if (options%ion_drag_enabled) then
      acceleration = acceleration + ion_drag_acceleration_values( &
        velocity, packed_particle%radius, packed_particle%mass, options%ion_drag_velocity, options%ion_drag_density, &
        options%ion_drag_ion_mass, options%ion_drag_coefficient, options%ion_drag_thermal_speed &
      )
    end if
    if (packed_particle%mass <= 0.0_dp) then
      velocity = velocity + dt * acceleration
    else
      velocity = boris_leapfrog_velocity_update( &
        velocity, packed_particle%charge, packed_particle%mass, electric, field%magnetic, acceleration, dt &
      )
    end if
    step_velocity = si_velocity_to_step_velocity(units, velocity)

    if (finbound_geometry%enabled) then
      old_position_si = grid_coordinate_to_si_position(units, old_coordinate)
      new_position_si = grid_coordinate_to_si_position(units, new_coordinate)
      call first_finbound_intersection( &
        finbound_geometry, old_position_si, new_position_si, finbound_tag, hit_position, hit_fraction &
      )
      if (finbound_tag > 0) then
        hit_coordinate = si_position_to_grid_coordinate(units, hit_position)
        displacement = hit_coordinate - old_coordinate
        displacement_si = grid_displacement_to_si_displacement(units, displacement)
        segment_dt = max(0.0_dp, min(1.0_dp, hit_fraction)) * dt
        packed_particle%x = hit_coordinate(1)
        packed_particle%y = hit_coordinate(2)
        packed_particle%z = hit_coordinate(3)
        packed_particle%vx = step_velocity(1)
        packed_particle%vy = step_velocity(2)
        packed_particle%vz = step_velocity(3)
        packed_particle%flight_time = packed_particle%flight_time + segment_dt
        packed_particle%flight_distance = packed_particle%flight_distance + vector_norm(displacement_si)
        call accumulate_flux_segment_values( &
          flux, old_position_si, hit_position, packed_particle%radius, packed_particle%charge, packed_particle%weight, &
          packed_particle%size_bin, segment_dt, options%periodic_axes &
        )
        packed_particle%nid = -1
        packed_particle%status = 2
        call accumulate_grid_impact_values( &
          flux, hit_position, velocity, packed_particle%radius, packed_particle%charge, packed_particle%weight, &
          packed_particle%size_bin, total_impact_weight &
        )
        return
      end if
    end if
    if (options%domain_configured) then
      domain_lower_coordinate = si_position_to_grid_coordinate(units, options%domain_lower)
      domain_upper_coordinate = si_position_to_grid_coordinate(units, options%domain_upper)
      call first_domain_boundary_intersection( &
        old_coordinate, new_coordinate, domain_lower_coordinate, domain_upper_coordinate, options%periodic_axes, &
        boundary, hit_position, hit_fraction &
      )
      if (boundary > 0) then
        hit_coordinate = hit_position
        old_position_si = grid_coordinate_to_si_position(units, old_coordinate)
        hit_position = grid_coordinate_to_si_position(units, hit_coordinate)
        displacement = hit_coordinate - old_coordinate
        displacement_si = grid_displacement_to_si_displacement(units, displacement)
        segment_dt = max(0.0_dp, min(1.0_dp, hit_fraction)) * dt
        packed_particle%x = hit_coordinate(1)
        packed_particle%y = hit_coordinate(2)
        packed_particle%z = hit_coordinate(3)
        packed_particle%vx = step_velocity(1)
        packed_particle%vy = step_velocity(2)
        packed_particle%vz = step_velocity(3)
        packed_particle%flight_time = packed_particle%flight_time + segment_dt
        packed_particle%flight_distance = packed_particle%flight_distance + vector_norm(displacement_si)
        call accumulate_flux_segment_values( &
          flux, old_position_si, hit_position, packed_particle%radius, packed_particle%charge, packed_particle%weight, &
          packed_particle%size_bin, segment_dt, options%periodic_axes &
        )
        call record_domain_boundary_event( &
          packed_particle, hit_position, velocity, boundary, options%collision_mode, escape_boundary_count, &
          escape_boundary_charge, total_escape_weight, impact_boundary_count, impact_boundary_charge, &
          impact_boundary_volume, total_impact_weight, flux &
        )
        return
      end if
    end if

    displacement = new_coordinate - old_coordinate
    displacement_si = grid_displacement_to_si_displacement(units, displacement)
    packed_particle%x = new_coordinate(1)
    packed_particle%y = new_coordinate(2)
    packed_particle%z = new_coordinate(3)
    packed_particle%vx = step_velocity(1)
    packed_particle%vy = step_velocity(2)
    packed_particle%vz = step_velocity(3)
    packed_particle%flight_time = packed_particle%flight_time + dt
    packed_particle%flight_distance = packed_particle%flight_distance + vector_norm(displacement_si)
    old_position_si = grid_coordinate_to_si_position(units, old_coordinate)
    new_position_si = grid_coordinate_to_si_position(units, new_coordinate)
    call accumulate_flux_segment_values( &
      flux, old_position_si, new_position_si, packed_particle%radius, packed_particle%charge, packed_particle%weight, &
      packed_particle%size_bin, dt, options%periodic_axes &
    )
    if (options%domain_configured) then
      call apply_domain_boundary_to_ohhelp( &
        packed_particle, ownership_field_grid, nodes, units, options%domain_lower, options%domain_upper, &
        options%periodic_axes, velocity, options%collision_mode, escape_boundary_count, escape_boundary_charge, &
        total_escape_weight, impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, &
        flux &
      )
    else
      packed_particle%nid = ohhelp_owner_rank_for_coordinate(ownership_field_grid, new_coordinate, nodes)
    end if
  end subroutine advance_ohhelp_particle_state

  subroutine update_ohhelp_particle_charge(particle, charging_table, charging_mode, reference_grid, coordinate, dt, max_mean)
    type(oh_particle), intent(inout) :: particle
    type(t_ChargingTable), intent(in) :: charging_table
    character(len=*), intent(in) :: charging_mode
    type(t_FieldGrid), intent(in) :: reference_grid
    real(dp), intent(in) :: coordinate(3)
    real(dp), intent(in) :: dt, max_mean
    real(dp) :: position(3)
    real(dp) :: psi_eq
    real(dp) :: tau_q
    real(dp) :: q_eq
    character(len=32) :: mode

    if (.not. charging_table%enabled) return
    call charging_values_at_grid_coordinate(charging_table, reference_grid, coordinate, particle%size_bin, psi_eq, tau_q)
    q_eq = equilibrium_charge_for_radius(particle%radius, psi_eq)
    mode = trim(charging_mode)
    if (mode == "current_balance" .or. mode == "stochastic") then
      position = reference_grid%lower + reference_grid%spacing*coordinate
      call advance_transient_charge(particle%charge, particle%radius, charging_table, position, &
        psi_eq, mode, dt, max_mean)
    else if (mode == "equilibrium" .or. mode == "relaxation") then
      if (allocated(charging_table%equilibrium_status)) then
        position = reference_grid%lower + reference_grid%spacing*coordinate
        call record_equilibrium_status(charging_status_at(charging_table, position))
      end if
    end if
    if (mode == "equilibrium") then
      particle%charge = q_eq
    else if (mode == "relaxation") then
      if (tau_q <= 0.0_dp) then
        particle%charge = q_eq
      else
        particle%charge = q_eq + (particle%charge - q_eq) * exp(-max(0.0_dp, dt) / tau_q)
      end if
    end if
  end subroutine update_ohhelp_particle_charge

  pure real(dp) function equilibrium_charge_for_radius(radius, psi_eq) result(charge)
    real(dp), intent(in) :: radius
    real(dp), intent(in) :: psi_eq
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp

    if (radius > 0.0_dp) then
      charge = 4.0_dp * pi * epsilon_0 * radius * psi_eq
    else
      charge = 0.0_dp
    end if
  end function equilibrium_charge_for_radius

  function ion_drag_acceleration_values( &
    velocity, radius, mass, ion_velocity, ion_density, ion_mass, coefficient, thermal_speed &
  ) result(accel)
    real(dp), intent(in) :: velocity(3)
    real(dp), intent(in) :: radius
    real(dp), intent(in) :: mass
    real(dp), intent(in) :: ion_velocity(3)
    real(dp), intent(in) :: ion_density
    real(dp), intent(in) :: ion_mass
    real(dp), intent(in) :: coefficient
    real(dp), intent(in) :: thermal_speed
    real(dp) :: accel(3)
    real(dp) :: relative_velocity(3)
    real(dp) :: speed
    real(dp) :: effective_speed
    real(dp) :: cross_section
    real(dp), parameter :: pi = acos(-1.0_dp)

    accel = 0.0_dp
    if (mass <= 0.0_dp .or. radius <= 0.0_dp) return
    if (ion_density <= 0.0_dp .or. ion_mass <= 0.0_dp .or. coefficient == 0.0_dp) return

    relative_velocity = ion_velocity - velocity
    speed = sqrt(sum(relative_velocity * relative_velocity))
    effective_speed = sqrt(speed * speed + max(0.0_dp, thermal_speed)**2)
    cross_section = pi * radius**2
    accel = coefficient * cross_section * ion_density * ion_mass * effective_speed * relative_velocity / mass
  end function ion_drag_acceleration_values

  function polarization_acceleration_values( &
    reference_grid, coordinate, radius, mass, uniform_field, field_grid, factor, step &
  ) result(accel)
    type(t_FieldGrid), intent(in) :: reference_grid
    real(dp), intent(in) :: coordinate(3)
    real(dp), intent(in) :: radius
    real(dp), intent(in) :: mass
    type(t_UniformField), intent(in) :: uniform_field
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: factor
    real(dp), intent(in) :: step
    real(dp) :: accel(3)
    real(dp) :: gradient(3)
    real(dp) :: delta_si
    real(dp) :: delta_coordinate
    real(dp) :: direction(3)
    real(dp) :: e_plus(3)
    real(dp) :: e_minus(3)
    integer :: axis
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp

    accel = 0.0_dp
    if (mass <= 0.0_dp .or. radius <= 0.0_dp .or. factor == 0.0_dp) return
    gradient = 0.0_dp
    do axis = 1, 3
      delta_si = polarization_difference_step(field_grid, step, axis)
      if (delta_si <= 0.0_dp .or. reference_grid%spacing(axis) <= 0.0_dp) cycle
      delta_coordinate = delta_si / reference_grid%spacing(axis)
      direction = 0.0_dp
      direction(axis) = delta_coordinate
      e_plus = electric_at_grid_coordinate(uniform_field, field_grid, reference_grid, coordinate + direction)
      e_minus = electric_at_grid_coordinate(uniform_field, field_grid, reference_grid, coordinate - direction)
      gradient(axis) = (sum(e_plus * e_plus) - sum(e_minus * e_minus)) / (2.0_dp * delta_si)
    end do
    accel = 2.0_dp * pi * epsilon_0 * radius**3 * factor * gradient / mass
  end function polarization_acceleration_values

  real(dp) function polarization_difference_step(field_grid, configured_step, axis) result(delta)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: configured_step
    integer, intent(in) :: axis

    if (configured_step > 0.0_dp) then
      delta = configured_step
    else if (field_grid%enabled .and. field_grid%spacing(axis) > 0.0_dp) then
      delta = 0.5_dp * field_grid%spacing(axis)
    else
      delta = 1.0e-6_dp
    end if
  end function polarization_difference_step

  function image_force_acceleration_values(surface, position, charge, mass, factor, min_distance) result(accel)
    type(t_SurfaceMesh), intent(in) :: surface
    real(dp), intent(in) :: position(3)
    real(dp), intent(in) :: charge
    real(dp), intent(in) :: mass
    real(dp), intent(in) :: factor
    real(dp), intent(in) :: min_distance
    real(dp) :: accel(3)
    real(dp) :: closest(3)
    real(dp) :: vector(3)
    real(dp) :: normal(3)
    real(dp) :: direction(3)
    real(dp) :: raw_distance
    real(dp) :: distance
    real(dp) :: normal_norm
    real(dp) :: force_magnitude
    logical :: found
    integer :: face
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp

    accel = 0.0_dp
    if (.not. surface%enabled .or. surface%nfaces <= 0) return
    if (mass <= 0.0_dp .or. charge == 0.0_dp .or. factor == 0.0_dp) return

    call nearest_surface_point(surface, position, closest, vector, raw_distance, normal, face, found)
    if (.not. found) return

    distance = max(raw_distance, min_distance, tiny(1.0_dp))
    if (raw_distance > 0.0_dp) then
      direction = -vector / raw_distance
    else
      normal_norm = vector_norm(normal)
      if (normal_norm <= 0.0_dp) return
      direction = -normal / normal_norm
    end if

    force_magnitude = factor * charge**2 / (16.0_dp * pi * epsilon_0 * distance**2)
    accel = direction * (force_magnitude / mass)
  end function image_force_acceleration_values

  function near_surface_acceleration_values(surface, position, charge, mass, factor, debye_length, cutoff_distance) &
    result(accel)
    type(t_SurfaceMesh), intent(in) :: surface
    real(dp), intent(in) :: position(3)
    real(dp), intent(in) :: charge
    real(dp), intent(in) :: mass
    real(dp), intent(in) :: factor
    real(dp), intent(in) :: debye_length
    real(dp), intent(in) :: cutoff_distance
    real(dp) :: accel(3)
    real(dp) :: closest(3)
    real(dp) :: vector(3)
    real(dp) :: normal(3)
    real(dp) :: direction(3)
    real(dp) :: distance
    real(dp) :: normal_norm
    real(dp) :: screening
    real(dp) :: sigma
    integer :: face
    logical :: found
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp

    accel = 0.0_dp
    if (.not. surface%enabled .or. surface%nfaces <= 0) return
    if (mass <= 0.0_dp .or. charge == 0.0_dp .or. factor == 0.0_dp) return

    call nearest_surface_point(surface, position, closest, vector, distance, normal, face, found)
    if (.not. found .or. face < 1 .or. face > surface%nfaces) return
    if (cutoff_distance > 0.0_dp .and. distance > cutoff_distance) return

    sigma = surface%surface_charge_density(face)
    if (sigma == 0.0_dp) return

    normal_norm = vector_norm(normal)
    if (normal_norm <= 0.0_dp) return
    direction = normal / normal_norm
    if (dot_product(vector, direction) < 0.0_dp) direction = -direction

    screening = 1.0_dp
    if (debye_length > 0.0_dp) screening = exp(-distance / debye_length)
    accel = charge * factor * sigma * screening * direction / (2.0_dp * epsilon_0 * mass)
  end function near_surface_acceleration_values

  subroutine apply_domain_boundary_to_ohhelp( &
    particle, ownership_field_grid, nodes, units, domain_lower, domain_upper, periodic_axes, velocity, collision_mode, &
    escape_boundary_count, escape_boundary_charge, total_escape_weight, impact_boundary_count, impact_boundary_charge, &
    impact_boundary_volume, total_impact_weight, flux &
  )
    type(oh_particle), intent(inout) :: particle
    type(t_FieldGrid), intent(in) :: ownership_field_grid
    integer, intent(in) :: nodes(3)
    type(t_InternalUnitSystem), intent(in) :: units
    real(dp), intent(in) :: domain_lower(3)
    real(dp), intent(in) :: domain_upper(3)
    logical, intent(in) :: periodic_axes(3)
    real(dp), intent(in) :: velocity(3)
    character(len=*), intent(in) :: collision_mode
    real(dp), intent(inout) :: escape_boundary_count(6)
    real(dp), intent(inout) :: escape_boundary_charge(6)
    real(dp), intent(inout) :: total_escape_weight
    real(dp), intent(inout) :: impact_boundary_count(6)
    real(dp), intent(inout) :: impact_boundary_charge(6)
    real(dp), intent(inout) :: impact_boundary_volume(6)
    real(dp), intent(inout) :: total_impact_weight
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp) :: position(3)
    real(dp) :: coordinate(3)
    integer :: boundary
    integer :: axis
    real(dp) :: span

    coordinate = [particle%x, particle%y, particle%z]
    position = grid_coordinate_to_si_position(units, coordinate)
    do axis = 1, 3
      span = domain_upper(axis) - domain_lower(axis)
      if (periodic_axes(axis) .and. span > 0.0_dp) then
        position(axis) = domain_lower(axis) + modulo(position(axis) - domain_lower(axis), span)
      end if
    end do
    boundary = escape_boundary_index(position, domain_lower, domain_upper, periodic_axes)
    coordinate = si_position_to_grid_coordinate(units, position)
    particle%x = coordinate(1)
    particle%y = coordinate(2)
    particle%z = coordinate(3)
    if (boundary <= 0) then
      particle%nid = ohhelp_owner_rank_for_coordinate(ownership_field_grid, coordinate, nodes)
      return
    end if
    position = max(domain_lower, min(domain_upper, position))
    coordinate = si_position_to_grid_coordinate(units, position)
    particle%x = coordinate(1)
    particle%y = coordinate(2)
    particle%z = coordinate(3)
    call record_domain_boundary_event( &
      particle, position, velocity, boundary, collision_mode, escape_boundary_count, escape_boundary_charge, &
      total_escape_weight, impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, flux &
    )
  end subroutine apply_domain_boundary_to_ohhelp

  integer function escape_boundary_index(position, domain_lower, domain_upper, periodic_axes) result(boundary)
    real(dp), intent(in) :: position(3)
    real(dp), intent(in) :: domain_lower(3)
    real(dp), intent(in) :: domain_upper(3)
    logical, intent(in) :: periodic_axes(3)
    integer :: axis

    boundary = 0
    do axis = 1, 3
      if (periodic_axes(axis)) cycle
      if (position(axis) < domain_lower(axis)) then
        boundary = 2 * axis - 1
        return
      end if
      if (position(axis) > domain_upper(axis)) then
        boundary = 2 * axis
        return
      end if
    end do
  end function escape_boundary_index

  logical function is_sticking_boundary(boundary, collision_mode) result(sticking)
    integer, intent(in) :: boundary
    character(len=*), intent(in) :: collision_mode

    sticking = boundary == 5 .and. trim(collision_mode) == "stick"
  end function is_sticking_boundary

  subroutine record_domain_boundary_event( &
    particle, hit_position, velocity, boundary, collision_mode, escape_boundary_count, escape_boundary_charge, &
    total_escape_weight, impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, flux &
  )
    type(oh_particle), intent(inout) :: particle
    real(dp), intent(in) :: hit_position(3)
    real(dp), intent(in) :: velocity(3)
    integer, intent(in) :: boundary
    character(len=*), intent(in) :: collision_mode
    real(dp), intent(inout) :: escape_boundary_count(6)
    real(dp), intent(inout) :: escape_boundary_charge(6)
    real(dp), intent(inout) :: total_escape_weight
    real(dp), intent(inout) :: impact_boundary_count(6)
    real(dp), intent(inout) :: impact_boundary_charge(6)
    real(dp), intent(inout) :: impact_boundary_volume(6)
    real(dp), intent(inout) :: total_impact_weight
    type(t_FluxAccumulator), intent(inout) :: flux

    particle%nid = -1
    if (is_sticking_boundary(boundary, collision_mode)) then
      particle%status = 2
      impact_boundary_count(boundary) = impact_boundary_count(boundary) + particle%weight
      impact_boundary_charge(boundary) = impact_boundary_charge(boundary) + particle%weight * particle%charge
      impact_boundary_volume(boundary) = impact_boundary_volume(boundary) + &
        particle%weight * particle_solid_volume(particle%radius)
      call accumulate_grid_impact_values( &
        flux, hit_position, velocity, particle%radius, particle%charge, particle%weight, particle%size_bin, &
        total_impact_weight &
      )
    else
      particle%status = 1
      escape_boundary_count(boundary) = escape_boundary_count(boundary) + particle%weight
      escape_boundary_charge(boundary) = escape_boundary_charge(boundary) + particle%weight * particle%charge
      total_escape_weight = total_escape_weight + particle%weight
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

end module drift_ohhelp_particle_advance
