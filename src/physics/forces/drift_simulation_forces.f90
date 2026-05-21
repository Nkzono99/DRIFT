module drift_simulation_forces
  use drift_field, only: t_UniformField
  use drift_integrator, only: boris_leapfrog_velocity_update
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_fields, only: charging_values_at, electric_at
  use drift_simulation_geometry, only: nearest_surface_point, surface_index_for_source, vector_norm
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_SurfaceMesh
  implicit none
  private
  public :: update_particle_charge, advance_particle_with_runtime_field

contains

  subroutine update_particle_charge( &
      particle, charging_table, charging_mode, surface, explicit_photoemission, current_density, decrease_current, dt &
  )
    type(t_DustParticle), intent(inout) :: particle
    type(t_ChargingTable), intent(in) :: charging_table
    character(len=*), intent(in) :: charging_mode
    type(t_SurfaceMesh), intent(in) :: surface
    logical, intent(in) :: explicit_photoemission
    real(dp), intent(in) :: current_density
    logical, intent(in) :: decrease_current
    real(dp), intent(in) :: dt
    real(dp) :: q_eq
    real(dp) :: psi_eq
    real(dp) :: tau_q
    character(len=32) :: mode

    mode = trim(charging_mode)
    if (charging_table%enabled) then
      call charging_values_at(charging_table, particle%position, particle%size_bin, psi_eq, tau_q)
      q_eq = equilibrium_charge_for_radius(particle%radius, psi_eq)
      if (mode == "equilibrium") then
        particle%charge = q_eq
      else if (mode == "relaxation") then
        if (tau_q <= 0.0_dp) then
          particle%charge = q_eq
        else
          particle%charge = q_eq + (particle%charge - q_eq) * exp(-max(0.0_dp, dt) / tau_q)
        end if
      end if
    end if
    if (explicit_photoemission) then
      particle%charge = particle%charge + photoelectron_charge_increment(surface, particle, current_density, decrease_current, dt)
    end if
  end subroutine update_particle_charge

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

  real(dp) function photoelectron_charge_increment(surface, particle, current_density, decrease_current, dt) result(dq)
    type(t_SurfaceMesh), intent(in) :: surface
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(in) :: current_density
    logical, intent(in) :: decrease_current
    real(dp), intent(in) :: dt
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp) :: projected_area
    real(dp) :: cosine
    integer :: face

    dq = 0.0_dp
    if (current_density == 0.0_dp .or. dt <= 0.0_dp .or. particle%radius <= 0.0_dp) return
    cosine = 1.0_dp
    if (surface%enabled) then
      face = surface_index_for_source(surface, particle%source_face)
      if (face <= 0) return
      if (surface%illumination_flag(face) == 0) return
      if (decrease_current) cosine = max(0.0_dp, cos(surface%solar_incidence_angle(face)))
    end if
    projected_area = pi * particle%radius**2 * cosine
    dq = dt * current_density * projected_area
  end function photoelectron_charge_increment

  subroutine advance_particle_with_runtime_field( &
    particle, uniform_field, field_grid, surface_mesh, gravity, dt, electrostatic_enabled, &
    polarization_enabled, polarization_factor, polarization_step, &
    image_enabled, image_factor, image_min_distance, &
    ion_drag_enabled, ion_drag_velocity, ion_drag_density, ion_drag_ion_mass, &
    ion_drag_coefficient, ion_drag_thermal_speed, &
    near_surface_enabled, near_surface_factor, near_surface_debye_length, near_surface_cutoff_distance &
  )
    type(t_DustParticle), intent(inout) :: particle
    type(t_UniformField), intent(in) :: uniform_field
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_SurfaceMesh), intent(in) :: surface_mesh
    real(dp), intent(in) :: gravity(3)
    real(dp), intent(in) :: dt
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
    real(dp) :: electric(3)
    real(dp) :: extra_acceleration(3)

    electric = electric_at(uniform_field, field_grid, particle%position)

    if (particle%mass <= 0.0_dp) then
      particle%velocity = particle%velocity + dt * gravity
      particle%position = particle%position + dt * particle%velocity
      return
    else
      extra_acceleration = gravity
      if (polarization_enabled) then
        extra_acceleration = extra_acceleration + polarization_acceleration( &
          particle, uniform_field, field_grid, polarization_factor, polarization_step &
        )
      end if
      if (image_enabled) then
        extra_acceleration = extra_acceleration + image_force_acceleration( &
          surface_mesh, particle, image_factor, image_min_distance &
        )
      end if
      if (ion_drag_enabled) then
        extra_acceleration = extra_acceleration + ion_drag_acceleration( &
          particle, ion_drag_velocity, ion_drag_density, ion_drag_ion_mass, &
          ion_drag_coefficient, ion_drag_thermal_speed &
        )
      end if
      if (near_surface_enabled) then
        extra_acceleration = extra_acceleration + near_surface_acceleration( &
          surface_mesh, particle, near_surface_factor, near_surface_debye_length, near_surface_cutoff_distance &
        )
      end if
    end if
    if (.not. electrostatic_enabled) electric = 0.0_dp
    particle%velocity = boris_leapfrog_velocity_update( &
      particle%velocity, particle%charge, particle%mass, electric, uniform_field%magnetic, extra_acceleration, dt &
    )
    particle%position = particle%position + dt * particle%velocity
  end subroutine advance_particle_with_runtime_field

  function polarization_acceleration(particle, uniform_field, field_grid, factor, step) result(accel)
    type(t_DustParticle), intent(in) :: particle
    type(t_UniformField), intent(in) :: uniform_field
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: factor
    real(dp), intent(in) :: step
    real(dp) :: accel(3)
    real(dp) :: gradient(3)
    real(dp) :: delta
    real(dp) :: direction(3)
    real(dp) :: e_plus(3)
    real(dp) :: e_minus(3)
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp
    integer :: axis

    accel = 0.0_dp
    if (particle%mass <= 0.0_dp .or. particle%radius <= 0.0_dp .or. factor == 0.0_dp) return
    gradient = 0.0_dp
    do axis = 1, 3
      delta = polarization_difference_step(field_grid, step, axis)
      if (delta <= 0.0_dp) cycle
      direction = 0.0_dp
      direction(axis) = delta
      e_plus = electric_at(uniform_field, field_grid, particle%position + direction)
      e_minus = electric_at(uniform_field, field_grid, particle%position - direction)
      gradient(axis) = (sum(e_plus * e_plus) - sum(e_minus * e_minus)) / (2.0_dp * delta)
    end do
    accel = 2.0_dp * pi * epsilon_0 * particle%radius**3 * factor * gradient / particle%mass
  end function polarization_acceleration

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

  function image_force_acceleration(surface, particle, factor, min_distance) result(accel)
    type(t_SurfaceMesh), intent(in) :: surface
    type(t_DustParticle), intent(in) :: particle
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
    if (particle%mass <= 0.0_dp .or. particle%charge == 0.0_dp .or. factor == 0.0_dp) return

    call nearest_surface_point(surface, particle%position, closest, vector, raw_distance, normal, face, found)
    if (.not. found) return

    distance = max(raw_distance, min_distance, tiny(1.0_dp))
    if (raw_distance > 0.0_dp) then
      direction = -vector / raw_distance
    else
      normal_norm = vector_norm(normal)
      if (normal_norm <= 0.0_dp) return
      direction = -normal / normal_norm
    end if

    force_magnitude = factor * particle%charge**2 / (16.0_dp * pi * epsilon_0 * distance**2)
    accel = direction * (force_magnitude / particle%mass)
  end function image_force_acceleration

  function near_surface_acceleration(surface, particle, factor, debye_length, cutoff_distance) result(accel)
    type(t_SurfaceMesh), intent(in) :: surface
    type(t_DustParticle), intent(in) :: particle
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
    if (particle%mass <= 0.0_dp .or. particle%charge == 0.0_dp .or. factor == 0.0_dp) return

    call nearest_surface_point(surface, particle%position, closest, vector, distance, normal, face, found)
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
    accel = &
      particle%charge * factor * sigma * screening * direction / (2.0_dp * epsilon_0 * particle%mass)
  end function near_surface_acceleration

  function ion_drag_acceleration( &
    particle, ion_velocity, ion_density, ion_mass, coefficient, thermal_speed &
  ) result(accel)
    type(t_DustParticle), intent(in) :: particle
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
    if (particle%mass <= 0.0_dp .or. particle%radius <= 0.0_dp) return
    if (ion_density <= 0.0_dp .or. ion_mass <= 0.0_dp .or. coefficient == 0.0_dp) return

    relative_velocity = ion_velocity - particle%velocity
    speed = sqrt(sum(relative_velocity * relative_velocity))
    effective_speed = sqrt(speed * speed + max(0.0_dp, thermal_speed)**2)
    cross_section = pi * particle%radius**2
    accel = coefficient * cross_section * ion_density * ion_mass * effective_speed * relative_velocity / particle%mass
  end function ion_drag_acceleration
end module drift_simulation_forces
