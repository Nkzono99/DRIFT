module drift_particle_advance_options
  use drift_config, only: t_DriftConfig
  use drift_simulation_particles, only: t_ParticleAdvanceOptions
  implicit none
  private

  public :: configure_particle_advance_options

contains

  subroutine configure_particle_advance_options(config, options)
    type(t_DriftConfig), intent(in) :: config
    type(t_ParticleAdvanceOptions), intent(out) :: options

    options%gravity = config%gravity
    options%dt = config%dt
    options%stochastic_max_mean_per_substep = config%stochastic_max_mean_per_substep
    options%relaxation_time_s = config%relaxation_time_s
    options%particle_parallel = config%particle_parallel
    options%electrostatic_enabled = config%force_electrostatic
    options%polarization_enabled = config%force_polarization
    options%polarization_factor = config%polarization_factor
    options%polarization_step = config%polarization_step
    options%image_enabled = config%force_image
    options%image_factor = config%image_force_factor
    options%image_min_distance = config%image_force_min_distance
    options%ion_drag_enabled = config%force_ion_drag
    options%ion_drag_velocity = config%ion_drag_velocity
    options%ion_drag_density = config%ion_drag_density
    options%ion_drag_ion_mass = config%ion_drag_ion_mass
    options%ion_drag_coefficient = config%ion_drag_coefficient
    options%ion_drag_thermal_speed = config%ion_drag_thermal_speed
    options%near_surface_enabled = config%force_near_surface
    options%near_surface_factor = config%near_surface_factor
    options%near_surface_debye_length = config%near_surface_debye_length
    options%near_surface_cutoff_distance = config%near_surface_cutoff_distance
    options%domain_configured = config%domain_configured
    options%domain_lower = config%domain_lower
    options%domain_upper = config%domain_upper
    options%periodic_axes = config%periodic_axes
    options%collision_mode = config%collision_mode
  end subroutine configure_particle_advance_options

end module drift_particle_advance_options
