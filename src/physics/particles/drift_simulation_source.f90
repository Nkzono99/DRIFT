module drift_simulation_source
  use drift_config, only: t_DriftConfig
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_accumulators, only: particle_solid_volume
  use drift_simulation_types, only: t_LaunchTable
  implicit none
  private
  public :: initialize_random_seed, inject_particles, fill_particle_from_launch_table, sample_particle_radius, &
    sample_radius_bin, particle_mass_for_radius

contains

  subroutine inject_particles( &
      config, launch_table, particles, particle_count, next_particle_id, step, generated_count, &
      local_macro_particles_per_step, particle_weight, generated_weight, generated_charge, generated_volume &
  )
    type(t_DriftConfig), intent(in) :: config
    type(t_LaunchTable), intent(inout) :: launch_table
    type(t_DustParticle), intent(inout) :: particles(:)
    integer, intent(inout) :: particle_count
    integer, intent(inout) :: next_particle_id
    integer, intent(in) :: step
    integer, intent(out) :: generated_count
    integer, intent(in) :: local_macro_particles_per_step
    real(dp), intent(out) :: particle_weight
    real(dp), intent(out) :: generated_weight
    real(dp), intent(out) :: generated_charge
    real(dp), intent(out) :: generated_volume
    integer :: i
    integer :: emit_count
    integer :: end_step
    real(dp) :: radius
    real(dp) :: mass
    real(dp) :: base_weight

    generated_count = 0
    particle_weight = 0.0_dp
    generated_weight = 0.0_dp
    generated_charge = 0.0_dp
    generated_volume = 0.0_dp
    if (config%macro_particles_per_step <= 0 .or. local_macro_particles_per_step <= 0) return
    if (config%source_flux <= 0.0_dp .and. .not. launch_table%enabled) return
    if (launch_table%enabled .and. launch_table%count <= 0) return
    if (step < config%source_start_step) return
    end_step = config%source_end_step
    if (end_step < 0) end_step = config%max_steps
    if (step > end_step) return

    emit_count = min(local_macro_particles_per_step, size(particles) - particle_count)
    if (emit_count <= 0) return
    base_weight = config%source_flux * config%dt / real(config%macro_particles_per_step, dp)
    particle_weight = base_weight
    do i = 1, emit_count
      particle_count = particle_count + 1
      if (launch_table%enabled) then
        call fill_particle_from_launch_table(config, launch_table, particles(particle_count), particle_weight)
        if (particle_weight < 0.0_dp) then
          particle_count = particle_count - 1
          exit
        end if
      else
        radius = sample_particle_radius(config)
        mass = particle_mass_for_radius(config, radius)
        particles(particle_count)%position = config%source_position
        particles(particle_count)%velocity = config%source_velocity
        particles(particle_count)%radius = radius
        particles(particle_count)%mass = mass
        particles(particle_count)%charge = config%dust_charge
        particles(particle_count)%source_area = 1.0_dp
        particles(particle_count)%source_face = 0
        particles(particle_count)%size_bin = 0
        particle_weight = base_weight
      end if
      particles(particle_count)%id = next_particle_id
      particles(particle_count)%weight = particle_weight
      particles(particle_count)%source_time = real(step, dp) * config%dt
      particles(particle_count)%flight_time = 0.0_dp
      particles(particle_count)%flight_distance = 0.0_dp
      particles(particle_count)%status = 0
      generated_weight = generated_weight + particle_weight
      generated_charge = generated_charge + particle_weight * particles(particle_count)%charge
      generated_volume = generated_volume + particle_weight * particle_solid_volume(particles(particle_count)%radius)
      next_particle_id = next_particle_id + 1
      generated_count = generated_count + 1
    end do
  end subroutine inject_particles

  subroutine fill_particle_from_launch_table(config, table, particle, particle_weight)
    type(t_DriftConfig), intent(in) :: config
    type(t_LaunchTable), intent(inout) :: table
    type(t_DustParticle), intent(inout) :: particle
    real(dp), intent(out) :: particle_weight
    integer :: row

    particle_weight = -1.0_dp
    if (.not. table%enabled) return
    if (table%count <= 0) return
    if (table%cursor > table%count) then
      do while (table%cursor > table%count)
        table%cursor = table%cursor - table%count
      end do
    end if

    row = table%cursor
    table%cursor = table%cursor + max(1, table%stride)
    particle%position = table%position(:, row)
    particle%velocity = table%velocity(:, row)
    particle%radius = table%radius(row)
    particle%mass = table%mass(row)
    if (particle%mass <= 0.0_dp) particle%mass = particle_mass_for_radius(config, particle%radius)
    particle%charge = table%charge(row)
    particle%source_area = table%source_area(row)
    particle%source_face = table%source_face(row)
    particle%size_bin = table%size_bin(row)

    particle_weight = table%weight_rate(row) * config%dt
    if (particle_weight <= 0.0_dp .and. config%source_flux > 0.0_dp) then
      particle_weight = config%source_flux * config%dt / real(max(1, config%macro_particles_per_step), dp)
    end if
    if (particle_weight <= 0.0_dp) particle_weight = 1.0_dp
  end subroutine fill_particle_from_launch_table

  subroutine initialize_random_seed(seed)
    integer, intent(in) :: seed
    integer, allocatable :: seed_values(:)
    integer :: n
    integer :: i

    call random_seed(size=n)
    allocate (seed_values(n))
    do i = 1, n
      seed_values(i) = max(1, mod(seed + 104729 * i, 2147483647))
    end do
    call random_seed(put=seed_values)
  end subroutine initialize_random_seed

  real(dp) function sample_particle_radius(config) result(radius)
    type(t_DriftConfig), intent(in) :: config
    integer :: bin
    real(dp) :: u
    real(dp) :: lower
    real(dp) :: upper

    if (allocated(config%dust_radius_edges) .and. size(config%dust_radius_edges) >= 2 .and. &
        trim(config%dust_radius_sampling) /= "bin_center") then
      bin = sample_radius_bin(config, size(config%dust_radius_edges) - 1)
      lower = config%dust_radius_edges(bin)
      upper = config%dust_radius_edges(bin + 1)
      if (lower <= 0.0_dp .or. upper <= lower) error stop "dust.radius_edges must be positive and increasing"
      call random_number(u)
      if (trim(config%dust_radius_sampling) == "log_uniform") then
        radius = exp(log(lower) + u * (log(upper) - log(lower)))
      else if (trim(config%dust_radius_sampling) == "uniform") then
        radius = lower + u * (upper - lower)
      else
        error stop "dust.radius_sampling must be bin_center, uniform, or log_uniform"
      end if
      return
    end if

    if (allocated(config%dust_radius_bins) .and. size(config%dust_radius_bins) > 0) then
      bin = sample_radius_bin(config, size(config%dust_radius_bins))
      radius = config%dust_radius_bins(bin)
    else
      radius = config%dust_radius
    end if
  end function sample_particle_radius

  integer function sample_radius_bin(config, nbin) result(bin)
    type(t_DriftConfig), intent(in) :: config
    integer, intent(in) :: nbin
    real(dp) :: total
    real(dp) :: threshold
    real(dp) :: running
    integer :: i

    if (nbin <= 1) then
      bin = 1
      return
    end if

    if (allocated(config%dust_size_weights) .and. size(config%dust_size_weights) == nbin .and. &
        all(config%dust_size_weights >= 0.0_dp) .and. sum(config%dust_size_weights) > 0.0_dp) then
      total = sum(config%dust_size_weights)
      call random_number(threshold)
      threshold = threshold * total
      running = 0.0_dp
      do i = 1, nbin
        running = running + config%dust_size_weights(i)
        if (threshold <= running) then
          bin = i
          return
        end if
      end do
      bin = nbin
      return
    end if

    call random_number(threshold)
    bin = min(nbin, int(threshold * real(nbin, dp)) + 1)
  end function sample_radius_bin

  real(dp) function particle_mass_for_radius(config, radius) result(mass)
    type(t_DriftConfig), intent(in) :: config
    real(dp), intent(in) :: radius

    if (config%dust_density > 0.0_dp) then
      mass = config%dust_density * particle_solid_volume(radius)
    else
      mass = config%dust_mass
    end if
  end function particle_mass_for_radius
end module drift_simulation_source
