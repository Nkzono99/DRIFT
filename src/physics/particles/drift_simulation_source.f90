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

    generated_count = 0
    particle_weight = 0.0_dp
    generated_weight = 0.0_dp
    generated_charge = 0.0_dp
    generated_volume = 0.0_dp
    if (config%macro_particles_per_step <= 0 .or. local_macro_particles_per_step <= 0) return
    if (.not. launch_table%enabled) error stop "source.release_kernels is required for dust release"
    if (launch_table%count <= 0 .or. launch_table%total_rate <= 0.0_dp) return
    if (step < config%source_start_step) return
    end_step = config%source_end_step
    if (end_step < 0) end_step = config%max_steps
    if (step > end_step) return

    emit_count = min(local_macro_particles_per_step, size(particles) - particle_count)
    if (emit_count <= 0) return
    do i = 1, emit_count
      particle_count = particle_count + 1
      call fill_particle_from_launch_table( &
        config, launch_table, particles(particle_count), particle_weight, local_macro_particles_per_step &
      )
      if (particle_weight < 0.0_dp) then
        particle_count = particle_count - 1
        exit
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

  subroutine fill_particle_from_launch_table(config, table, particle, particle_weight, emit_count)
    type(t_DriftConfig), intent(in) :: config
    type(t_LaunchTable), intent(inout) :: table
    type(t_DustParticle), intent(inout) :: particle
    real(dp), intent(out) :: particle_weight
    integer, intent(in) :: emit_count
    integer :: face_slot
    integer :: size_slot
    integer :: rep_slot
    integer :: assignment_slot
    integer :: assignment_begin
    integer :: assignment_end
    integer :: flat
    real(dp) :: threshold
    real(dp) :: assignment_total

    particle_weight = -1.0_dp
    if (.not. table%enabled) return
    if (table%count <= 0) return
    if (table%total_rate <= 0.0_dp) return
    if (table%nsize <= 0) return

    call random_number(threshold)
    threshold = threshold * table%total_rate
    flat = sample_cdf_index(table%face_size_cdf, threshold)
    face_slot = 1 + (flat - 1) / table%nsize
    size_slot = flat - (face_slot - 1) * table%nsize
    if (face_slot < 1 .or. face_slot > table%count) return
    if (size_slot < 1 .or. size_slot > table%nsize) return

    rep_slot = 1
    assignment_begin = table%assignment_start(face_slot)
    assignment_end = table%assignment_end(face_slot)
    if (assignment_begin > 0 .and. assignment_end >= assignment_begin) then
      assignment_total = table%assignment_cdf(assignment_end)
      if (assignment_total > 0.0_dp) then
        call random_number(threshold)
        threshold = threshold * assignment_total
        assignment_slot = sample_cdf_index(table%assignment_cdf(assignment_begin:assignment_end), threshold)
        rep_slot = table%assignment_rep_slot(assignment_begin + assignment_slot - 1)
      end if
    end if
    if (rep_slot < 1 .or. rep_slot > table%nrep) rep_slot = 1

    particle%position = table%source_position(face_slot, :) + &
      table%launch_height(face_slot, size_slot) * table%source_normal(face_slot, :)
    particle%velocity = table%representative_velocity(rep_slot, size_slot) * table%source_normal(face_slot, :)
    particle%radius = table%radius(size_slot)
    particle%mass = particle_mass_for_radius(config, particle%radius)
    particle%charge = table%representative_charge(rep_slot, size_slot)
    particle%source_area = max(table%source_area(face_slot), tiny(1.0_dp))
    particle%source_face = table%source_face(face_slot)
    particle%size_bin = table%size_bin(size_slot)
    particle_weight = table%total_rate * config%dt / real(max(1, emit_count), dp)
  end subroutine fill_particle_from_launch_table

  integer function sample_cdf_index(cdf, threshold) result(index)
    real(dp), intent(in) :: cdf(:)
    real(dp), intent(in) :: threshold
    integer :: left
    integer :: right
    integer :: middle

    if (size(cdf) <= 0) then
      index = 0
      return
    end if
    left = 1
    right = size(cdf)
    do while (left < right)
      middle = (left + right) / 2
      if (threshold <= cdf(middle)) then
        right = middle
      else
        left = middle + 1
      end if
    end do
    index = left
  end function sample_cdf_index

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
