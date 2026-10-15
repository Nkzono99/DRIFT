module drift_simulation_source
  use drift_config, only: t_DriftConfig
  use drift_kinds, only: dp
  use drift_launch_models, only: LAUNCH_ANGLE_HISTOGRAM, LAUNCH_SPEED_HISTOGRAM, &
    sample_launch_histogram_direction, sample_launch_histogram_speed, sample_launch_model_direction, sample_launch_model_speed
  use drift_particle, only: t_DustParticle
  use drift_random, only: random_uniform
  use drift_simulation_accumulators, only: particle_solid_volume
  use drift_simulation_types, only: t_LaunchTable
  implicit none
  private
  public :: inject_particles, fill_particle_from_launch_table, particle_mass_for_radius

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

    if (particle_count + local_macro_particles_per_step > size(particles)) then
      error stop "particle storage is too small for requested source injection"
    end if
    emit_count = local_macro_particles_per_step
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
    integer :: launch_model_slot
    integer :: flat
    real(dp) :: threshold
    real(dp) :: assignment_total
    real(dp) :: launch_speed
    real(dp) :: launch_direction(3)
    real(dp) :: launch_normal(3)

    particle_weight = -1.0_dp
    if (.not. table%enabled) return
    if (table%count <= 0) return
    if (table%total_rate <= 0.0_dp) return
    if (table%nsize <= 0) return

    threshold = random_uniform()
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
        threshold = random_uniform()
        threshold = threshold * assignment_total
        assignment_slot = sample_cdf_index(table%assignment_cdf(assignment_begin:assignment_end), threshold)
        rep_slot = table%assignment_rep_slot(assignment_begin + assignment_slot - 1)
      end if
    end if
    if (rep_slot < 1 .or. rep_slot > table%nrep) rep_slot = 1

    particle%radius = table%radius(size_slot)
    if (allocated(table%radius_edges)) then
      select case (trim(table%radius_sampling))
      case ("uniform")
        particle%radius = table%radius_edges(size_slot) + random_uniform() * &
          (table%radius_edges(size_slot + 1) - table%radius_edges(size_slot))
      case ("log_uniform")
        particle%radius = exp(log(table%radius_edges(size_slot)) + random_uniform() * &
          log(table%radius_edges(size_slot + 1) / table%radius_edges(size_slot)))
      end select
    end if
    particle%mass = particle_mass_for_radius(config, particle%radius)
    particle%position = table%source_position(face_slot, :) + &
      table%launch_height(face_slot, size_slot) * table%source_normal(face_slot, :)
    launch_normal = table%source_normal(face_slot, :)
    if (table%launch_model_enabled .and. allocated(table%launch_model_id)) then
      launch_model_slot = table%launch_model_id(face_slot)
      if (launch_model_slot >= 1 .and. launch_model_slot <= table%nlaunch_model) then
        if (table%launch_speed_kind(launch_model_slot) == LAUNCH_SPEED_HISTOGRAM) then
          launch_speed = sample_launch_histogram_speed( &
            table%launch_speed_histogram_start(launch_model_slot), &
            table%launch_speed_histogram_count(launch_model_slot), &
            table%launch_speed_histogram_bin_edges, table%launch_speed_histogram_cdf &
          )
        else
          launch_speed = sample_launch_model_speed( &
            table%launch_speed_kind(launch_model_slot), table%launch_speed_param1(launch_model_slot), &
            table%launch_speed_param2(launch_model_slot), table%launch_speed_param3(launch_model_slot), particle%mass &
          )
        end if
        if (table%launch_angle_kind(launch_model_slot) == LAUNCH_ANGLE_HISTOGRAM) then
          call sample_launch_histogram_direction( &
            table%launch_angle_histogram_start(launch_model_slot), &
            table%launch_angle_histogram_count(launch_model_slot), &
            table%launch_angle_theta_edges, table%launch_angle_phi_edges, table%launch_angle_histogram_cdf, &
            launch_normal, launch_direction &
          )
        else
          call sample_launch_model_direction( &
            table%launch_angle_kind(launch_model_slot), table%launch_angle_param1(launch_model_slot), &
            table%launch_angle_param2(launch_model_slot), launch_normal, launch_direction &
          )
        end if
        particle%velocity = launch_speed * launch_direction
      else
        particle%velocity = table%representative_velocity(rep_slot, size_slot) * launch_normal
      end if
    else
      particle%velocity = table%representative_velocity(rep_slot, size_slot) * launch_normal
    end if
    particle%charge = table%representative_charge(rep_slot, size_slot)
    if (allocated(table%representative_surface_potential)) then
      particle%charge = 4.0_dp * acos(-1.0_dp) * 8.8541878128e-12_dp * particle%radius * &
        table%representative_surface_potential(rep_slot, size_slot)
    end if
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

  real(dp) function particle_mass_for_radius(config, radius) result(mass)
    type(t_DriftConfig), intent(in) :: config
    real(dp), intent(in) :: radius

    if (config%dust_density <= 0.0_dp) error stop "dust.density must be positive for release-kernel runtime mass"
    mass = config%dust_density * particle_solid_volume(radius)
  end function particle_mass_for_radius
end module drift_simulation_source
