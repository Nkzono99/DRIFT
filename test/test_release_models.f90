program test_release_models
  use drift_config, only: t_DriftConfig
  use drift_kinds, only: dp
  use drift_launch_models, only: LAUNCH_ANGLE_COSINE_POWER, LAUNCH_ANGLE_HISTOGRAM, LAUNCH_SPEED_CONSTANT, &
    LAUNCH_SPEED_HISTOGRAM
  use drift_particle, only: t_DustParticle
  use drift_random, only: initialize_random_seed
  use drift_simulation_source, only: fill_particle_from_launch_table
  use drift_simulation_types, only: t_LaunchTable
  use test_helpers, only: assert_close, assert_true
  implicit none

  call test_fill_particle_samples_launch_model_direction()
  call test_fill_particle_samples_histogram_launch_model()
  call test_surface_equilibrium_sampled_radius()

  print *, "test_release_models: all tests passed."

contains

  subroutine test_fill_particle_samples_launch_model_direction()
    type(t_DriftConfig) :: config
    type(t_LaunchTable) :: table
    type(t_DustParticle) :: particle
    real(dp) :: particle_weight
    real(dp) :: speed

    config%dt = 1.0_dp
    config%dust_density = 3000.0_dp
    call configure_single_source_launch_table(table)
    call initialize_random_seed(2468, 0)

    call fill_particle_from_launch_table(config, table, particle, particle_weight, 1)
    speed = sqrt(sum(particle%velocity * particle%velocity))

    call assert_close("analytic launch model speed", speed, 2.5_dp, 1.0e-12_dp)
    call assert_true("analytic launch model is outward", dot_product(particle%velocity, [0.0_dp, 0.0_dp, 1.0_dp]) > 0.0_dp)
    call assert_true("cosine power launch model is not normal fixed", abs(particle%velocity(3) - 2.5_dp) > 1.0e-8_dp)
    call assert_close("launch model particle weight", particle_weight, 1.0_dp)
  end subroutine test_fill_particle_samples_launch_model_direction

  subroutine test_fill_particle_samples_histogram_launch_model()
    type(t_DriftConfig) :: config
    type(t_LaunchTable) :: table
    type(t_DustParticle) :: particle
    real(dp) :: particle_weight
    real(dp) :: speed
    real(dp) :: cos_theta
    real(dp) :: theta

    config%dt = 1.0_dp
    config%dust_density = 3000.0_dp
    call configure_histogram_launch_table(table)
    call initialize_random_seed(1357, 0)

    call fill_particle_from_launch_table(config, table, particle, particle_weight, 1)
    speed = sqrt(sum(particle%velocity * particle%velocity))
    cos_theta = dot_product(particle%velocity / speed, [0.0_dp, 0.0_dp, 1.0_dp])
    theta = acos(max(-1.0_dp, min(1.0_dp, cos_theta)))

    call assert_true("histogram launch speed lower", speed >= 2.0_dp)
    call assert_true("histogram launch speed upper", speed <= 3.0_dp)
    call assert_true("histogram launch angle lower", theta >= 0.7_dp)
    call assert_true("histogram launch angle upper", theta <= 0.8_dp)
    call assert_close("histogram launch model particle weight", particle_weight, 1.0_dp)
  end subroutine test_fill_particle_samples_histogram_launch_model

  subroutine test_surface_equilibrium_sampled_radius()
    type(t_DriftConfig) :: config
    type(t_LaunchTable) :: table
    type(t_DustParticle) :: particle
    real(dp) :: weight, capacitance
    integer :: i

    config%dt = 1.0_dp
    config%dust_density = 3000.0_dp
    call configure_single_source_launch_table(table)
    table%representative_charge = 7.0_dp
    call fill_particle_from_launch_table(config, table, particle, weight, 1)
    call assert_close("legacy launch charge unchanged", particle%charge, 7.0_dp)
    allocate (table%representative_surface_potential(1, 1), table%radius_edges(2))
    table%representative_surface_potential = -3.0_dp
    table%radius_edges = [0.5e-6_dp, 2.0e-6_dp]
    do i = 1, 2
      table%radius_sampling = "uniform"
      if (i == 2) table%radius_sampling = "log_uniform"
      call fill_particle_from_launch_table(config, table, particle, weight, 1)
      call assert_true("sampled radius within bin", particle%radius >= 0.5e-6_dp .and. particle%radius <= 2.0e-6_dp)
      call assert_true("radius sampled rather than bin centre", particle%radius /= table%radius(1))
      capacitance = 4.0_dp * acos(-1.0_dp) * 8.8541878128e-12_dp * particle%radius
      call assert_close("charge uses actual radius", particle%charge / capacitance, -3.0_dp)
    end do
  end subroutine test_surface_equilibrium_sampled_radius

  subroutine configure_single_source_launch_table(table)
    type(t_LaunchTable), intent(out) :: table

    table%enabled = .true.
    table%count = 1
    table%nsize = 1
    table%nrep = 1
    table%nassign = 1
    table%total_rate = 1.0_dp
    allocate (table%source_position(1, 3), table%source_normal(1, 3), table%launch_height(1, 1), table%radius(1), &
      table%source_area(1), table%face_size_rate(1), table%face_size_cdf(1), table%representative_velocity(1, 1), &
      table%representative_charge(1, 1), table%assignment_cdf(1), table%source_face(1), table%size_bin(1), &
      table%representative_id(1), table%assignment_start(1), table%assignment_end(1), table%assignment_rep_slot(1))
    table%source_position = reshape([0.0_dp, 0.0_dp, 0.0_dp], [1, 3])
    table%source_normal = reshape([0.0_dp, 0.0_dp, 1.0_dp], [1, 3])
    table%launch_height = 0.0_dp
    table%radius = [1.0e-6_dp]
    table%source_area = [1.0_dp]
    table%face_size_rate = [1.0_dp]
    table%face_size_cdf = [1.0_dp]
    table%representative_velocity = reshape([99.0_dp], [1, 1])
    table%representative_charge = reshape([0.0_dp], [1, 1])
    table%assignment_cdf = [1.0_dp]
    table%source_face = [0]
    table%size_bin = [0]
    table%representative_id = [0]
    table%assignment_start = [1]
    table%assignment_end = [1]
    table%assignment_rep_slot = [1]

    table%launch_model_enabled = .true.
    table%nlaunch_model = 1
    allocate (table%launch_model_id(1), table%launch_speed_kind(1), table%launch_speed_param1(1), &
      table%launch_speed_param2(1), table%launch_speed_param3(1), table%launch_angle_kind(1), &
      table%launch_angle_param1(1), table%launch_angle_param2(1))
    table%launch_model_id = [1]
    table%launch_speed_kind = [LAUNCH_SPEED_CONSTANT]
    table%launch_speed_param1 = [2.5_dp]
    table%launch_speed_param2 = [0.0_dp]
    table%launch_speed_param3 = [2.5_dp]
    table%launch_angle_kind = [LAUNCH_ANGLE_COSINE_POWER]
    table%launch_angle_param1 = [1.0_dp]
    table%launch_angle_param2 = [0.0_dp]
  end subroutine configure_single_source_launch_table

  subroutine configure_histogram_launch_table(table)
    type(t_LaunchTable), intent(out) :: table

    call configure_single_source_launch_table(table)
    table%launch_speed_kind = [LAUNCH_SPEED_HISTOGRAM]
    table%launch_angle_kind = [LAUNCH_ANGLE_HISTOGRAM]
    allocate ( &
      table%launch_speed_histogram_start(1), table%launch_speed_histogram_count(1), &
      table%launch_speed_histogram_bin_edges(2), table%launch_speed_histogram_cdf(1), &
      table%launch_angle_histogram_start(1), table%launch_angle_histogram_count(1), &
      table%launch_angle_theta_edges(2), table%launch_angle_phi_edges(2), table%launch_angle_histogram_cdf(1) &
    )
    table%launch_speed_histogram_start = [0]
    table%launch_speed_histogram_count = [1]
    table%launch_speed_histogram_bin_edges = [2.0_dp, 3.0_dp]
    table%launch_speed_histogram_cdf = [1.0_dp]
    table%launch_angle_histogram_start = [0]
    table%launch_angle_histogram_count = [1]
    table%launch_angle_theta_edges = [0.7_dp, 0.8_dp]
    table%launch_angle_phi_edges = [0.0_dp, 0.1_dp]
    table%launch_angle_histogram_cdf = [1.0_dp]
  end subroutine configure_histogram_launch_table

end program test_release_models
