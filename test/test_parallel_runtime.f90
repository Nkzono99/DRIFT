program test_parallel_runtime
  use drift_config, only: t_DriftConfig
  use drift_kinds, only: dp
  use drift_parallel_runtime, only: configure_launch_table_spatial, effective_output_directory, resolve_parallel_runtime
  use drift_particle, only: t_DustParticle
  use drift_simulation_source, only: fill_particle_from_launch_table, inject_particles
  use drift_simulation_types, only: t_FieldGrid, t_LaunchTable
  use test_helpers, only: assert_close, assert_close_vec, assert_equal_int, assert_true
  implicit none

  call test_spatial_launch_table_filtering()
  call test_spatial_launch_table_empty_rank_keeps_table_configured()
  call test_empty_launch_table_does_not_emit_scalar_source()
  call test_release_particle_mass_uses_release_radius()
  call test_rank_local_output_directory()
  call test_serial_parallel_runtime_resolution()

  print *, "test_parallel_runtime: all tests passed."

contains

  subroutine test_spatial_launch_table_filtering()
    type(t_FieldGrid) :: field_grid
    type(t_LaunchTable) :: table
    integer :: nodes(3)

    call initialize_field_grid(field_grid)
    call initialize_launch_table(table)
    nodes = [2, 2, 1]
    table%source_position(1, :) = [0.25_dp, 0.25_dp, 0.25_dp]
    table%source_position(2, :) = [1.25_dp, 0.25_dp, 0.25_dp]
    table%source_position(3, :) = [0.25_dp, 1.25_dp, 0.25_dp]
    table%source_position(4, :) = [1.25_dp, 1.25_dp, 0.25_dp]

    call configure_launch_table_spatial(table, field_grid, rank=1, nodes=nodes)

    call assert_true("spatial table remains enabled", table%enabled)
    call assert_equal_int("spatial table keeps source faces", table%count, 4)
    call assert_close("spatial table local rate", table%total_rate, 2.0_dp)
    call assert_close("spatial table disabled first face", table%face_size_rate(1), 0.0_dp)
    call assert_close("spatial table selected face rate", table%face_size_rate(2), 2.0_dp)
  end subroutine test_spatial_launch_table_filtering

  subroutine test_spatial_launch_table_empty_rank_keeps_table_configured()
    type(t_FieldGrid) :: field_grid
    type(t_LaunchTable) :: table
    integer :: nodes(3)

    call initialize_field_grid(field_grid)
    call initialize_launch_table(table)
    nodes = [4, 1, 1]
    table%source_position(1, :) = [0.25_dp, 0.25_dp, 0.25_dp]
    table%source_position(2, :) = [1.25_dp, 0.25_dp, 0.25_dp]
    table%source_position(3, :) = [0.25_dp, 1.25_dp, 0.25_dp]
    table%source_position(4, :) = [1.25_dp, 1.25_dp, 0.25_dp]

    call configure_launch_table_spatial(table, field_grid, rank=3, nodes=nodes)

    call assert_true("empty spatial table remains configured", table%enabled)
    call assert_equal_int("empty spatial table keeps source faces", table%count, 4)
    call assert_close("empty spatial table local rate", table%total_rate, 0.0_dp)
  end subroutine test_spatial_launch_table_empty_rank_keeps_table_configured

  subroutine test_empty_launch_table_does_not_emit_scalar_source()
    type(t_DriftConfig) :: config
    type(t_LaunchTable) :: table
    type(t_DustParticle) :: particles(4)
    integer :: particle_count
    integer :: next_particle_id
    integer :: generated_count
    real(dp) :: particle_weight
    real(dp) :: generated_weight
    real(dp) :: generated_charge
    real(dp) :: generated_volume

    config%macro_particles_per_step = 2
    config%source_flux = 10.0_dp
    config%dt = 1.0_dp
    config%max_steps = 1
    table%enabled = .true.
    table%count = 0
    particle_count = 0
    next_particle_id = 1

    call inject_particles( &
      config, table, particles, particle_count, next_particle_id, step=1, generated_count=generated_count, &
      local_macro_particles_per_step=2, particle_weight=particle_weight, generated_weight=generated_weight, &
      generated_charge=generated_charge, generated_volume=generated_volume &
    )

    call assert_equal_int("empty launch table particle count", particle_count, 0)
    call assert_equal_int("empty launch table generated count", generated_count, 0)
  end subroutine test_empty_launch_table_does_not_emit_scalar_source

  subroutine test_release_particle_mass_uses_release_radius()
    type(t_DriftConfig) :: config
    type(t_LaunchTable) :: table
    type(t_DustParticle) :: particle
    real(dp) :: particle_weight
    real(dp) :: expected_mass

    call initialize_launch_table(table)
    config%dt = 1.0_dp
    config%dust_radius = 9.0e-6_dp
    config%dust_density = 3000.0_dp
    table%radius(1) = 2.0e-6_dp
    table%face_size_rate(1) = 1.0_dp
    table%face_size_cdf(1) = 1.0_dp
    table%total_rate = 1.0_dp

    call fill_particle_from_launch_table(config, table, particle, particle_weight, emit_count=1)
    expected_mass = config%dust_density * (4.0_dp / 3.0_dp) * acos(-1.0_dp) * table%radius(1)**3

    call assert_close("release particle mass uses release radius", particle%mass, expected_mass)
  end subroutine test_release_particle_mass_uses_release_radius

  subroutine test_rank_local_output_directory()
    character(len=128) :: output_directory

    call effective_output_directory("build/output", rank=3, world_size=8, rank_directory_enabled=.true., output_directory=output_directory)

    call assert_true("rank-local output directory", trim(output_directory) == "build/output/rank_000003")
  end subroutine test_rank_local_output_directory

  subroutine test_serial_parallel_runtime_resolution()
    type(t_DriftConfig) :: config
    integer :: rank
    integer :: world_size

    config%parallel_nodes = [1, 1, 1]
    call resolve_parallel_runtime(config, rank, world_size)
    call assert_equal_int("serial runtime rank", rank, 0)
    call assert_equal_int("serial runtime world size", world_size, 1)
  end subroutine test_serial_parallel_runtime_resolution

  subroutine initialize_field_grid(field_grid)
    type(t_FieldGrid), intent(inout) :: field_grid

    field_grid%enabled = .true.
    field_grid%shape = [2, 2, 1]
    field_grid%lower = [0.0_dp, 0.0_dp, 0.0_dp]
    field_grid%spacing = [1.0_dp, 1.0_dp, 1.0_dp]
  end subroutine initialize_field_grid

  subroutine initialize_launch_table(table)
    type(t_LaunchTable), intent(inout) :: table
    integer :: row

    table%enabled = .true.
    table%count = 4
    table%nsize = 1
    table%nrep = 1
    allocate ( &
      table%source_position(4, 3), table%source_normal(4, 3), table%launch_height(4, 1), table%radius(1), &
      table%source_area(4), table%source_face(4), table%size_bin(1), table%face_size_rate(4), table%face_size_cdf(4), &
      table%representative_velocity(1, 1), table%representative_charge(1, 1), table%representative_id(1), &
      table%assignment_start(4), table%assignment_end(4), table%assignment_rep_slot(0), table%assignment_cdf(0) &
    )
    table%source_position = 0.0_dp
    table%source_normal = 0.0_dp
    table%source_normal(:, 3) = 1.0_dp
    table%launch_height = 0.0_dp
    table%radius = 1.0e-6_dp
    table%representative_velocity = 0.0_dp
    table%representative_charge = 0.0_dp
    table%representative_id = [0]
    table%assignment_start = 0
    table%assignment_end = 0
    table%size_bin = [0]
    table%source_area = 1.0_dp
    do row = 1, table%count
      table%source_area(row) = real(row, dp)
      table%source_face(row) = 100 + row
      table%face_size_rate(row) = real(row, dp)
      table%total_rate = table%total_rate + table%face_size_rate(row)
      table%face_size_cdf(row) = table%total_rate
    end do
  end subroutine initialize_launch_table
end program test_parallel_runtime
