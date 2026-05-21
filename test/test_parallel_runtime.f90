program test_parallel_runtime
  use drift_kinds, only: dp
  use drift_parallel_runtime, only: configure_launch_table_spatial, effective_output_directory, migrate_particles_spatial, &
                                    particle_owner_rank_spatial, partition_particles_spatial
  use drift_particle, only: t_DustParticle
  use drift_simulation_types, only: t_FieldGrid, t_LaunchTable
  use test_helpers, only: assert_close_vec, assert_equal_int, assert_true
  implicit none

  call test_spatial_launch_table_compaction()
  call test_spatial_launch_table_empty_rank_disables_table()
  call test_particle_owner_rank_spatial()
  call test_particle_owner_rank_uses_geometry_only()
  call test_partition_particles_spatial()
  call test_migrate_particles_spatial_single_rank_noop()
  call test_rank_local_output_directory()

  print *, "test_parallel_runtime: all tests passed."

contains

  subroutine test_spatial_launch_table_compaction()
    type(t_FieldGrid) :: field_grid
    type(t_LaunchTable) :: table

    call initialize_field_grid(field_grid)
    call initialize_launch_table(table)
    table%position(:, 1) = [0.25_dp, 0.25_dp, 0.25_dp]
    table%position(:, 2) = [1.25_dp, 0.25_dp, 0.25_dp]
    table%position(:, 3) = [0.25_dp, 1.25_dp, 0.25_dp]
    table%position(:, 4) = [1.25_dp, 1.25_dp, 0.25_dp]

    call configure_launch_table_spatial(table, field_grid, rank=1, nodes=[2, 2, 1])

    call assert_true("spatial table remains enabled", table%enabled)
    call assert_equal_int("spatial table count", table%count, 1)
    call assert_equal_int("spatial table cursor", table%cursor, 1)
    call assert_equal_int("spatial table stride", table%stride, 1)
    call assert_close_vec("spatial selected position", table%position(:, 1), [1.25_dp, 0.25_dp, 0.25_dp])
    call assert_equal_int("spatial selected face", table%source_face(1), 102)
    call assert_equal_int("spatial selected size", table%size_bin(1), 1)
  end subroutine test_spatial_launch_table_compaction

  subroutine test_spatial_launch_table_empty_rank_disables_table()
    type(t_FieldGrid) :: field_grid
    type(t_LaunchTable) :: table

    call initialize_field_grid(field_grid)
    call initialize_launch_table(table)
    table%position(:, 1) = [0.25_dp, 0.25_dp, 0.25_dp]
    table%position(:, 2) = [1.25_dp, 0.25_dp, 0.25_dp]
    table%position(:, 3) = [0.25_dp, 1.25_dp, 0.25_dp]
    table%position(:, 4) = [1.25_dp, 1.25_dp, 0.25_dp]

    call configure_launch_table_spatial(table, field_grid, rank=3, nodes=[4, 1, 1])

    call assert_true("empty spatial table disabled", .not. table%enabled)
    call assert_equal_int("empty spatial table count", table%count, 0)
  end subroutine test_spatial_launch_table_empty_rank_disables_table

  subroutine test_particle_owner_rank_spatial()
    type(t_FieldGrid) :: field_grid
    type(t_DustParticle) :: particle

    call initialize_field_grid(field_grid)
    particle%position = [1.25_dp, 1.25_dp, 0.25_dp]

    call assert_equal_int("particle spatial owner", particle_owner_rank_spatial(particle, field_grid, [2, 2, 1]), 3)
  end subroutine test_particle_owner_rank_spatial

  subroutine test_particle_owner_rank_uses_geometry_only()
    type(t_FieldGrid) :: field_grid
    type(t_DustParticle) :: particle

    field_grid%enabled = .true.
    field_grid%shape = [4, 2, 1]
    field_grid%lower = [0.0_dp, 0.0_dp, 0.0_dp]
    field_grid%spacing = [1.0_dp, 1.0_dp, 1.0_dp]
    particle%position = [2.25_dp, 0.25_dp, 0.0_dp]

    call assert_true("owner geometry has no Ex allocation", .not. allocated(field_grid%electric_x))
    call assert_equal_int("geometry-only spatial owner", particle_owner_rank_spatial(particle, field_grid, [2, 1, 1]), 1)
  end subroutine test_particle_owner_rank_uses_geometry_only

  subroutine test_partition_particles_spatial()
    type(t_FieldGrid) :: field_grid
    type(t_DustParticle), allocatable :: particles(:)
    type(t_DustParticle), allocatable :: outbound(:)
    integer, allocatable :: outbound_owner(:)
    integer :: particle_count

    call initialize_field_grid(field_grid)
    allocate (particles(4))
    particle_count = 4
    particles(1)%id = 11
    particles(1)%position = [0.25_dp, 0.25_dp, 0.25_dp]
    particles(2)%id = 22
    particles(2)%position = [1.25_dp, 0.25_dp, 0.25_dp]
    particles(3)%id = 33
    particles(3)%position = [0.25_dp, 1.25_dp, 0.25_dp]
    particles(4)%id = 44
    particles(4)%position = [1.25_dp, 1.25_dp, 0.25_dp]
    particles(4)%status = 2

    call partition_particles_spatial(particles, particle_count, field_grid, rank=0, nodes=[2, 2, 1], &
      outbound=outbound, outbound_owner=outbound_owner)

    call assert_equal_int("spatial partition local count", particle_count, 2)
    call assert_equal_int("spatial partition first local id", particles(1)%id, 11)
    call assert_equal_int("spatial partition inactive retained", particles(2)%id, 44)
    call assert_equal_int("spatial partition outbound count", size(outbound), 2)
    call assert_equal_int("spatial partition first outbound id", outbound(1)%id, 22)
    call assert_equal_int("spatial partition first outbound owner", outbound_owner(1), 1)
    call assert_equal_int("spatial partition second outbound id", outbound(2)%id, 33)
    call assert_equal_int("spatial partition second outbound owner", outbound_owner(2), 2)
  end subroutine test_partition_particles_spatial

  subroutine test_migrate_particles_spatial_single_rank_noop()
    type(t_FieldGrid) :: field_grid
    type(t_DustParticle), allocatable :: particles(:)
    integer :: particle_count

    call initialize_field_grid(field_grid)
    allocate (particles(2))
    particle_count = 2
    particles(1)%id = 11
    particles(1)%position = [0.25_dp, 0.25_dp, 0.25_dp]
    particles(2)%id = 22
    particles(2)%position = [1.25_dp, 0.25_dp, 0.25_dp]

    call migrate_particles_spatial(particles, particle_count, field_grid, rank=0, world_size=1, nodes=[1, 1, 1])

    call assert_equal_int("single rank migrate count", particle_count, 2)
    call assert_equal_int("single rank migrate first id", particles(1)%id, 11)
    call assert_equal_int("single rank migrate second id", particles(2)%id, 22)
  end subroutine test_migrate_particles_spatial_single_rank_noop

  subroutine test_rank_local_output_directory()
    character(len=128) :: output_directory

    call effective_output_directory("build/output", rank=3, world_size=8, rank_directory_enabled=.true., output_directory=output_directory)

    call assert_true("rank-local output directory", trim(output_directory) == "build/output/rank_000003")
  end subroutine test_rank_local_output_directory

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
    table%cursor = 3
    table%stride = 2
    allocate ( &
      table%position(3, 4), table%velocity(3, 4), table%radius(4), table%mass(4), &
      table%charge(4), table%weight_rate(4), table%source_face(4), table%size_bin(4) &
    )
    table%position = 0.0_dp
    table%velocity = 0.0_dp
    table%radius = 1.0e-6_dp
    table%mass = 1.0_dp
    table%charge = 0.0_dp
    table%weight_rate = 1.0_dp
    do row = 1, table%count
      table%source_face(row) = 100 + row
      table%size_bin(row) = row - 1
    end do
  end subroutine initialize_launch_table
end program test_parallel_runtime
