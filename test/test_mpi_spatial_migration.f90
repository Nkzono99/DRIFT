program test_mpi_spatial_migration
#ifdef DRIFT_ENABLE_MPI_RUNTIME
  use drift_kinds, only: dp
  use drift_mpi_runtime, only: finalize_mpi_runtime, start_mpi_runtime
  use drift_parallel_runtime, only: migrate_particles_spatial
  use drift_particle, only: t_DustParticle
  use drift_simulation_types, only: t_FieldGrid
  use mpi
  implicit none

  type(t_FieldGrid) :: field_grid
  type(t_DustParticle), allocatable :: particles(:)
  integer :: rank
  integer :: world_size
  integer :: ierr
  integer :: failures
  integer :: total_failures
  integer :: particle_count
  logical :: mpi_active

  rank = 0
  world_size = 1
  call start_mpi_runtime(.true., rank, world_size, mpi_active)
  if (.not. mpi_active) error stop "MPI runtime did not start"
  if (world_size /= 2) then
    if (rank == 0) print *, "test_mpi_spatial_migration: skipped; run with exactly 2 MPI ranks."
    call finalize_mpi_runtime()
    stop
  end if

  field_grid%enabled = .true.
  field_grid%shape = [2, 1, 1]
  field_grid%lower = [0.0_dp, 0.0_dp, 0.0_dp]
  field_grid%spacing = [1.0_dp, 1.0_dp, 1.0_dp]

  allocate (particles(4))
  particle_count = 1
  particles(1)%id = 10 + 10 * rank
  particles(1)%position = [1.25_dp - real(rank, dp), 0.0_dp, 0.0_dp]
  particles(1)%velocity = [real(rank + 1, dp), 0.0_dp, 0.0_dp]
  particles(1)%radius = 1.0e-6_dp
  particles(1)%mass = 2.0_dp
  particles(1)%charge = -3.0_dp
  particles(1)%weight = 4.0_dp
  particles(1)%source_face = rank
  particles(1)%size_bin = rank

  call migrate_particles_spatial(particles, particle_count, field_grid, rank, world_size, [2, 1, 1])

  failures = 0
  if (particle_count /= 1) failures = failures + 1
  if (particle_count >= 1) then
    if (rank == 0 .and. particles(1)%id /= 20) failures = failures + 1
    if (rank == 1 .and. particles(1)%id /= 10) failures = failures + 1
    if (rank == 0 .and. abs(particles(1)%position(1) - 0.25_dp) > 1.0e-12_dp) failures = failures + 1
    if (rank == 1 .and. abs(particles(1)%position(1) - 1.25_dp) > 1.0e-12_dp) failures = failures + 1
  end if

  call MPI_Allreduce(failures, total_failures, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
  if (ierr /= MPI_SUCCESS) error stop "MPI_Allreduce failed"
  if (rank == 0) then
    if (total_failures == 0) then
      print *, "test_mpi_spatial_migration: all tests passed."
    else
      write (0, "(A,I0)") "test_mpi_spatial_migration failures=", total_failures
    end if
  end if
  call finalize_mpi_runtime()
  if (total_failures /= 0) error stop "test_mpi_spatial_migration failed"
#else
  implicit none

  print *, "test_mpi_spatial_migration: skipped; DRIFT_ENABLE_MPI_RUNTIME is disabled."
#endif
end program test_mpi_spatial_migration
