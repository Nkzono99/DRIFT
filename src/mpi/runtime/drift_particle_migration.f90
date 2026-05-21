module drift_particle_migration
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  implicit none
  private

  integer, parameter, public :: dust_particle_real_width = 13
  integer, parameter, public :: dust_particle_int_width = 4

  public :: append_migrated_particles
  public :: build_particle_send_plan
  public :: exchange_particle_payload_mpi
  public :: pack_particle_payload
  public :: unpack_particle_payload

contains

  subroutine build_particle_send_plan(particles, owners, world_size, real_payload, int_payload, send_counts, send_displs)
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: owners(:)
    integer, intent(in) :: world_size
    real(dp), allocatable, intent(out) :: real_payload(:, :)
    integer, allocatable, intent(out) :: int_payload(:, :)
    integer, allocatable, intent(out) :: send_counts(:)
    integer, allocatable, intent(out) :: send_displs(:)
    integer, allocatable :: cursor(:)
    integer :: iparticle
    integer :: owner
    integer :: slot
    integer :: total_count

    if (world_size <= 0) error stop "particle migration world_size must be positive"
    if (size(owners) /= size(particles)) error stop "particle migration owner count mismatch"

    allocate (send_counts(world_size), send_displs(world_size), cursor(world_size))
    send_counts = 0
    do iparticle = 1, size(particles)
      owner = owners(iparticle)
      if (owner < 0 .or. owner >= world_size) error stop "particle migration owner outside world size"
      send_counts(owner + 1) = send_counts(owner + 1) + 1
    end do
    send_displs(1) = 0
    do owner = 2, world_size
      send_displs(owner) = send_displs(owner - 1) + send_counts(owner - 1)
    end do

    total_count = size(particles)
    allocate (real_payload(dust_particle_real_width, total_count), int_payload(dust_particle_int_width, total_count))
    cursor = send_displs
    do iparticle = 1, size(particles)
      owner = owners(iparticle) + 1
      cursor(owner) = cursor(owner) + 1
      slot = cursor(owner)
      call pack_one_particle(particles(iparticle), real_payload(:, slot), int_payload(:, slot))
    end do
  end subroutine build_particle_send_plan

  subroutine pack_particle_payload(particles, real_payload, int_payload)
    type(t_DustParticle), intent(in) :: particles(:)
    real(dp), allocatable, intent(out) :: real_payload(:, :)
    integer, allocatable, intent(out) :: int_payload(:, :)
    integer :: iparticle

    allocate (real_payload(dust_particle_real_width, size(particles)), int_payload(dust_particle_int_width, size(particles)))
    do iparticle = 1, size(particles)
      call pack_one_particle(particles(iparticle), real_payload(:, iparticle), int_payload(:, iparticle))
    end do
  end subroutine pack_particle_payload

  subroutine unpack_particle_payload(real_payload, int_payload, particles)
    real(dp), intent(in) :: real_payload(:, :)
    integer, intent(in) :: int_payload(:, :)
    type(t_DustParticle), allocatable, intent(out) :: particles(:)
    integer :: iparticle

    call validate_payload_shape(real_payload, int_payload)
    allocate (particles(size(real_payload, 2)))
    do iparticle = 1, size(particles)
      call unpack_one_particle(real_payload(:, iparticle), int_payload(:, iparticle), particles(iparticle))
    end do
  end subroutine unpack_particle_payload

  subroutine append_migrated_particles(target, particle_count, incoming)
    type(t_DustParticle), intent(inout) :: target(:)
    integer, intent(inout) :: particle_count
    type(t_DustParticle), intent(in) :: incoming(:)
    integer :: iparticle

    if (particle_count < 0 .or. particle_count > size(target)) error stop "particle migration invalid target count"
    if (particle_count + size(incoming) > size(target)) error stop "particle migration target capacity exceeded"
    do iparticle = 1, size(incoming)
      particle_count = particle_count + 1
      target(particle_count) = incoming(iparticle)
    end do
  end subroutine append_migrated_particles

#ifdef DRIFT_ENABLE_MPI_RUNTIME
  subroutine exchange_particle_payload_mpi(real_send, int_send, send_counts, send_displs, real_recv, int_recv)
    use mpi
    real(dp), intent(in) :: real_send(:, :)
    integer, intent(in) :: int_send(:, :)
    integer, intent(in) :: send_counts(:)
    integer, intent(in) :: send_displs(:)
    real(dp), allocatable, intent(out) :: real_recv(:, :)
    integer, allocatable, intent(out) :: int_recv(:, :)
    integer, allocatable :: recv_counts(:)
    integer, allocatable :: recv_displs(:)
    integer, allocatable :: real_send_counts(:)
    integer, allocatable :: real_recv_counts(:)
    integer, allocatable :: real_send_displs(:)
    integer, allocatable :: real_recv_displs(:)
    integer, allocatable :: int_send_counts(:)
    integer, allocatable :: int_recv_counts(:)
    integer, allocatable :: int_send_displs(:)
    integer, allocatable :: int_recv_displs(:)
    real(dp), allocatable :: flat_real_send(:)
    real(dp), allocatable :: flat_real_recv(:)
    integer, allocatable :: flat_int_send(:)
    integer, allocatable :: flat_int_recv(:)
    integer :: ierr
    integer :: world_size
    integer :: total_send
    integer :: total_recv

    call validate_send_plan(real_send, int_send, send_counts, send_displs)
    call MPI_Comm_size(MPI_COMM_WORLD, world_size, ierr)
    call require_mpi_ok(ierr, "MPI_Comm_size(particle migration)")
    if (size(send_counts) /= world_size .or. size(send_displs) /= world_size) then
      error stop "particle migration send plan does not match MPI world size"
    end if

    allocate (recv_counts(world_size), recv_displs(world_size))
    call MPI_Alltoall(send_counts, 1, MPI_INTEGER, recv_counts, 1, MPI_INTEGER, MPI_COMM_WORLD, ierr)
    call require_mpi_ok(ierr, "MPI_Alltoall(particle migration counts)")
    call displacements_from_counts(recv_counts, recv_displs)
    total_send = size(real_send, 2)
    total_recv = sum(recv_counts)

    call scale_counts(send_counts, send_displs, dust_particle_real_width, real_send_counts, real_send_displs)
    call scale_counts(recv_counts, recv_displs, dust_particle_real_width, real_recv_counts, real_recv_displs)
    call scale_counts(send_counts, send_displs, dust_particle_int_width, int_send_counts, int_send_displs)
    call scale_counts(recv_counts, recv_displs, dust_particle_int_width, int_recv_counts, int_recv_displs)

    call flatten_real_payload(real_send, flat_real_send)
    call flatten_int_payload(int_send, flat_int_send)
    allocate (flat_real_recv(max(1, total_recv * dust_particle_real_width)))
    allocate (flat_int_recv(max(1, total_recv * dust_particle_int_width)))
    flat_real_recv = 0.0_dp
    flat_int_recv = 0

    call MPI_Alltoallv( &
      flat_real_send, real_send_counts, real_send_displs, MPI_DOUBLE_PRECISION, &
      flat_real_recv, real_recv_counts, real_recv_displs, MPI_DOUBLE_PRECISION, MPI_COMM_WORLD, ierr &
    )
    call require_mpi_ok(ierr, "MPI_Alltoallv(particle real payload)")
    call MPI_Alltoallv( &
      flat_int_send, int_send_counts, int_send_displs, MPI_INTEGER, &
      flat_int_recv, int_recv_counts, int_recv_displs, MPI_INTEGER, MPI_COMM_WORLD, ierr &
    )
    call require_mpi_ok(ierr, "MPI_Alltoallv(particle integer payload)")

    call unflatten_real_payload(flat_real_recv, total_recv, real_recv)
    call unflatten_int_payload(flat_int_recv, total_recv, int_recv)
  end subroutine exchange_particle_payload_mpi
#else
  subroutine exchange_particle_payload_mpi(real_send, int_send, send_counts, send_displs, real_recv, int_recv)
    real(dp), intent(in) :: real_send(:, :)
    integer, intent(in) :: int_send(:, :)
    integer, intent(in) :: send_counts(:)
    integer, intent(in) :: send_displs(:)
    real(dp), allocatable, intent(out) :: real_recv(:, :)
    integer, allocatable, intent(out) :: int_recv(:, :)

    error stop "DRIFT was built without MPI runtime support"
  end subroutine exchange_particle_payload_mpi
#endif

  subroutine pack_one_particle(particle, real_row, int_row)
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(out) :: real_row(:)
    integer, intent(out) :: int_row(:)

    if (size(real_row) /= dust_particle_real_width) error stop "particle real payload width mismatch"
    if (size(int_row) /= dust_particle_int_width) error stop "particle integer payload width mismatch"
    real_row(1:3) = particle%position
    real_row(4:6) = particle%velocity
    real_row(7) = particle%radius
    real_row(8) = particle%mass
    real_row(9) = particle%charge
    real_row(10) = particle%weight
    real_row(11) = particle%source_time
    real_row(12) = particle%flight_time
    real_row(13) = particle%flight_distance
    int_row(1) = particle%id
    int_row(2) = particle%source_face
    int_row(3) = particle%size_bin
    int_row(4) = particle%status
  end subroutine pack_one_particle

  subroutine unpack_one_particle(real_row, int_row, particle)
    real(dp), intent(in) :: real_row(:)
    integer, intent(in) :: int_row(:)
    type(t_DustParticle), intent(out) :: particle

    if (size(real_row) /= dust_particle_real_width) error stop "particle real payload width mismatch"
    if (size(int_row) /= dust_particle_int_width) error stop "particle integer payload width mismatch"
    particle%position = real_row(1:3)
    particle%velocity = real_row(4:6)
    particle%radius = real_row(7)
    particle%mass = real_row(8)
    particle%charge = real_row(9)
    particle%weight = real_row(10)
    particle%source_time = real_row(11)
    particle%flight_time = real_row(12)
    particle%flight_distance = real_row(13)
    particle%id = int_row(1)
    particle%source_face = int_row(2)
    particle%size_bin = int_row(3)
    particle%status = int_row(4)
  end subroutine unpack_one_particle

  subroutine validate_payload_shape(real_payload, int_payload)
    real(dp), intent(in) :: real_payload(:, :)
    integer, intent(in) :: int_payload(:, :)

    if (size(real_payload, 1) /= dust_particle_real_width) error stop "particle real payload width mismatch"
    if (size(int_payload, 1) /= dust_particle_int_width) error stop "particle integer payload width mismatch"
    if (size(real_payload, 2) /= size(int_payload, 2)) error stop "particle payload count mismatch"
  end subroutine validate_payload_shape

  subroutine validate_send_plan(real_payload, int_payload, send_counts, send_displs)
    real(dp), intent(in) :: real_payload(:, :)
    integer, intent(in) :: int_payload(:, :)
    integer, intent(in) :: send_counts(:)
    integer, intent(in) :: send_displs(:)
    integer :: irank

    call validate_payload_shape(real_payload, int_payload)
    if (size(send_counts) /= size(send_displs)) error stop "particle migration send plan size mismatch"
    if (any(send_counts < 0) .or. any(send_displs < 0)) error stop "particle migration send plan has negative entries"
    if (sum(send_counts) /= size(real_payload, 2)) error stop "particle migration send count mismatch"
    do irank = 1, size(send_counts)
      if (send_displs(irank) + send_counts(irank) > size(real_payload, 2)) then
        error stop "particle migration send displacement outside payload"
      end if
    end do
  end subroutine validate_send_plan

  subroutine displacements_from_counts(counts, displs)
    integer, intent(in) :: counts(:)
    integer, intent(out) :: displs(:)
    integer :: i

    if (size(displs) /= size(counts)) error stop "particle migration displacement size mismatch"
    if (size(counts) <= 0) return
    displs(1) = 0
    do i = 2, size(counts)
      displs(i) = displs(i - 1) + counts(i - 1)
    end do
  end subroutine displacements_from_counts

  subroutine scale_counts(counts, displs, width, scaled_counts, scaled_displs)
    integer, intent(in) :: counts(:)
    integer, intent(in) :: displs(:)
    integer, intent(in) :: width
    integer, allocatable, intent(out) :: scaled_counts(:)
    integer, allocatable, intent(out) :: scaled_displs(:)

    allocate (scaled_counts(size(counts)), scaled_displs(size(displs)))
    scaled_counts = counts * width
    scaled_displs = displs * width
  end subroutine scale_counts

  subroutine flatten_real_payload(payload, flat)
    real(dp), intent(in) :: payload(:, :)
    real(dp), allocatable, intent(out) :: flat(:)
    integer :: iparticle
    integer :: offset

    allocate (flat(max(1, size(payload, 1) * size(payload, 2))))
    flat = 0.0_dp
    do iparticle = 1, size(payload, 2)
      offset = (iparticle - 1) * size(payload, 1)
      flat(offset + 1:offset + size(payload, 1)) = payload(:, iparticle)
    end do
  end subroutine flatten_real_payload

  subroutine flatten_int_payload(payload, flat)
    integer, intent(in) :: payload(:, :)
    integer, allocatable, intent(out) :: flat(:)
    integer :: iparticle
    integer :: offset

    allocate (flat(max(1, size(payload, 1) * size(payload, 2))))
    flat = 0
    do iparticle = 1, size(payload, 2)
      offset = (iparticle - 1) * size(payload, 1)
      flat(offset + 1:offset + size(payload, 1)) = payload(:, iparticle)
    end do
  end subroutine flatten_int_payload

  subroutine unflatten_real_payload(flat, particle_count, payload)
    real(dp), intent(in) :: flat(:)
    integer, intent(in) :: particle_count
    real(dp), allocatable, intent(out) :: payload(:, :)
    integer :: iparticle
    integer :: offset

    allocate (payload(dust_particle_real_width, particle_count))
    do iparticle = 1, particle_count
      offset = (iparticle - 1) * dust_particle_real_width
      payload(:, iparticle) = flat(offset + 1:offset + dust_particle_real_width)
    end do
  end subroutine unflatten_real_payload

  subroutine unflatten_int_payload(flat, particle_count, payload)
    integer, intent(in) :: flat(:)
    integer, intent(in) :: particle_count
    integer, allocatable, intent(out) :: payload(:, :)
    integer :: iparticle
    integer :: offset

    allocate (payload(dust_particle_int_width, particle_count))
    do iparticle = 1, particle_count
      offset = (iparticle - 1) * dust_particle_int_width
      payload(:, iparticle) = flat(offset + 1:offset + dust_particle_int_width)
    end do
  end subroutine unflatten_int_payload

#ifdef DRIFT_ENABLE_MPI_RUNTIME
  subroutine require_mpi_ok(status, context)
    integer, intent(in) :: status
    character(len=*), intent(in) :: context

    if (status /= 0) then
      write (0, "(A,A)") "MPI error: ", trim(context)
      error stop "MPI operation failed"
    end if
  end subroutine require_mpi_ok
#endif
end module drift_particle_migration
