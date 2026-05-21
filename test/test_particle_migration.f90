program test_particle_migration
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_particle_migration, only: append_migrated_particles, build_particle_send_plan, &
                                     pack_particle_payload, unpack_particle_payload
  use test_helpers, only: assert_close, assert_close_vec, assert_equal_int
  implicit none

  call test_payload_roundtrip()
  call test_send_plan_groups_by_owner()
  call test_append_migrated_particles()

  print *, "test_particle_migration: all tests passed."

contains

  subroutine test_payload_roundtrip()
    type(t_DustParticle), allocatable :: particles(:)
    type(t_DustParticle), allocatable :: restored(:)
    real(dp), allocatable :: real_payload(:, :)
    integer, allocatable :: int_payload(:, :)

    call make_particles(particles)
    call pack_particle_payload(particles, real_payload, int_payload)
    call unpack_particle_payload(real_payload, int_payload, restored)

    call assert_equal_int("roundtrip count", size(restored), 3)
    call assert_particle_equal("roundtrip particle 2", restored(2), particles(2))
  end subroutine test_payload_roundtrip

  subroutine test_send_plan_groups_by_owner()
    type(t_DustParticle), allocatable :: particles(:)
    type(t_DustParticle), allocatable :: grouped(:)
    real(dp), allocatable :: real_payload(:, :)
    integer, allocatable :: int_payload(:, :)
    integer, allocatable :: send_counts(:)
    integer, allocatable :: send_displs(:)
    integer :: owners(3)

    call make_particles(particles)
    owners = [2, 0, 2]

    call build_particle_send_plan(particles, owners, 3, real_payload, int_payload, send_counts, send_displs)
    call unpack_particle_payload(real_payload, int_payload, grouped)

    call assert_equal_int("rank 0 send count", send_counts(1), 1)
    call assert_equal_int("rank 1 send count", send_counts(2), 0)
    call assert_equal_int("rank 2 send count", send_counts(3), 2)
    call assert_equal_int("rank 0 send displacement", send_displs(1), 0)
    call assert_equal_int("rank 1 send displacement", send_displs(2), 1)
    call assert_equal_int("rank 2 send displacement", send_displs(3), 1)
    call assert_equal_int("grouped first is owner 0", grouped(1)%id, particles(2)%id)
    call assert_equal_int("grouped second is owner 2", grouped(2)%id, particles(1)%id)
    call assert_equal_int("grouped third is owner 2", grouped(3)%id, particles(3)%id)
  end subroutine test_send_plan_groups_by_owner

  subroutine test_append_migrated_particles()
    type(t_DustParticle) :: target(5)
    type(t_DustParticle), allocatable :: incoming(:)
    integer :: particle_count

    allocate (incoming(2))
    incoming(1)%id = 21
    incoming(2)%id = 22
    particle_count = 1
    target(1)%id = 10

    call append_migrated_particles(target, particle_count, incoming)

    call assert_equal_int("append count", particle_count, 3)
    call assert_equal_int("append keeps existing", target(1)%id, 10)
    call assert_equal_int("append first incoming", target(2)%id, 21)
    call assert_equal_int("append second incoming", target(3)%id, 22)
  end subroutine test_append_migrated_particles

  subroutine make_particles(particles)
    type(t_DustParticle), allocatable, intent(out) :: particles(:)
    integer :: iparticle

    allocate (particles(3))
    do iparticle = 1, size(particles)
      particles(iparticle)%id = 100 + iparticle
      particles(iparticle)%position = real([iparticle, iparticle + 1, iparticle + 2], dp)
      particles(iparticle)%velocity = -real([iparticle, iparticle + 1, iparticle + 2], dp)
      particles(iparticle)%radius = 1.0e-6_dp * real(iparticle, dp)
      particles(iparticle)%mass = 2.0_dp * real(iparticle, dp)
      particles(iparticle)%charge = -3.0_dp * real(iparticle, dp)
      particles(iparticle)%weight = 4.0_dp * real(iparticle, dp)
      particles(iparticle)%source_time = 5.0_dp * real(iparticle, dp)
      particles(iparticle)%flight_time = 6.0_dp * real(iparticle, dp)
      particles(iparticle)%flight_distance = 7.0_dp * real(iparticle, dp)
      particles(iparticle)%source_face = 200 + iparticle
      particles(iparticle)%size_bin = iparticle - 1
      particles(iparticle)%status = mod(iparticle, 3)
    end do
  end subroutine make_particles

  subroutine assert_particle_equal(label, actual, expected)
    character(len=*), intent(in) :: label
    type(t_DustParticle), intent(in) :: actual
    type(t_DustParticle), intent(in) :: expected

    call assert_equal_int(trim(label)//" id", actual%id, expected%id)
    call assert_close_vec(trim(label)//" position", actual%position, expected%position)
    call assert_close_vec(trim(label)//" velocity", actual%velocity, expected%velocity)
    call assert_close(trim(label)//" radius", actual%radius, expected%radius)
    call assert_close(trim(label)//" mass", actual%mass, expected%mass)
    call assert_close(trim(label)//" charge", actual%charge, expected%charge)
    call assert_close(trim(label)//" weight", actual%weight, expected%weight)
    call assert_close(trim(label)//" source time", actual%source_time, expected%source_time)
    call assert_close(trim(label)//" flight time", actual%flight_time, expected%flight_time)
    call assert_close(trim(label)//" flight distance", actual%flight_distance, expected%flight_distance)
    call assert_equal_int(trim(label)//" source face", actual%source_face, expected%source_face)
    call assert_equal_int(trim(label)//" size bin", actual%size_bin, expected%size_bin)
    call assert_equal_int(trim(label)//" status", actual%status, expected%status)
  end subroutine assert_particle_equal
end program test_particle_migration
