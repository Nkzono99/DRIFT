program test_ohhelp_runtime
  use drift_ohhelp_runtime, only: clear_ohhelp_runtime_state, configure_ohhelp_runtime_state, &
    OHHELP_FIELD_CHARGING, OHHELP_FIELD_COUNT, OHHELP_FIELD_ELECTRIC, t_OhhelpRuntimeState, &
    update_ohhelp_particle_counts
  use test_helpers, only: assert_equal_int, assert_true
  implicit none

  type(t_OhhelpRuntimeState) :: state

  call test_runtime_descriptor()
  call test_particle_counts()
  call clear_ohhelp_runtime_state(state)

  print *, "test_ohhelp_runtime: all tests passed."

contains

  subroutine test_runtime_descriptor()
    integer :: global_shape(3)
    integer :: nodes(3)
    logical :: periodic_axes(3)

    global_shape = [10, 6, 4]
    nodes = [2, 3, 1]
    periodic_axes = [.true., .false., .true.]
    call configure_ohhelp_runtime_state( &
      state, global_shape=global_shape, nodes=nodes, periodic_axes=periodic_axes, &
      max_particles=8, nspec=3, maxfrac=12 &
    )

    call assert_true("OhHelp runtime configured", state%configured)
    call assert_equal_int("OhHelp nspec", state%nspec, 3)
    call assert_equal_int("OhHelp maxfrac", state%maxfrac, 12)
    call assert_equal_int("OhHelp maxlocalp", state%maxlocalp, 8)
    call assert_equal_int("OhHelp pcoord x", state%pcoord(1), 2)
    call assert_equal_int("OhHelp pcoord y", state%pcoord(2), 3)
    call assert_equal_int("OhHelp scoord upper x", state%scoord(2, 1), 10)
    call assert_equal_int("OhHelp periodic x lower", state%bcond(1, 1), 1)
    call assert_equal_int("OhHelp open y lower", state%bcond(1, 2), 2)
    call assert_equal_int("OhHelp periodic z upper", state%bcond(2, 3), 1)
    call assert_equal_int("OhHelp boundary kind count", state%nbound, 2)
    call assert_equal_int("OhHelp passive boundary sentinel", state%bounds(1, 1, 1), 1)
    call assert_equal_int("OhHelp auto-neighbor sentinel", state%nbor(1, 1, 1), -1)
    call assert_equal_int("OhHelp pbuf size", size(state%pbuf), 8)
    call assert_equal_int("OhHelp histogram nodes", size(state%nphgram, 1), 6)
    call assert_equal_int("OhHelp histogram species", size(state%nphgram, 2), 3)
    call assert_equal_int("OhHelp histogram regions", size(state%nphgram, 3), 2)
    call assert_equal_int("OhHelp field count", size(state%fsizes, 3), OHHELP_FIELD_COUNT)
    call assert_equal_int("OhHelp electric ftype element size", state%ftypes(1, OHHELP_FIELD_ELECTRIC), 3)
    call assert_equal_int("OhHelp electric ftype bcast lower", state%ftypes(4, OHHELP_FIELD_ELECTRIC), -1)
    call assert_equal_int("OhHelp charging ftype element size", state%ftypes(1, OHHELP_FIELD_CHARGING), 6)
    call assert_equal_int("OhHelp no border comm-field sentinel", state%cfields(1), -1)
    call assert_equal_int("OhHelp active sdom sentinel lower", state%sdoms(1, 1, 1), 1)
    call assert_equal_int("OhHelp active sdom sentinel upper", state%sdoms(2, 1, 1), 0)

    call configure_ohhelp_runtime_state( &
      state, global_shape=global_shape, nodes=nodes, periodic_axes=periodic_axes, &
      max_particles=8, nspec=3, maxfrac=12, global_particle_limit=101_8, min_particle_margin=5 &
    )
    call assert_equal_int("OhHelp global capacity uses node count before init", state%maxlocalp, 22)
  end subroutine test_runtime_descriptor

  subroutine test_particle_counts()
    state%pbase = [0, 3, 5]
    state%pbuf(1)%nid = 0
    state%pbuf(1)%spec = 1
    state%pbuf(2)%nid = 2
    state%pbuf(2)%spec = 2
    state%pbuf(3)%nid = 5
    state%pbuf(3)%spec = 4
    state%pbuf(4)%nid = 1
    state%pbuf(4)%spec = 2
    state%pbuf(5)%nid = 1
    state%pbuf(5)%spec = 2

    call update_ohhelp_particle_counts(state)

    call assert_equal_int("OhHelp primary spec1 count", state%totalp(1, 1), 1)
    call assert_equal_int("OhHelp primary spec2 count", state%totalp(2, 1), 1)
    call assert_equal_int("OhHelp primary clipped spec3 count", state%totalp(3, 1), 1)
    call assert_equal_int("OhHelp secondary spec2 count", state%totalp(2, 2), 2)
    call assert_equal_int("OhHelp primary node0 spec1 histogram", state%nphgram(1, 1, 1), 1)
    call assert_equal_int("OhHelp primary node5 clipped spec3 histogram", state%nphgram(6, 3, 1), 1)
    call assert_equal_int("OhHelp secondary node1 spec2 histogram", state%nphgram(2, 2, 2), 2)
  end subroutine test_particle_counts
end program test_ohhelp_runtime
