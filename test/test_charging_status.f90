program test_charging_status
  use drift_charging_transient, only: record_equilibrium_status, reset_charging_diagnostics, write_charging_diagnostics
  use drift_kinds, only: dp
  use drift_simulation_fields, only: charging_status_at
  use drift_simulation_types, only: t_ChargingTable
  use test_helpers, only: assert_true
  implicit none
  type(t_ChargingTable) :: table
  character(len=256) :: line
  character(len=*), parameter :: path = "build/test_charging_status_diagnostics.txt"
  logical :: found_total, found_split
  integer :: unit, ios

  ! Two nodes along x: node 1 has a root, node 2 has J < 0 on the whole psi grid.
  table%enabled = .true.
  table%shape = [2, 1, 1]
  table%nsize = 1
  table%lower = 0.0_dp
  table%spacing = 1.0_dp
  call assert_true("status absent -> 0", charging_status_at(table, [0.5_dp, 0.0_dp, 0.0_dp]) == 0.0_dp)
  allocate (table%equilibrium_status(2))
  table%equilibrium_status = [0.0_dp, 3.0_dp]
  call assert_true("weightless neighbour ignored", charging_status_at(table, [0.0_dp, 0.0_dp, 0.0_dp]) == 0.0_dp)
  call assert_true("stencil maximum", charging_status_at(table, [0.5_dp, 0.0_dp, 0.0_dp]) == 3.0_dp)
  call assert_true("node itself", charging_status_at(table, [1.0_dp, 0.0_dp, 0.0_dp]) == 3.0_dp)

  call reset_charging_diagnostics()
  call record_equilibrium_status(0.0_dp)
  call record_equilibrium_status(3.0_dp)
  call record_equilibrium_status(4.0_dp)
  call record_equilibrium_status(7.0_dp)
  open (newunit=unit, file=path, status="replace", action="write")
  call write_charging_diagnostics(unit)
  close (unit)
  found_total = .false.
  found_split = .false.
  open (newunit=unit, file=path, status="old", action="read")
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (trim(line) == "charging_no_equilibrium_lookups=3") found_total = .true.
    if (trim(line) == "charging_no_equilibrium_by_status=0,0,1,1,1") found_split = .true.
  end do
  close (unit)
  call assert_true("no-equilibrium total", found_total)
  call assert_true("no-equilibrium by status", found_split)
  call reset_charging_diagnostics()

  print *, "test_charging_status: all tests passed."
end program test_charging_status
