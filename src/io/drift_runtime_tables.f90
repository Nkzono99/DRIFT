module drift_runtime_tables
  use drift_kinds, only: dp
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_LaunchTable, t_SurfaceMesh
  implicit none
  private
  public :: read_launch_table, read_field_grid, read_charging_table, read_surface_mesh

contains

  subroutine read_launch_table(path, table)
    character(len=*), intent(in) :: path
    type(t_LaunchTable), intent(inout) :: table
    integer :: unit
    integer :: ios
    integer :: nrow
    integer :: irow
    character(len=1024) :: line

    table%enabled = .false.
    table%count = 0
    table%cursor = 1
    if (len_trim(path) == 0) return

    open (newunit=unit, file=trim(path), status="old", action="read", iostat=ios)
    if (ios /= 0) error stop "failed to open source.launch_table"

    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) error stop "source.launch_table is empty"
    nrow = 0
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (is_launch_data_line(line)) nrow = nrow + 1
    end do
    if (nrow <= 0) error stop "source.launch_table has no data rows"

    allocate ( &
      table%position(3, nrow), table%velocity(3, nrow), table%radius(nrow), table%mass(nrow), &
      table%charge(nrow), table%weight_rate(nrow), table%source_face(nrow), table%size_bin(nrow) &
    )

    rewind (unit)
    read (unit, "(A)", iostat=ios) line
    irow = 0
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (.not. is_launch_data_line(line)) cycle
      irow = irow + 1
      call parse_launch_table_row(line, table, irow)
    end do
    close (unit)

    table%enabled = .true.
    table%count = nrow
  end subroutine read_launch_table

  logical function is_launch_data_line(line) result(is_data)
    character(len=*), intent(in) :: line
    character(len=1024) :: text

    text = adjustl(line)
    is_data = len_trim(text) > 0 .and. text(1:1) /= "#"
  end function is_launch_data_line

  subroutine parse_launch_table_row(line, table, irow)
    character(len=*), intent(in) :: line
    type(t_LaunchTable), intent(inout) :: table
    integer, intent(in) :: irow
    integer :: ios

    read (line, *, iostat=ios) &
      table%position(1, irow), table%position(2, irow), table%position(3, irow), &
      table%velocity(1, irow), table%velocity(2, irow), table%velocity(3, irow), &
      table%radius(irow), table%mass(irow), table%charge(irow), table%weight_rate(irow), &
      table%source_face(irow), table%size_bin(irow)
    if (ios /= 0) error stop "failed to parse source.launch_table row"
  end subroutine parse_launch_table_row

  subroutine read_field_grid(path, field_grid)
    character(len=*), intent(in) :: path
    type(t_FieldGrid), intent(inout) :: field_grid
    integer :: unit
    integer :: ios
    integer :: index3(3)
    integer :: cell
    real(dp) :: position(3)
    real(dp) :: electric(3)
    character(len=1024) :: line

    field_grid%enabled = .false.
    field_grid%shape = [0, 0, 0]
    field_grid%lower = huge(1.0_dp)
    field_grid%spacing = 0.0_dp
    if (len_trim(path) == 0) return

    open (newunit=unit, file=trim(path), status="old", action="read", iostat=ios)
    if (ios /= 0) error stop "failed to open fields.field_table"
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) error stop "fields.field_table is empty"
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (.not. is_launch_data_line(line)) cycle
      call parse_field_table_row(line, index3, position, electric)
      field_grid%shape = max(field_grid%shape, index3)
      field_grid%lower = min(field_grid%lower, position)
    end do
    if (any(field_grid%shape <= 0)) error stop "fields.field_table has incomplete grid indices"

    allocate ( &
      field_grid%electric_x(product(field_grid%shape)), &
      field_grid%electric_y(product(field_grid%shape)), &
      field_grid%electric_z(product(field_grid%shape)) &
    )
    field_grid%electric_x = 0.0_dp
    field_grid%electric_y = 0.0_dp
    field_grid%electric_z = 0.0_dp

    rewind (unit)
    read (unit, "(A)", iostat=ios) line
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (.not. is_launch_data_line(line)) cycle
      call parse_field_table_row(line, index3, position, electric)
      call update_field_spacing(field_grid, index3, position)
      cell = index3(1) + (index3(2) - 1) * field_grid%shape(1) + &
        (index3(3) - 1) * field_grid%shape(1) * field_grid%shape(2)
      field_grid%electric_x(cell) = electric(1)
      field_grid%electric_y(cell) = electric(2)
      field_grid%electric_z(cell) = electric(3)
    end do
    close (unit)
    where (field_grid%spacing <= 0.0_dp) field_grid%spacing = 1.0_dp
    field_grid%enabled = .true.
  end subroutine read_field_grid

  subroutine parse_field_table_row(line, index3, position, electric)
    character(len=*), intent(in) :: line
    integer, intent(out) :: index3(3)
    real(dp), intent(out) :: position(3)
    real(dp), intent(out) :: electric(3)
    integer :: ios

    read (line, *, iostat=ios) &
      index3(1), index3(2), index3(3), &
      position(1), position(2), position(3), &
      electric(1), electric(2), electric(3)
    if (ios /= 0) error stop "failed to parse fields.field_table row"
    index3 = index3 + 1
  end subroutine parse_field_table_row

  subroutine update_field_spacing(field_grid, index3, position)
    type(t_FieldGrid), intent(inout) :: field_grid
    integer, intent(in) :: index3(3)
    real(dp), intent(in) :: position(3)
    integer :: axis

    do axis = 1, 3
      if (index3(axis) == 2 .and. field_grid%spacing(axis) <= 0.0_dp) then
        field_grid%spacing(axis) = position(axis) - field_grid%lower(axis)
      end if
    end do
  end subroutine update_field_spacing

  subroutine read_charging_table(path, table)
    character(len=*), intent(in) :: path
    type(t_ChargingTable), intent(inout) :: table
    integer :: unit
    integer :: ios
    integer :: node
    integer :: index3(3)
    integer :: size_index
    integer :: cell
    integer :: slot
    real(dp) :: position(3)
    real(dp) :: radius
    real(dp) :: q_eq
    real(dp) :: psi_eq
    real(dp) :: tau_q
    character(len=1024) :: line

    table%enabled = .false.
    table%shape = [0, 0, 0]
    table%nsize = 0
    table%lower = huge(1.0_dp)
    table%spacing = 0.0_dp
    if (len_trim(path) == 0) return

    open (newunit=unit, file=trim(path), status="old", action="read", iostat=ios)
    if (ios /= 0) error stop "failed to open charging.charging_table"
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) error stop "charging.charging_table is empty"
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (.not. is_launch_data_line(line)) cycle
      call parse_charging_table_row(line, node, index3, position, size_index, radius, q_eq, psi_eq, tau_q)
      table%shape = max(table%shape, index3)
      table%nsize = max(table%nsize, size_index)
      table%lower = min(table%lower, position)
    end do
    if (any(table%shape <= 0) .or. table%nsize <= 0) error stop "charging.charging_table has no data rows"

    allocate ( &
      table%q_eq(product(table%shape) * table%nsize), &
      table%psi_eq(product(table%shape) * table%nsize), &
      table%tau_q(product(table%shape) * table%nsize) &
    )
    table%q_eq = 0.0_dp
    table%psi_eq = 0.0_dp
    table%tau_q = 0.0_dp

    rewind (unit)
    read (unit, "(A)", iostat=ios) line
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (.not. is_launch_data_line(line)) cycle
      call parse_charging_table_row(line, node, index3, position, size_index, radius, q_eq, psi_eq, tau_q)
      call update_charging_spacing(table, index3, position)
      cell = index3(1) + (index3(2) - 1) * table%shape(1) + &
        (index3(3) - 1) * table%shape(1) * table%shape(2)
      slot = cell + (size_index - 1) * product(table%shape)
      table%q_eq(slot) = q_eq
      table%psi_eq(slot) = psi_eq
      table%tau_q(slot) = tau_q
    end do
    close (unit)
    where (table%spacing <= 0.0_dp) table%spacing = 1.0_dp
    table%enabled = .true.
  end subroutine read_charging_table

  subroutine parse_charging_table_row(line, node, index3, position, size_index, radius, q_eq, psi_eq, tau_q)
    character(len=*), intent(in) :: line
    integer, intent(out) :: node
    integer, intent(out) :: index3(3)
    real(dp), intent(out) :: position(3)
    integer, intent(out) :: size_index
    real(dp), intent(out) :: radius
    real(dp), intent(out) :: q_eq
    real(dp), intent(out) :: psi_eq
    real(dp), intent(out) :: tau_q
    integer :: ios

    read (line, *, iostat=ios) &
      node, index3(1), index3(2), index3(3), position(1), position(2), position(3), &
      size_index, radius, q_eq, psi_eq, tau_q
    if (ios /= 0) error stop "failed to parse charging.charging_table row"
    index3 = index3 + 1
    size_index = size_index + 1
  end subroutine parse_charging_table_row

  subroutine update_charging_spacing(table, index3, position)
    type(t_ChargingTable), intent(inout) :: table
    integer, intent(in) :: index3(3)
    real(dp), intent(in) :: position(3)
    integer :: axis

    do axis = 1, 3
      if (index3(axis) == 2 .and. table%spacing(axis) <= 0.0_dp) then
        table%spacing(axis) = position(axis) - table%lower(axis)
      end if
    end do
  end subroutine update_charging_spacing

  subroutine read_surface_mesh(path, surface, nsize)
    character(len=*), intent(in) :: path
    type(t_SurfaceMesh), intent(inout) :: surface
    integer, intent(in) :: nsize
    integer :: unit
    integer :: ios
    integer :: nrow
    integer :: irow
    character(len=1024) :: line

    surface%enabled = .false.
    surface%nfaces = 0
    surface%nsize = max(1, nsize)
    if (len_trim(path) == 0) return

    open (newunit=unit, file=trim(path), status="old", action="read", iostat=ios)
    if (ios /= 0) error stop "failed to open collision.surface_table"
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) error stop "collision.surface_table is empty"
    nrow = 0
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (is_launch_data_line(line)) nrow = nrow + 1
    end do
    if (nrow <= 0) error stop "collision.surface_table has no data rows"

    allocate ( &
      surface%face_id(nrow), surface%triangle(3, 3, nrow), surface%face_area(nrow), &
      surface%face_normal(3, nrow), surface%surface_charge_density(nrow), &
      surface%illumination_flag(nrow), surface%solar_incidence_angle(nrow), &
      surface%impact_count(nrow, surface%nsize), surface%impact_charge(nrow, surface%nsize), &
      surface%impact_volume(nrow, surface%nsize), surface%impact_speed(nrow, surface%nsize), &
      surface%source_to_sink(nrow, nrow) &
    )
    surface%impact_count = 0.0_dp
    surface%impact_charge = 0.0_dp
    surface%impact_volume = 0.0_dp
    surface%impact_speed = 0.0_dp
    surface%source_to_sink = 0.0_dp

    rewind (unit)
    read (unit, "(A)", iostat=ios) line
    irow = 0
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (.not. is_launch_data_line(line)) cycle
      irow = irow + 1
      call parse_surface_table_row(line, surface, irow)
    end do
    close (unit)
    surface%nfaces = nrow
    surface%enabled = .true.
  end subroutine read_surface_mesh

  subroutine parse_surface_table_row(line, surface, irow)
    character(len=*), intent(in) :: line
    type(t_SurfaceMesh), intent(inout) :: surface
    integer, intent(in) :: irow
    integer :: ios
    real(dp) :: surface_phi

    read (line, *, iostat=ios) &
      surface%face_id(irow), &
      surface%triangle(1, 1, irow), surface%triangle(2, 1, irow), surface%triangle(3, 1, irow), &
      surface%triangle(1, 2, irow), surface%triangle(2, 2, irow), surface%triangle(3, 2, irow), &
      surface%triangle(1, 3, irow), surface%triangle(2, 3, irow), surface%triangle(3, 3, irow), &
      surface%face_area(irow), &
      surface%face_normal(1, irow), surface%face_normal(2, irow), surface%face_normal(3, irow), &
      surface_phi, surface%surface_charge_density(irow), &
      surface%illumination_flag(irow), surface%solar_incidence_angle(irow)
    if (ios /= 0) error stop "failed to parse collision.surface_table row"
  end subroutine parse_surface_table_row
end module drift_runtime_tables
