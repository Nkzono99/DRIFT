module drift_finbound_collision
  use drift_kinds, only: dp
  use finbound, only: t_Boundary, t_BoundaryList, t_CircleXYZ, t_CollisionRecord, &
    t_CylinderXYZ, t_DonutXYZ, t_EllipsoidXYZ, t_HyperboloidXYZ, t_PlaneXYZ, &
    t_PlaneXYZWithCircleHole, t_RectangleXYZ, t_Sphere, t_Triangle, new_BoundaryList, &
    new_CircleX, new_CircleY, new_CircleZ, new_DonutX, new_DonutY, new_DonutZ, &
    new_EllipsoidZ, new_HyperboloidZ, new_PlaneXYZWithCircleHoleX, &
    new_PlaneXYZWithCircleHoleY, new_PlaneXYZWithCircleHoleZ, new_Sphere, &
    new_Triangle, new_cylinderX, new_cylinderY, new_cylinderZ, new_planeX, &
    new_planeY, new_planeZ, new_rectangleX, new_rectangleY, new_rectangleZ
  implicit none
  private

  public :: t_FinboundCollisionGeometry
  public :: destroy_finbound_geometry
  public :: first_finbound_intersection
  public :: read_finbound_table

  type :: t_FinboundCollisionGeometry
    logical :: enabled = .false.
    integer :: nprimitive = 0
    type(t_BoundaryList) :: boundaries
  end type t_FinboundCollisionGeometry

contains

  subroutine read_finbound_table(path, geometry)
    character(len=*), intent(in) :: path
    type(t_FinboundCollisionGeometry), intent(inout) :: geometry
    integer :: unit
    integer :: ios
    integer :: nrow
    integer :: primitive_id
    integer :: tag
    real(dp) :: params(12)
    character(len=64) :: type_name
    character(len=1024) :: line

    if (geometry%enabled) call destroy_finbound_geometry(geometry)
    geometry%enabled = .false.
    geometry%nprimitive = 0
    if (len_trim(path) == 0) return

    open (newunit=unit, file=trim(path), status="old", action="read", iostat=ios)
    if (ios /= 0) error stop "failed to open collision.finbound_table"

    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) error stop "collision.finbound_table is empty"
    nrow = 0
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (is_finbound_data_line(line)) nrow = nrow + 1
    end do
    if (nrow <= 0) error stop "collision.finbound_table has no data rows"

    geometry%boundaries = new_BoundaryList(max(1, nrow))
    rewind (unit)
    read (unit, "(A)", iostat=ios) line
    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      if (.not. is_finbound_data_line(line)) cycle
      call parse_finbound_table_row(line, primitive_id, type_name, tag, params)
      call add_finbound_primitive(geometry, primitive_id, trim(type_name), tag, params)
    end do
    close (unit)

    geometry%nprimitive = geometry%boundaries%nboundaries
    geometry%enabled = geometry%nprimitive > 0
  end subroutine read_finbound_table

  subroutine destroy_finbound_geometry(geometry)
    type(t_FinboundCollisionGeometry), intent(inout) :: geometry

    if (geometry%enabled) call geometry%boundaries%destroy()
    geometry%enabled = .false.
    geometry%nprimitive = 0
  end subroutine destroy_finbound_geometry

  subroutine first_finbound_intersection(geometry, start, finish, hit_tag, hit_position, hit_fraction)
    type(t_FinboundCollisionGeometry), intent(in) :: geometry
    real(dp), intent(in) :: start(3)
    real(dp), intent(in) :: finish(3)
    integer, intent(out) :: hit_tag
    real(dp), intent(out) :: hit_position(3)
    real(dp), intent(out) :: hit_fraction
    type(t_CollisionRecord) :: record

    hit_tag = 0
    hit_position = finish
    hit_fraction = 1.0_dp
    if (.not. geometry%enabled) return

    record = geometry%boundaries%check_collision(start, finish)
    if (record%is_collided .and. record%t > 1.0e-10_dp .and. record%t <= 1.0_dp) then
      hit_fraction = max(0.0_dp, min(1.0_dp, record%t))
      hit_position = start + hit_fraction * (finish - start)
      hit_tag = max(1, record%material%tag + 1)
    end if
  end subroutine first_finbound_intersection

  logical function is_finbound_data_line(line) result(is_data)
    character(len=*), intent(in) :: line
    character(len=1024) :: text

    text = adjustl(line)
    is_data = len_trim(text) > 0 .and. text(1:1) /= "#"
  end function is_finbound_data_line

  subroutine parse_finbound_table_row(line, primitive_id, type_name, tag, params)
    character(len=*), intent(in) :: line
    integer, intent(out) :: primitive_id
    character(len=*), intent(out) :: type_name
    integer, intent(out) :: tag
    real(dp), intent(out) :: params(12)
    integer :: ios

    params = 0.0_dp
    read (line, *, iostat=ios) primitive_id, type_name, tag, params
    if (ios /= 0) error stop "failed to parse collision.finbound_table row"
    type_name = lower_text(trim(type_name))
  end subroutine parse_finbound_table_row

  subroutine add_finbound_primitive(geometry, primitive_id, type_name, tag, params)
    type(t_FinboundCollisionGeometry), intent(inout) :: geometry
    integer, intent(in) :: primitive_id
    character(len=*), intent(in) :: type_name
    integer, intent(in) :: tag
    real(dp), intent(in) :: params(12)
    class(t_Boundary), pointer :: boundary
    real(dp) :: vertex(3, 3)

    nullify (boundary)
    select case (trim(type_name))
    case ("plane_x")
      allocate (t_PlaneXYZ :: boundary)
      select type (item => boundary)
      type is (t_PlaneXYZ)
        item = new_planeX(params(1))
      end select
    case ("plane_y")
      allocate (t_PlaneXYZ :: boundary)
      select type (item => boundary)
      type is (t_PlaneXYZ)
        item = new_planeY(params(1))
      end select
    case ("plane_z")
      allocate (t_PlaneXYZ :: boundary)
      select type (item => boundary)
      type is (t_PlaneXYZ)
        item = new_planeZ(params(1))
      end select
    case ("rectangle_x")
      allocate (t_RectangleXYZ :: boundary)
      select type (item => boundary)
      type is (t_RectangleXYZ)
        item = new_rectangleX(params(1:3), params(4), params(5))
      end select
    case ("rectangle_y")
      allocate (t_RectangleXYZ :: boundary)
      select type (item => boundary)
      type is (t_RectangleXYZ)
        item = new_rectangleY(params(1:3), params(4), params(5))
      end select
    case ("rectangle_z")
      allocate (t_RectangleXYZ :: boundary)
      select type (item => boundary)
      type is (t_RectangleXYZ)
        item = new_rectangleZ(params(1:3), params(4), params(5))
      end select
    case ("circle_x")
      allocate (t_CircleXYZ :: boundary)
      select type (item => boundary)
      type is (t_CircleXYZ)
        item = new_CircleX(params(1:3), params(4))
      end select
    case ("circle_y")
      allocate (t_CircleXYZ :: boundary)
      select type (item => boundary)
      type is (t_CircleXYZ)
        item = new_CircleY(params(1:3), params(4))
      end select
    case ("circle_z")
      allocate (t_CircleXYZ :: boundary)
      select type (item => boundary)
      type is (t_CircleXYZ)
        item = new_CircleZ(params(1:3), params(4))
      end select
    case ("cylinder_x")
      allocate (t_CylinderXYZ :: boundary)
      select type (item => boundary)
      type is (t_CylinderXYZ)
        item = new_cylinderX(params(1:3), params(4), params(5))
      end select
    case ("cylinder_y")
      allocate (t_CylinderXYZ :: boundary)
      select type (item => boundary)
      type is (t_CylinderXYZ)
        item = new_cylinderY(params(1:3), params(4), params(5))
      end select
    case ("cylinder_z")
      allocate (t_CylinderXYZ :: boundary)
      select type (item => boundary)
      type is (t_CylinderXYZ)
        item = new_cylinderZ(params(1:3), params(4), params(5))
      end select
    case ("donut_x")
      allocate (t_DonutXYZ :: boundary)
      select type (item => boundary)
      type is (t_DonutXYZ)
        item = new_DonutX(params(1:3), params(4), params(5))
      end select
    case ("donut_y")
      allocate (t_DonutXYZ :: boundary)
      select type (item => boundary)
      type is (t_DonutXYZ)
        item = new_DonutY(params(1:3), params(4), params(5))
      end select
    case ("donut_z")
      allocate (t_DonutXYZ :: boundary)
      select type (item => boundary)
      type is (t_DonutXYZ)
        item = new_DonutZ(params(1:3), params(4), params(5))
      end select
    case ("plane_circle_hole_x")
      allocate (t_PlaneXYZWithCircleHole :: boundary)
      select type (item => boundary)
      type is (t_PlaneXYZWithCircleHole)
        item = new_PlaneXYZWithCircleHoleX(params(1:3), params(4))
      end select
    case ("plane_circle_hole_y")
      allocate (t_PlaneXYZWithCircleHole :: boundary)
      select type (item => boundary)
      type is (t_PlaneXYZWithCircleHole)
        item = new_PlaneXYZWithCircleHoleY(params(1:3), params(4))
      end select
    case ("plane_circle_hole_z")
      allocate (t_PlaneXYZWithCircleHole :: boundary)
      select type (item => boundary)
      type is (t_PlaneXYZWithCircleHole)
        item = new_PlaneXYZWithCircleHoleZ(params(1:3), params(4))
      end select
    case ("sphere")
      allocate (t_Sphere :: boundary)
      select type (item => boundary)
      type is (t_Sphere)
        item = new_Sphere(params(1:3), params(4))
      end select
    case ("hyperboloid_z")
      allocate (t_HyperboloidXYZ :: boundary)
      select type (item => boundary)
      type is (t_HyperboloidXYZ)
        item = new_HyperboloidZ(params(1:3), params(4), params(5), params(6))
      end select
    case ("ellipsoid_z")
      allocate (t_EllipsoidXYZ :: boundary)
      select type (item => boundary)
      type is (t_EllipsoidXYZ)
        item = new_EllipsoidZ(params(1:3), params(4), params(5), params(6))
      end select
    case ("triangle")
      allocate (t_Triangle :: boundary)
      vertex(:, 1) = params(1:3)
      vertex(:, 2) = params(4:6)
      vertex(:, 3) = params(7:9)
      select type (item => boundary)
      type is (t_Triangle)
        item = new_Triangle(vertex)
      end select
    case default
      error stop "unsupported collision.finbound_table primitive"
    end select

    boundary%material%tag = tag
    boundary%priority = primitive_id
    call geometry%boundaries%add_boundary(boundary)
    nullify (boundary)
  end subroutine add_finbound_primitive

  pure function lower_text(input) result(output)
    character(len=*), intent(in) :: input
    character(len=len(input)) :: output
    integer :: i
    integer :: code

    output = input
    do i = 1, len(input)
      code = iachar(output(i:i))
      if (code >= iachar("A") .and. code <= iachar("Z")) then
        output(i:i) = achar(code + iachar("a") - iachar("A"))
      end if
    end do
  end function lower_text
end module drift_finbound_collision
