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
  public :: configure_finbound_geometry
  public :: copy_finbound_geometry
  public :: destroy_finbound_geometry
  public :: first_finbound_intersection, first_periodic_finbound_intersection

  type :: t_FinboundCollisionGeometry
    logical :: enabled = .false.
    integer :: nprimitive = 0
    type(t_BoundaryList) :: boundaries
    integer, allocatable :: kind(:)
    integer, allocatable :: tag(:)
    real(dp), allocatable :: params(:, :)
  end type t_FinboundCollisionGeometry

contains

  subroutine configure_finbound_geometry(geometry, kind, tag, params)
    type(t_FinboundCollisionGeometry), intent(inout) :: geometry
    integer, intent(in) :: kind(:)
    integer, intent(in) :: tag(:)
    real(dp), intent(in) :: params(:, :)
    integer :: nrow
    integer :: primitive
    real(dp) :: primitive_params(12)

    if (geometry%enabled) call destroy_finbound_geometry(geometry)
    geometry%enabled = .false.
    geometry%nprimitive = 0
    nrow = min(size(kind), size(tag), size(params, 1))
    if (nrow <= 0) return
    if (size(params, 2) < 12) error stop "field_snapshot finbound params must have 12 columns"

    geometry%boundaries = new_BoundaryList(max(1, nrow))
    allocate (geometry%kind(nrow), geometry%tag(nrow), geometry%params(nrow, size(params, 2)))
    geometry%kind = kind(1:nrow)
    geometry%tag = tag(1:nrow)
    geometry%params = params(1:nrow, :)
    do primitive = 1, nrow
      primitive_params = params(primitive, 1:12)
      call add_finbound_primitive(geometry, primitive - 1, kind(primitive), tag(primitive), primitive_params)
    end do

    geometry%nprimitive = geometry%boundaries%nboundaries
    geometry%enabled = geometry%nprimitive > 0
  end subroutine configure_finbound_geometry

  subroutine copy_finbound_geometry(source, target)
    type(t_FinboundCollisionGeometry), intent(in) :: source
    type(t_FinboundCollisionGeometry), intent(inout) :: target

    if (target%enabled) call destroy_finbound_geometry(target)
    if (.not. source%enabled) return
    if (.not. allocated(source%kind) .or. .not. allocated(source%tag) .or. .not. allocated(source%params)) then
      error stop "finbound geometry cannot be copied without primitive metadata"
    end if
    call configure_finbound_geometry(target, source%kind, source%tag, source%params)
  end subroutine copy_finbound_geometry

  subroutine destroy_finbound_geometry(geometry)
    type(t_FinboundCollisionGeometry), intent(inout) :: geometry

    if (geometry%enabled) call geometry%boundaries%destroy()
    geometry%enabled = .false.
    geometry%nprimitive = 0
    if (allocated(geometry%kind)) deallocate (geometry%kind)
    if (allocated(geometry%tag)) deallocate (geometry%tag)
    if (allocated(geometry%params)) deallocate (geometry%params)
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

  !> Check each physical segment of a straight trajectory between periodic face crossings.
  subroutine first_periodic_finbound_intersection( &
    geometry, start, finish, lower, upper, periodic, hit_tag, hit_position, hit_fraction &
  )
    type(t_FinboundCollisionGeometry), intent(in) :: geometry
    real(dp), intent(in) :: start(3), finish(3), lower(3), upper(3)
    logical, intent(in) :: periodic(3)
    integer, intent(out) :: hit_tag
    real(dp), intent(out) :: hit_position(3), hit_fraction
    real(dp) :: displacement(3), segment_start(3), segment_end(3), face_fraction(3)
    real(dp) :: elapsed, duration, fraction, tolerance
    integer :: axis

    displacement = finish - start
    segment_start = start
    elapsed = 0.0_dp
    hit_tag = 0
    hit_position = finish
    hit_fraction = 1.0_dp
    do
      face_fraction = huge(1.0_dp)
      do axis = 1, 3
        if (.not. periodic(axis) .or. upper(axis) <= lower(axis)) cycle
        if (displacement(axis) > 0.0_dp) then
          face_fraction(axis) = max(0.0_dp, (upper(axis) - segment_start(axis)) / displacement(axis))
        else if (displacement(axis) < 0.0_dp) then
          face_fraction(axis) = max(0.0_dp, (lower(axis) - segment_start(axis)) / displacement(axis))
        end if
      end do
      duration = min(1.0_dp - elapsed, minval(face_fraction))
      segment_end = segment_start + duration * displacement
      if (duration > 0.0_dp) then
        call first_finbound_intersection(geometry, segment_start, segment_end, hit_tag, hit_position, fraction)
        if (hit_tag > 0) then
          hit_fraction = elapsed + duration * fraction
          return
        end if
      end if
      if (duration >= 1.0_dp - elapsed) exit

      elapsed = elapsed + duration
      segment_start = segment_end
      ! Treat simultaneous face crossings as a single wrap at the edge or corner.
      tolerance = 8.0_dp * epsilon(1.0_dp) * max(duration, elapsed)
      do axis = 1, 3
        if (face_fraction(axis) > duration + tolerance) cycle
        if (displacement(axis) > 0.0_dp) then
          segment_start(axis) = lower(axis)
        else
          segment_start(axis) = upper(axis)
        end if
      end do
    end do
    hit_position = finish
  end subroutine first_periodic_finbound_intersection

  subroutine add_finbound_primitive(geometry, primitive_id, kind_code, tag, params)
    type(t_FinboundCollisionGeometry), intent(inout) :: geometry
    integer, intent(in) :: primitive_id
    integer, intent(in) :: kind_code
    integer, intent(in) :: tag
    real(dp), intent(in) :: params(12)
    class(t_Boundary), pointer :: boundary
    real(dp) :: vertex(3, 3)

    nullify (boundary)
    select case (kind_code)
    case (1)
      allocate (t_PlaneXYZ :: boundary)
      select type (item => boundary)
      type is (t_PlaneXYZ)
        item = new_planeX(params(1))
      end select
    case (2)
      allocate (t_PlaneXYZ :: boundary)
      select type (item => boundary)
      type is (t_PlaneXYZ)
        item = new_planeY(params(1))
      end select
    case (3)
      allocate (t_PlaneXYZ :: boundary)
      select type (item => boundary)
      type is (t_PlaneXYZ)
        item = new_planeZ(params(1))
      end select
    case (4)
      allocate (t_RectangleXYZ :: boundary)
      select type (item => boundary)
      type is (t_RectangleXYZ)
        item = new_rectangleX(params(1:3), params(4), params(5))
      end select
    case (5)
      allocate (t_RectangleXYZ :: boundary)
      select type (item => boundary)
      type is (t_RectangleXYZ)
        item = new_rectangleY(params(1:3), params(4), params(5))
      end select
    case (6)
      allocate (t_RectangleXYZ :: boundary)
      select type (item => boundary)
      type is (t_RectangleXYZ)
        item = new_rectangleZ(params(1:3), params(4), params(5))
      end select
    case (7)
      allocate (t_CircleXYZ :: boundary)
      select type (item => boundary)
      type is (t_CircleXYZ)
        item = new_CircleX(params(1:3), params(4))
      end select
    case (8)
      allocate (t_CircleXYZ :: boundary)
      select type (item => boundary)
      type is (t_CircleXYZ)
        item = new_CircleY(params(1:3), params(4))
      end select
    case (9)
      allocate (t_CircleXYZ :: boundary)
      select type (item => boundary)
      type is (t_CircleXYZ)
        item = new_CircleZ(params(1:3), params(4))
      end select
    case (10)
      allocate (t_CylinderXYZ :: boundary)
      select type (item => boundary)
      type is (t_CylinderXYZ)
        item = new_cylinderX(params(1:3), params(4), params(5))
      end select
    case (11)
      allocate (t_CylinderXYZ :: boundary)
      select type (item => boundary)
      type is (t_CylinderXYZ)
        item = new_cylinderY(params(1:3), params(4), params(5))
      end select
    case (12)
      allocate (t_CylinderXYZ :: boundary)
      select type (item => boundary)
      type is (t_CylinderXYZ)
        item = new_cylinderZ(params(1:3), params(4), params(5))
      end select
    case (13)
      allocate (t_DonutXYZ :: boundary)
      select type (item => boundary)
      type is (t_DonutXYZ)
        item = new_DonutX(params(1:3), params(4), params(5))
      end select
    case (14)
      allocate (t_DonutXYZ :: boundary)
      select type (item => boundary)
      type is (t_DonutXYZ)
        item = new_DonutY(params(1:3), params(4), params(5))
      end select
    case (15)
      allocate (t_DonutXYZ :: boundary)
      select type (item => boundary)
      type is (t_DonutXYZ)
        item = new_DonutZ(params(1:3), params(4), params(5))
      end select
    case (16)
      allocate (t_PlaneXYZWithCircleHole :: boundary)
      select type (item => boundary)
      type is (t_PlaneXYZWithCircleHole)
        item = new_PlaneXYZWithCircleHoleX(params(1:3), params(4))
      end select
    case (17)
      allocate (t_PlaneXYZWithCircleHole :: boundary)
      select type (item => boundary)
      type is (t_PlaneXYZWithCircleHole)
        item = new_PlaneXYZWithCircleHoleY(params(1:3), params(4))
      end select
    case (18)
      allocate (t_PlaneXYZWithCircleHole :: boundary)
      select type (item => boundary)
      type is (t_PlaneXYZWithCircleHole)
        item = new_PlaneXYZWithCircleHoleZ(params(1:3), params(4))
      end select
    case (19)
      allocate (t_Sphere :: boundary)
      select type (item => boundary)
      type is (t_Sphere)
        item = new_Sphere(params(1:3), params(4))
      end select
    case (20)
      allocate (t_HyperboloidXYZ :: boundary)
      select type (item => boundary)
      type is (t_HyperboloidXYZ)
        item = new_HyperboloidZ(params(1:3), params(4), params(5), params(6))
      end select
    case (21)
      allocate (t_EllipsoidXYZ :: boundary)
      select type (item => boundary)
      type is (t_EllipsoidXYZ)
        item = new_EllipsoidZ(params(1:3), params(4), params(5), params(6))
      end select
    case (22)
      allocate (t_Triangle :: boundary)
      vertex(:, 1) = params(1:3)
      vertex(:, 2) = params(4:6)
      vertex(:, 3) = params(7:9)
      select type (item => boundary)
      type is (t_Triangle)
        item = new_Triangle(vertex)
      end select
    case default
      error stop "unsupported field_snapshot finbound primitive"
    end select

    boundary%material%tag = tag
    boundary%priority = primitive_id
    call geometry%boundaries%add_boundary(boundary)
    nullify (boundary)
  end subroutine add_finbound_primitive

end module drift_finbound_collision
