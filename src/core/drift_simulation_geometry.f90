module drift_simulation_geometry
  use drift_integrator, only: cross_product
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_types, only: t_SurfaceMesh
  implicit none
  private
  public :: surface_index_for_source, surface_size_index, first_surface_intersection, &
    segment_triangle_intersection, nearest_surface_point, closest_point_on_triangle, point_inside_domain, &
    wrap_periodic_point, minimum_image_displacement, apply_domain_boundary, is_sticking_boundary, &
    escape_boundary_index, vector_norm

contains

  integer function surface_index_for_source(surface, source_face) result(index)
    type(t_SurfaceMesh), intent(in) :: surface
    integer, intent(in) :: source_face
    integer :: face

    index = 0
    do face = 1, surface%nfaces
      if (surface%face_id(face) == source_face) then
        index = face
        return
      end if
    end do
  end function surface_index_for_source

  subroutine first_surface_intersection(surface, start, finish, hit_face, hit_position, hit_fraction)
    type(t_SurfaceMesh), intent(in) :: surface
    real(dp), intent(in) :: start(3)
    real(dp), intent(in) :: finish(3)
    integer, intent(out) :: hit_face
    real(dp), intent(out) :: hit_position(3)
    real(dp), intent(out) :: hit_fraction
    integer :: face
    real(dp) :: fraction
    real(dp) :: best_fraction

    hit_face = 0
    hit_position = finish
    hit_fraction = 1.0_dp
    best_fraction = huge(1.0_dp)
    do face = 1, surface%nfaces
      if (segment_triangle_intersection(start, finish, surface%triangle(:, :, face), fraction)) then
        if (fraction > 1.0e-10_dp .and. fraction < best_fraction) then
          best_fraction = fraction
          hit_face = face
        end if
      end if
    end do
    if (hit_face > 0) then
      hit_fraction = best_fraction
      hit_position = start + best_fraction * (finish - start)
    end if
  end subroutine first_surface_intersection

  logical function segment_triangle_intersection(start, finish, triangle, fraction) result(hit)
    real(dp), intent(in) :: start(3)
    real(dp), intent(in) :: finish(3)
    real(dp), intent(in) :: triangle(3, 3)
    real(dp), intent(out) :: fraction
    real(dp), parameter :: tolerance = 1.0e-12_dp
    real(dp) :: direction(3)
    real(dp) :: edge1(3)
    real(dp) :: edge2(3)
    real(dp) :: h(3)
    real(dp) :: s(3)
    real(dp) :: q(3)
    real(dp) :: determinant
    real(dp) :: inv_det
    real(dp) :: u
    real(dp) :: v

    hit = .false.
    fraction = 0.0_dp
    direction = finish - start
    edge1 = triangle(:, 2) - triangle(:, 1)
    edge2 = triangle(:, 3) - triangle(:, 1)
    h = cross_product(direction, edge2)
    determinant = dot_product(edge1, h)
    if (abs(determinant) < tolerance) return
    inv_det = 1.0_dp / determinant
    s = start - triangle(:, 1)
    u = inv_det * dot_product(s, h)
    if (u < -tolerance .or. u > 1.0_dp + tolerance) return
    q = cross_product(s, edge1)
    v = inv_det * dot_product(direction, q)
    if (v < -tolerance .or. u + v > 1.0_dp + tolerance) return
    fraction = inv_det * dot_product(edge2, q)
    if (fraction < -tolerance .or. fraction > 1.0_dp + tolerance) return
    fraction = max(0.0_dp, min(1.0_dp, fraction))
    hit = .true.
  end function segment_triangle_intersection

  integer function surface_size_index(surface, size_bin) result(index)
    type(t_SurfaceMesh), intent(in) :: surface
    integer, intent(in) :: size_bin

    index = max(1, min(surface%nsize, size_bin + 1))
  end function surface_size_index

  subroutine nearest_surface_point(surface, position, closest, vector, distance, normal, face_index, found)
    type(t_SurfaceMesh), intent(in) :: surface
    real(dp), intent(in) :: position(3)
    real(dp), intent(out) :: closest(3)
    real(dp), intent(out) :: vector(3)
    real(dp), intent(out) :: distance
    real(dp), intent(out) :: normal(3)
    integer, intent(out) :: face_index
    logical, intent(out) :: found
    integer :: face
    real(dp) :: candidate(3)
    real(dp) :: candidate_vector(3)
    real(dp) :: candidate_distance
    real(dp) :: best_distance

    closest = 0.0_dp
    vector = 0.0_dp
    distance = 0.0_dp
    normal = 0.0_dp
    face_index = 0
    found = .false.
    best_distance = huge(1.0_dp)
    if (.not. surface%enabled .or. surface%nfaces <= 0) return

    do face = 1, surface%nfaces
      candidate = closest_point_on_triangle(position, surface%triangle(:, :, face))
      candidate_vector = position - candidate
      candidate_distance = vector_norm(candidate_vector)
      if (.not. found .or. candidate_distance < best_distance) then
        best_distance = candidate_distance
        closest = candidate
        vector = candidate_vector
        distance = candidate_distance
        normal = surface%face_normal(:, face)
        face_index = face
        found = .true.
      end if
    end do
  end subroutine nearest_surface_point

  function closest_point_on_triangle(point, triangle) result(closest)
    real(dp), intent(in) :: point(3)
    real(dp), intent(in) :: triangle(3, 3)
    real(dp) :: closest(3)
    real(dp) :: a(3)
    real(dp) :: b(3)
    real(dp) :: c(3)
    real(dp) :: ab(3)
    real(dp) :: ac(3)
    real(dp) :: ap(3)
    real(dp) :: bp(3)
    real(dp) :: cp(3)
    real(dp) :: d1
    real(dp) :: d2
    real(dp) :: d3
    real(dp) :: d4
    real(dp) :: d5
    real(dp) :: d6
    real(dp) :: va
    real(dp) :: vb
    real(dp) :: vc
    real(dp) :: denom
    real(dp) :: v
    real(dp) :: w

    a = triangle(:, 1)
    b = triangle(:, 2)
    c = triangle(:, 3)
    ab = b - a
    ac = c - a
    ap = point - a
    d1 = dot_product(ab, ap)
    d2 = dot_product(ac, ap)
    if (d1 <= 0.0_dp .and. d2 <= 0.0_dp) then
      closest = a
      return
    end if

    bp = point - b
    d3 = dot_product(ab, bp)
    d4 = dot_product(ac, bp)
    if (d3 >= 0.0_dp .and. d4 <= d3) then
      closest = b
      return
    end if

    vc = d1 * d4 - d3 * d2
    if (vc <= 0.0_dp .and. d1 >= 0.0_dp .and. d3 <= 0.0_dp) then
      v = d1 / (d1 - d3)
      closest = a + v * ab
      return
    end if

    cp = point - c
    d5 = dot_product(ab, cp)
    d6 = dot_product(ac, cp)
    if (d6 >= 0.0_dp .and. d5 <= d6) then
      closest = c
      return
    end if

    vb = d5 * d2 - d1 * d6
    if (vb <= 0.0_dp .and. d2 >= 0.0_dp .and. d6 <= 0.0_dp) then
      w = d2 / (d2 - d6)
      closest = a + w * ac
      return
    end if

    va = d3 * d6 - d5 * d4
    if (va <= 0.0_dp .and. (d4 - d3) >= 0.0_dp .and. (d5 - d6) >= 0.0_dp) then
      w = (d4 - d3) / ((d4 - d3) + (d5 - d6))
      closest = b + w * (c - b)
      return
    end if

    denom = va + vb + vc
    if (abs(denom) <= tiny(1.0_dp)) then
      closest = a
      return
    end if
    v = vb / denom
    w = vc / denom
    closest = a + ab * v + ac * w
  end function closest_point_on_triangle

  logical function point_inside_domain(position, lower, upper) result(inside)
    real(dp), intent(in) :: position(3)
    real(dp), intent(in) :: lower(3)
    real(dp), intent(in) :: upper(3)

    inside = all(position >= lower) .and. all(position <= upper)
  end function point_inside_domain

  subroutine wrap_periodic_point(position, lower, upper, periodic_axes)
    real(dp), intent(inout) :: position(3)
    real(dp), intent(in) :: lower(3)
    real(dp), intent(in) :: upper(3)
    logical, intent(in) :: periodic_axes(3)
    integer :: axis
    real(dp) :: span

    do axis = 1, 3
      span = upper(axis) - lower(axis)
      if (periodic_axes(axis) .and. span > 0.0_dp) then
        position(axis) = lower(axis) + modulo(position(axis) - lower(axis), span)
      end if
    end do
  end subroutine wrap_periodic_point

  subroutine minimum_image_displacement(displacement, lower, upper, periodic_axes)
    real(dp), intent(inout) :: displacement(3)
    real(dp), intent(in) :: lower(3)
    real(dp), intent(in) :: upper(3)
    logical, intent(in) :: periodic_axes(3)
    integer :: axis
    real(dp) :: span

    do axis = 1, 3
      span = upper(axis) - lower(axis)
      if (periodic_axes(axis) .and. span > 0.0_dp) then
        if (displacement(axis) > 0.5_dp * span) displacement(axis) = displacement(axis) - span
        if (displacement(axis) < -0.5_dp * span) displacement(axis) = displacement(axis) + span
      end if
    end do
  end subroutine minimum_image_displacement

  subroutine apply_domain_boundary(particle, domain_lower, domain_upper, periodic_axes, boundary)
    type(t_DustParticle), intent(inout) :: particle
    real(dp), intent(in) :: domain_lower(3)
    real(dp), intent(in) :: domain_upper(3)
    logical, intent(in) :: periodic_axes(3)
    integer, intent(out) :: boundary
    integer :: axis
    real(dp) :: span

    boundary = 0
    do axis = 1, 3
      span = domain_upper(axis) - domain_lower(axis)
      if (periodic_axes(axis) .and. span > 0.0_dp) then
        particle%position(axis) = domain_lower(axis) + modulo(particle%position(axis) - domain_lower(axis), span)
      end if
    end do

    boundary = escape_boundary_index(particle%position, domain_lower, domain_upper, periodic_axes)
  end subroutine apply_domain_boundary

  logical function is_sticking_boundary(boundary, collision_mode) result(sticking)
    integer, intent(in) :: boundary
    character(len=*), intent(in) :: collision_mode

    sticking = boundary == 5 .and. trim(collision_mode) == "stick"
  end function is_sticking_boundary

  integer function escape_boundary_index(position, domain_lower, domain_upper, periodic_axes) result(boundary)
    real(dp), intent(in) :: position(3)
    real(dp), intent(in) :: domain_lower(3)
    real(dp), intent(in) :: domain_upper(3)
    logical, intent(in) :: periodic_axes(3)
    integer :: axis

    boundary = 0
    do axis = 1, 3
      if (periodic_axes(axis)) cycle
      if (position(axis) < domain_lower(axis)) then
        boundary = 2 * axis - 1
        return
      end if
      if (position(axis) > domain_upper(axis)) then
        boundary = 2 * axis
        return
      end if
    end do
  end function escape_boundary_index

  real(dp) function vector_norm(vector) result(norm)
    real(dp), intent(in) :: vector(3)

    norm = sqrt(sum(vector * vector))
  end function vector_norm
end module drift_simulation_geometry
