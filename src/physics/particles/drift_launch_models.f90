module drift_launch_models
  use drift_constants, only: pi
  use drift_kinds, only: dp
  use drift_random, only: random_uniform
  implicit none
  private

  integer, parameter, public :: LAUNCH_SPEED_CONSTANT = 0
  integer, parameter, public :: LAUNCH_SPEED_LOGNORMAL = 1
  integer, parameter, public :: LAUNCH_SPEED_ENERGY_EXPONENTIAL = 2
  integer, parameter, public :: LAUNCH_SPEED_MAXWELL = 3
  integer, parameter, public :: LAUNCH_SPEED_MAXWELL_FLUX = 4
  integer, parameter, public :: LAUNCH_SPEED_HISTOGRAM = 5

  integer, parameter, public :: LAUNCH_ANGLE_SURFACE_NORMAL = 0
  integer, parameter, public :: LAUNCH_ANGLE_CONE = 1
  integer, parameter, public :: LAUNCH_ANGLE_COSINE_POWER = 2
  integer, parameter, public :: LAUNCH_ANGLE_HISTOGRAM = 3

  public :: sample_launch_model_direction
  public :: sample_launch_model_speed
  public :: sample_launch_histogram_direction
  public :: sample_launch_histogram_speed

contains

  real(dp) function sample_launch_model_speed(kind, param1, param2, param3, mass) result(speed)
    integer, intent(in) :: kind
    real(dp), intent(in) :: param1
    real(dp), intent(in) :: param2
    real(dp), intent(in) :: param3
    real(dp), intent(in) :: mass
    real(dp) :: sigma
    real(dp) :: u1
    real(dp) :: u2
    real(dp) :: gamma_shape_2

    select case (kind)
    case (LAUNCH_SPEED_CONSTANT)
      speed = max(0.0_dp, param1)
    case (LAUNCH_SPEED_LOGNORMAL)
      speed = exp(param1 + max(0.0_dp, param2) * random_normal())
    case (LAUNCH_SPEED_ENERGY_EXPONENTIAL)
      u1 = safe_uniform()
      if (param2 > 0.0_dp .and. mass > 0.0_dp) then
        speed = sqrt(max(0.0_dp, 2.0_dp * param2 * (-log(1.0_dp - u1)) / mass))
      else
        speed = 2.0_dp * max(0.0_dp, param1) * sqrt(-log(1.0_dp - u1)) / sqrt(pi)
      end if
    case (LAUNCH_SPEED_MAXWELL)
      sigma = param2
      if (sigma <= 0.0_dp) sigma = param1 / (2.0_dp * sqrt(2.0_dp / pi))
      if (sigma <= 0.0_dp) then
        speed = 0.0_dp
      else
        speed = sigma * sqrt(random_normal()**2 + random_normal()**2 + random_normal()**2)
      end if
    case (LAUNCH_SPEED_MAXWELL_FLUX)
      sigma = param2
      if (sigma <= 0.0_dp) sigma = param1 / (sqrt(2.0_dp) * 3.0_dp * sqrt(pi) / 4.0_dp)
      if (sigma <= 0.0_dp) then
        speed = 0.0_dp
      else
        u1 = safe_uniform()
        u2 = safe_uniform()
        gamma_shape_2 = -log(u1 * u2)
        speed = sigma * sqrt(2.0_dp * gamma_shape_2)
      end if
    case default
      speed = max(0.0_dp, param3)
    end select
  end function sample_launch_model_speed

  real(dp) function sample_launch_histogram_speed(start, count, bin_edges, cdf) result(speed)
    integer, intent(in) :: start
    integer, intent(in) :: count
    real(dp), intent(in) :: bin_edges(:)
    real(dp), intent(in) :: cdf(:)
    integer :: bin_slot
    integer :: edge_slot

    if (count <= 0) then
      speed = 0.0_dp
      return
    end if
    bin_slot = start + sample_local_cdf_slot(cdf(start + 1:start + count), random_uniform())
    edge_slot = 2 * bin_slot + 1
    speed = uniform_between(bin_edges(edge_slot), bin_edges(edge_slot + 1))
  end function sample_launch_histogram_speed

  subroutine sample_launch_model_direction(kind, param1, param2, normal, direction)
    integer, intent(in) :: kind
    real(dp), intent(in) :: param1
    real(dp), intent(in) :: param2
    real(dp), intent(in) :: normal(3)
    real(dp), intent(out) :: direction(3)
    real(dp) :: unit_normal(3)
    real(dp) :: theta
    real(dp) :: phi
    real(dp) :: mu
    real(dp) :: theta_rms
    real(dp) :: power

    unit_normal = unit_vector(normal)
    select case (kind)
    case (LAUNCH_ANGLE_SURFACE_NORMAL)
      direction = unit_normal
    case (LAUNCH_ANGLE_CONE)
      theta_rms = max(0.0_dp, param1)
      if (theta_rms <= 0.0_dp) then
        direction = unit_normal
      else
        theta = min(rayleigh(theta_rms / sqrt(2.0_dp)), 0.5_dp * pi)
        phi = 2.0_dp * pi * random_uniform()
        direction = direction_from_angles(unit_normal, theta, phi)
      end if
    case (LAUNCH_ANGLE_COSINE_POWER)
      power = max(0.0_dp, param1)
      mu = random_uniform()**(1.0_dp / (power + 1.0_dp))
      theta = acos(max(-1.0_dp, min(1.0_dp, mu)))
      phi = 2.0_dp * pi * random_uniform()
      direction = direction_from_angles(unit_normal, theta, phi)
    case default
      direction = unit_normal
    end select

    if (param2 /= param2) direction = unit_normal
  end subroutine sample_launch_model_direction

  subroutine sample_launch_histogram_direction(start, count, theta_edges, phi_edges, cdf, normal, direction)
    integer, intent(in) :: start
    integer, intent(in) :: count
    real(dp), intent(in) :: theta_edges(:)
    real(dp), intent(in) :: phi_edges(:)
    real(dp), intent(in) :: cdf(:)
    real(dp), intent(in) :: normal(3)
    real(dp), intent(out) :: direction(3)
    real(dp) :: theta
    real(dp) :: phi
    real(dp) :: unit_normal(3)
    integer :: bin_slot
    integer :: edge_slot

    unit_normal = unit_vector(normal)
    if (count <= 0) then
      direction = unit_normal
      return
    end if
    bin_slot = start + sample_local_cdf_slot(cdf(start + 1:start + count), random_uniform())
    edge_slot = 2 * bin_slot + 1
    theta = uniform_between(theta_edges(edge_slot), theta_edges(edge_slot + 1))
    phi = uniform_between(phi_edges(edge_slot), phi_edges(edge_slot + 1))
    direction = direction_from_angles(unit_normal, theta, phi)
  end subroutine sample_launch_histogram_direction

  real(dp) function safe_uniform() result(value)
    value = max(random_uniform(), tiny(1.0_dp))
    value = min(value, 1.0_dp - epsilon(1.0_dp))
  end function safe_uniform

  real(dp) function random_normal() result(value)
    real(dp) :: u1
    real(dp) :: u2

    u1 = safe_uniform()
    u2 = random_uniform()
    value = sqrt(-2.0_dp * log(u1)) * cos(2.0_dp * pi * u2)
  end function random_normal

  real(dp) function rayleigh(scale) result(value)
    real(dp), intent(in) :: scale

    value = scale * sqrt(-2.0_dp * log(1.0_dp - safe_uniform()))
  end function rayleigh

  real(dp) function uniform_between(lower, upper) result(value)
    real(dp), intent(in) :: lower
    real(dp), intent(in) :: upper

    if (upper > lower) then
      value = lower + random_uniform() * (upper - lower)
    else
      value = lower
    end if
  end function uniform_between

  integer function sample_local_cdf_slot(cdf, threshold) result(slot)
    real(dp), intent(in) :: cdf(:)
    real(dp), intent(in) :: threshold
    real(dp) :: scaled_threshold
    integer :: index

    if (size(cdf) <= 0) then
      slot = 0
      return
    end if
    scaled_threshold = max(0.0_dp, min(1.0_dp, threshold)) * cdf(size(cdf))
    slot = size(cdf) - 1
    do index = 1, size(cdf)
      if (scaled_threshold <= cdf(index)) then
        slot = index - 1
        return
      end if
    end do
  end function sample_local_cdf_slot

  function direction_from_angles(normal, theta, phi) result(direction)
    real(dp), intent(in) :: normal(3)
    real(dp), intent(in) :: theta
    real(dp), intent(in) :: phi
    real(dp) :: direction(3)
    real(dp) :: tangent_u(3)
    real(dp) :: tangent_v(3)

    call tangent_basis(normal, tangent_u, tangent_v)
    direction = cos(theta) * normal + sin(theta) * cos(phi) * tangent_u + sin(theta) * sin(phi) * tangent_v
    direction = unit_vector(direction)
  end function direction_from_angles

  subroutine tangent_basis(normal, tangent_u, tangent_v)
    real(dp), intent(in) :: normal(3)
    real(dp), intent(out) :: tangent_u(3)
    real(dp), intent(out) :: tangent_v(3)
    real(dp) :: reference(3)
    real(dp) :: cross(3)

    reference = [1.0_dp, 0.0_dp, 0.0_dp]
    if (abs(dot_product(normal, reference)) > 0.9_dp) reference = [0.0_dp, 1.0_dp, 0.0_dp]
    cross = cross_product(normal, reference)
    tangent_u = unit_vector(cross)
    cross = cross_product(normal, tangent_u)
    tangent_v = unit_vector(cross)
  end subroutine tangent_basis

  function unit_vector(vector) result(unit)
    real(dp), intent(in) :: vector(3)
    real(dp) :: unit(3)
    real(dp) :: norm

    norm = sqrt(sum(vector * vector))
    if (norm > 0.0_dp) then
      unit = vector / norm
    else
      unit = [0.0_dp, 0.0_dp, 1.0_dp]
    end if
  end function unit_vector

  function cross_product(a, b) result(c)
    real(dp), intent(in) :: a(3)
    real(dp), intent(in) :: b(3)
    real(dp) :: c(3)

    c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
  end function cross_product

end module drift_launch_models
