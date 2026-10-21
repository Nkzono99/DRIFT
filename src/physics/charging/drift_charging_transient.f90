module drift_charging_transient
  use, intrinsic :: iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use drift_kinds, only: dp
  use drift_random, only: random_uniform
  use drift_simulation_fields, only: charging_current_curve_at
  use drift_simulation_types, only: t_ChargingTable
  implicit none
  private
  public :: advance_transient_charge, integrate_current_balance, integrate_stochastic_charge
  public :: t_ChargingDiagnostics, reset_charging_diagnostics, write_charging_diagnostics
  public :: record_equilibrium_status
  real(dp), parameter :: eps0 = 8.8541878128e-12_dp, electron_charge = 1.602176634e-19_dp
  real(dp), parameter :: pi = acos(-1.0_dp)
  type :: t_ChargingDiagnostics
    integer(int64) :: updates = 0, iterations = 0, bisections = 0, fallbacks = 0, no_bracket = 0
    integer(int64) :: extrapolations = 0, stiff_limits = 0, stochastic_substeps = 0
    ! equilibrium/relaxation lookups whose stencil touches a node without a root in psi_grid,
    ! by equilibrium_status: 1 above_grid, 2 multiple, 3 below_grid, 4 no_current (other codes -> 5).
    integer(int64) :: no_equilibrium(5) = 0
  end type
  type(t_ChargingDiagnostics), save :: diagnostics
contains
  subroutine reset_charging_diagnostics()
    diagnostics = t_ChargingDiagnostics()
  end subroutine

  subroutine write_charging_diagnostics(unit)
    integer, intent(in) :: unit
    write(unit, '(A,I0)') 'charging_updates=', diagnostics%updates
    write(unit, '(A,I0)') 'charging_iterations=', diagnostics%iterations
    write(unit, '(A,I0)') 'charging_bisections=', diagnostics%bisections
    write(unit, '(A,I0)') 'charging_fallbacks=', diagnostics%fallbacks
    write(unit, '(A,I0)') 'charging_no_bracket=', diagnostics%no_bracket
    write(unit, '(A,I0)') 'charging_extrapolations=', diagnostics%extrapolations
    write(unit, '(A,I0)') 'charging_extrapolation_warning=', min(1_int64, diagnostics%extrapolations)
    write(unit, '(A,I0)') 'charging_stiff_limits=', diagnostics%stiff_limits
    write(unit, '(A,I0)') 'charging_stochastic_substeps=', diagnostics%stochastic_substeps
    write(unit, '(A,I0)') 'charging_no_equilibrium_lookups=', sum(diagnostics%no_equilibrium)
    write(unit, '(A,5(I0,:,","))') 'charging_no_equilibrium_by_status=', diagnostics%no_equilibrium
    write(unit, '(A,I0)') 'charging_no_equilibrium_warning=', min(1_int64, sum(diagnostics%no_equilibrium))
  end subroutine

  !> Count an equilibrium/relaxation charge update that used a node without a root in psi_grid.
  subroutine record_equilibrium_status(status)
    real(dp), intent(in) :: status
    integer :: slot
    if (status <= 0.0_dp) return
    slot = nint(status)
    if (slot < 1 .or. slot > 4) slot = 5
    !$omp atomic
    diagnostics%no_equilibrium(slot) = diagnostics%no_equilibrium(slot) + 1_int64
  end subroutine

  subroutine advance_transient_charge(charge, radius, table, position, psi_eq, mode, dt, max_mean)
    real(dp), intent(inout) :: charge
    real(dp), intent(in) :: radius, position(3), psi_eq, dt, max_mean
    type(t_ChargingTable), intent(in) :: table
    character(len=*), intent(in) :: mode
    real(dp) :: curve(size(table%psi_grid), size(table%currents, 3)), status, psi, capacitance
    type(t_ChargingDiagnostics) :: counts
    if (radius <= 0.0_dp .or. dt <= 0.0_dp) return
    call charging_current_curve_at(table, position, curve, status)
    capacitance = 4.0_dp*pi*eps0*radius
    psi = charge / capacitance
    if (mode == 'current_balance') then
      call integrate_current_balance(table%psi_grid, curve(:, 1), psi, psi_eq, &
        dt*radius/(4.0_dp*eps0), status > 0.0_dp, counts)
      charge = capacitance*psi
    else
      call integrate_stochastic_charge(table%psi_grid, curve, charge, radius, dt, max_mean, counts)
    end if
    !$omp critical(drift_charging_diagnostics_merge)
    diagnostics%updates = diagnostics%updates + counts%updates
    diagnostics%iterations = diagnostics%iterations + counts%iterations
    diagnostics%bisections = diagnostics%bisections + counts%bisections
    diagnostics%fallbacks = diagnostics%fallbacks + counts%fallbacks
    diagnostics%no_bracket = diagnostics%no_bracket + counts%no_bracket
    diagnostics%extrapolations = diagnostics%extrapolations + counts%extrapolations
    diagnostics%stiff_limits = diagnostics%stiff_limits + counts%stiff_limits
    diagnostics%stochastic_substeps = diagnostics%stochastic_substeps + counts%stochastic_substeps
    !$omp end critical(drift_charging_diagnostics_merge)
  end subroutine

  real(dp) function current_at(grid, current, psi, counts) result(value)
    real(dp), intent(in) :: grid(:), current(:), psi
    type(t_ChargingDiagnostics), intent(inout) :: counts
    integer :: lo, hi, mid
    lo = 1
    hi = size(grid)
    if (psi < grid(1) .or. psi > grid(hi)) counts%extrapolations = counts%extrapolations + 1
    do while (hi-lo > 1)
      mid = (lo+hi)/2
      if (psi < grid(mid)) then
        hi = mid
      else
        lo = mid
      end if
    end do
    value = current(lo) + (psi-grid(lo))*(current(lo+1)-current(lo))/(grid(lo+1)-grid(lo))
  end function

  ! h = dt*pi*a**2 / C. Solve (psi-psi_old)/h - J(psi) = 0.
  subroutine integrate_current_balance(grid, current, psi, psi_eq, h, problematic, counts)
    real(dp), intent(in) :: grid(:), current(:), psi_eq, h
    real(dp), intent(inout) :: psi
    logical, intent(in) :: problematic
    type(t_ChargingDiagnostics), intent(out) :: counts
    real(dp) :: old, eq, slope, best, distance, left, right, fl, fr, trial, ft, jold, inv_h, tol
    real(dp) :: a, b, fa, fb
    logical :: stable, bracketed, have_eq
    integer :: i, iteration, side, last_side
    counts = t_ChargingDiagnostics()
    counts%updates = 1
    if (h <= 0.0_dp) return
    old = psi
    inv_h = 1.0_dp/h
    jold = current_at(grid, current, old, counts)
    if (jold == 0.0_dp) return
    ! psi_eq is a hint: spatially averaging node roots need not zero the averaged current.
    eq = psi_eq
    best = huge(1.0_dp)
    slope = 0.0_dp
    have_eq = .false.
    do i = 1, size(grid)-1
      if (current(i) < 0.0_dp .or. current(i+1) > 0.0_dp) cycle
      if (current(i+1) >= current(i)) cycle
      a = grid(i)-current(i)*(grid(i+1)-grid(i))/(current(i+1)-current(i))
      if (abs(a-psi_eq) < best) then
        eq = a
        slope = (current(i+1)-current(i))/(grid(i+1)-grid(i))
        best = abs(a-psi_eq)
        have_eq = .true.
      end if
    end do
    stable = have_eq .and. .not. problematic
    do i = 1, size(grid)-1
      if (grid(i+1) < min(old, eq) .or. grid(i) > max(old, eq)) cycle
      if (current(i+1) > current(i)) stable = .false.
    end do
    bracketed = .false.
    if (stable) then
      ! Asymptotic-preserving equilibrium limit (deliberately beyond strict BE).
      if (-h*slope >= 1000.0_dp*(1.0_dp-32.0_dp*epsilon(h))) then
        psi = eq
        counts%stiff_limits = 1
        return
      end if
      left = min(old, eq)
      right = max(old, eq)
      fl = (left-old)*inv_h-current_at(grid, current, left, counts)
      fr = (right-old)*inv_h-current_at(grid, current, right, counts)
      bracketed = opposite(fl, fr)
    end if
    if (.not. bracketed) then
      counts%fallbacks = 1
      best = huge(1.0_dp)
      ! Multiple roots: select the BE segment nearest the previous potential.
      do i = 1, size(grid)-1
        a = grid(i)
        b = grid(i+1)
        fa = (a-old)*inv_h-current(i)
        fb = (b-old)*inv_h-current(i+1)
        if (.not. opposite(fa, fb)) cycle
        distance = max(a-old, old-b, 0.0_dp)
        if (distance >= best) cycle
        best = distance
        left = a
        right = b
        fl = fa
        fr = fb
        bracketed = .true.
      end do
    end if
    if (.not. bracketed) then
      counts%no_bracket = 1
      psi = max(grid(1), min(grid(size(grid)), old+h*jold))
      return
    end if
    tol = 8.0_dp*epsilon(old)*max(1.0_dp, abs(old), abs(left), abs(right))
    last_side = 0
    do iteration = 1, 96
      counts%iterations = counts%iterations + 1
      if (fl == 0.0_dp) then
        psi = left
        return
      else if (fr == 0.0_dp) then
        psi = right
        return
      end if
      trial = left-fl*((right-left)/(fr-fl))
      if (.not. ieee_is_finite(trial) .or. trial <= left .or. trial >= right .or. mod(iteration, 4) == 0) then
        trial = left+0.5_dp*(right-left)
        counts%bisections = counts%bisections+1
      end if
      ft = (trial-old)*inv_h-current_at(grid, current, trial, counts)
      psi = trial
      if (abs(ft) <= tol*inv_h .or. right-left <= tol) return
      if (opposite(fl, ft)) then
        right = trial
        fr = ft
        side = -1
        if (last_side == side) fl = fl*0.5_dp
      else
        left = trial
        fl = ft
        side = 1
        if (last_side == side) fr = fr*0.5_dp
      end if
      last_side = side
    end do
    counts%fallbacks = counts%fallbacks+1
    psi = left+0.5_dp*(right-left)
  end subroutine

  pure logical function opposite(a, b)
    real(dp), intent(in) :: a, b
    opposite = (a <= 0.0_dp .and. b >= 0.0_dp) .or. (a >= 0.0_dp .and. b <= 0.0_dp)
  end function

  subroutine integrate_stochastic_charge(grid, currents, charge, radius, dt, max_mean, counts)
    real(dp), intent(in) :: grid(:), currents(:, :), radius, dt, max_mean
    real(dp), intent(inout) :: charge
    type(t_ChargingDiagnostics), intent(out) :: counts
    real(dp) :: rates(3), psi, remaining, subdt, total, capacitance, area, next_remaining
    integer :: k, arrivals(3)
    counts = t_ChargingDiagnostics()
    counts%updates = 1
    capacitance = 4.0_dp*pi*eps0*radius
    area = pi*radius**2
    remaining = max(0.0_dp, dt)
    if (radius <= 0.0_dp) return
    do while (remaining > 0.0_dp)
      psi = charge/capacitance
      rates = 0.0_dp
      do k = 1, size(currents, 2)
        rates(k) = current_at(grid, currents(:, k), psi, counts)
      end do
      ! Extrapolation can reverse a species sign. Clamp rates to physical signs.
      rates = [max(0.0_dp, -rates(1)), max(0.0_dp, rates(2)), max(0.0_dp, rates(3))]*area/electron_charge
      total = sum(rates)
      if (total <= 0.0_dp) exit
      subdt = min(remaining, min(1.0_dp, max_mean)/total)
      next_remaining = remaining-subdt
      if (next_remaining == remaining) error stop 'stochastic charging substep below time resolution'
      do k = 1, 3
        arrivals(k) = poisson_small(subdt*rates(k))
      end do
      charge = charge + electron_charge*real(-arrivals(1)+arrivals(2)+arrivals(3), dp)
      counts%stochastic_substeps = counts%stochastic_substeps+1
      remaining = next_remaining
    end do
  end subroutine

  integer function poisson_small(mean) result(count)
    real(dp), intent(in) :: mean
    real(dp) :: product, limit
    count = 0
    if (mean <= 0.0_dp) return
    product = 1.0_dp
    limit = exp(-mean)
    do
      product = product*random_uniform()
      if (product <= limit) return
      count = count+1
    end do
  end function
end module drift_charging_transient
