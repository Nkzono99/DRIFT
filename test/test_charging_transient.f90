program test_charging_transient
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use drift_charging_transient, only: integrate_current_balance, integrate_stochastic_charge, &
    advance_transient_charge, t_ChargingDiagnostics
  use drift_kinds, only: dp
  use drift_random, only: initialize_random_seed
  use drift_simulation_types, only: t_ChargingTable
  use test_helpers, only: assert_true
  implicit none
  real(dp), parameter :: eps0=8.8541878128e-12_dp, e=1.602176634e-19_dp, pi=acos(-1.0_dp)
  integer, parameter :: npsi=8001
  real(dp) :: grid(npsi), currents(npsi), eq, tau, slope, h, psi, ref, dt, k1, k2, k3, k4, step, old
  real(dp) :: sumz, sumz2, mean, variance, charge, radius, cap, replay, first
  real(dp) :: zgrid(201), species(201, 3), smallgrid(3), nonmonotone(3)
  type(t_ChargingDiagnostics) :: counts
  type(t_ChargingTable) :: table
  integer :: i, j, particle, pass

  do i=1,npsi
    grid(i)=-30.0_dp+40.0_dp*real(i-1,dp)/real(npsi-1,dp)
    currents(i)=oml(grid(i))
  end do
  eq=0.0_dp
  do i=1,npsi-1
    if (currents(i) >= 0.0_dp .and. currents(i+1) < 0.0_dp) then
      slope=(currents(i+1)-currents(i))/(grid(i+1)-grid(i))
      eq=grid(i)-currents(i)/slope
      exit
    end if
  end do
  radius=1.0e-6_dp
  tau=-4.0_dp*eps0/(radius*slope)
  dt=1.0e-4_dp*tau
  h=dt*radius/(4.0_dp*eps0)
  table%enabled=.true.
  table%shape=[1,1,1]
  table%nsize=1
  table%psi_grid=grid
  allocate(table%currents(1,npsi,1),table%equilibrium_status(1))
  table%currents(1,:,1)=currents
  table%equilibrium_status=0
  cap=4*pi*eps0*radius
  psi=0.0_dp
  charge=cap*psi
  ref=psi
  ! Independent fine RK4 of analytic Maxwell OML, not of the LUT.
  do i=1,1000
    call advance_transient_charge(charge,radius,table,[0.0_dp,0.0_dp,0.0_dp],eq, &
      'current_balance',dt,0.25_dp)
    psi=charge/cap
    step=dt/10.0_dp
    do j=1,10
      k1=radius*oml(ref)/(4.0_dp*eps0)
      k2=radius*oml(ref+step*k1/2)/(4.0_dp*eps0)
      k3=radius*oml(ref+step*k2/2)/(4.0_dp*eps0)
      k4=radius*oml(ref+step*k3)/(4.0_dp*eps0)
      ref=ref+step*(k1+2*k2+2*k3+k4)/6
    end do
  end do
  call assert_true('Maxwell OML BE trajectory vs analytic RK4',abs((psi-ref)/ref)<1.0e-3_dp)
  print *, 'OML trajectory relative error:', abs((psi-ref)/ref)
  old=eq+0.1_dp
  psi=old
  call integrate_current_balance(grid,currents,psi,eq,1000.0_dp*tau*radius/(4*eps0),.false.,counts)
  call assert_true('stiff limit equals LUT equilibrium',abs((psi-eq)/eq)<1.0e-10_dp)
  call assert_true('stiff limit counted',counts%stiff_limits==1)
  ! Non-stiff linear current has an exact BE solution, including extrapolation.
  smallgrid=[-1.0_dp,0.0_dp,1.0_dp]
  psi=0.8_dp
  call integrate_current_balance(smallgrid,-smallgrid,psi,0.0_dp,2.0_dp,.false.,counts)
  call assert_true('exact BE residual',abs(psi-0.8_dp/3.0_dp)<1.0e-14_dp)
  psi=2.0_dp
  call integrate_current_balance(smallgrid,-smallgrid,psi,0.0_dp,0.1_dp,.false.,counts)
  call assert_true('end-segment linear extrapolation',abs(psi-2.0_dp/1.1_dp)<1.0e-14_dp)
  call assert_true('extrapolation counted',counts%extrapolations>0)
  psi=0.5_dp
  call integrate_current_balance(smallgrid,-smallgrid,psi,0.0_dp,1.0e-9_dp,.false.,counts)
  call assert_true('tiny dt explicit Euler limit',abs(psi-(0.5_dp-0.5e-9_dp))<1.0e-15_dp)
  nonmonotone=[1.0_dp,-1.0_dp,1.0_dp]
  psi=0.0_dp
  call integrate_current_balance(smallgrid,nonmonotone,psi,-0.5_dp,10.0_dp,.true.,counts)
  call assert_true('non-monotone fallback finite',ieee_is_finite(psi).and.counts%fallbacks>0)
  call assert_true('fallback solves BE',abs(psi+10.0_dp*(1.0_dp+2.0_dp*psi))<1.0e-12_dp)
  psi=1.0_dp
  call integrate_current_balance(smallgrid,[1.0_dp,1.0_dp,1.0_dp],psi,1.0_dp,10.0_dp,.true.,counts)
  call assert_true('no bracket clips explicit step',psi==1.0_dp.and.counts%no_bracket==1)
  ! Single-node table exercises the same sampler and charge conversion as the runner.
  table=t_ChargingTable()
  table%enabled=.true.
  table%shape=[1,1,1]
  table%nsize=1
  table%psi_grid=smallgrid
  allocate(table%currents(1,3,1),table%equilibrium_status(1))
  table%currents(1,:,1)=-smallgrid
  table%equilibrium_status=0
  cap=4*pi*eps0*radius
  charge=0.8_dp*cap
  call advance_transient_charge(charge,radius,table,[0.0_dp,0.0_dp,0.0_dp],0.0_dp, &
    'current_balance',2.0_dp*4*eps0/radius,0.25_dp)
  call assert_true('single-node table runtime charge',abs(charge/cap-0.8_dp/3)<1.0e-14_dp)

  ! Immigration/death process: Z_eq=-60, Var(Z)=40, relaxation rate=0.5/s.
  ! Constant photo current exercises the positive photoelectron sign independently.
  radius=1.0e-8_dp
  cap=4*pi*eps0*radius
  do i=1,201
    zgrid(i)=real(i-101,dp)*e/cap
    species(i,1)=-0.5_dp*real(i-1,dp)*e/(pi*radius**2)
    species(i,2)=15.0_dp*e/(pi*radius**2)
    species(i,3)=5.0_dp*e/(pi*radius**2)
  end do
  do pass=1,2
    call initialize_random_seed(73191,0)
    sumz=0
    sumz2=0
    do particle=1,3000
      charge=-40*e
      do i=1,20
        call integrate_stochastic_charge(zgrid,species,charge,radius,1.0_dp,0.25_dp,counts)
      end do
      sumz=sumz+charge/e
      sumz2=sumz2+(charge/e)**2
      if (particle==1) then
        if (pass==1) first=charge
        if (pass==2) replay=charge
      end if
    end do
    mean=sumz/3000
    variance=(sumz2-3000*mean**2)/2999
    call assert_true('stochastic equilibrium mean within three standard errors', &
      abs(mean+60)<3*sqrt(variance/3000))
    call assert_true('positive stationary variance',variance>0)
    if (pass==1) print *, 'stochastic mean Z, variance, standard errors from Z_eq:', &
      mean, variance, abs(mean+60)/sqrt(variance/3000)
    call assert_true('stationary variance matches immigration-death process',abs(variance/40-1)<0.15_dp)
  end do
  call assert_true('fixed PCG seed replays discrete charging',first==replay)
  print *, 'test_charging_transient: all tests passed.'
contains
  real(dp) function oml(potential) result(current)
    real(dp), intent(in) :: potential
    real(dp) :: je,ji,chie,chii
    chie=-potential/2.0_dp
    chii=potential/0.2_dp
    je=-e*1.0e8_dp*sqrt(8*e*2.0_dp/(pi*9.1093837015e-31_dp))
    ji=e*1.0e8_dp*sqrt(8*e*0.2_dp/(pi*1.67262192369e-27_dp))
    if (chie>0) then
      je=je*exp(-chie)
    else
      je=je*(1-chie)
    end if
    if (chii>0) then
      ji=ji*exp(-chii)
    else
      ji=ji*(1-chii)
    end if
    current=je+ji
  end function
end program
