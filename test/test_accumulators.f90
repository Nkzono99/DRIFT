program test_accumulators
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_flux_accumulator_ops, only: allocate_flux_storage
  use drift_simulation_accumulators, only: accumulate_flux_segment, accumulate_grid_generation_cic, &
    accumulate_grid_impact_cic, configure_flux_equilibrium_charge
  use drift_simulation_types, only: t_ChargingTable, t_FluxAccumulator
  use test_helpers, only: assert_close
  implicit none

  call test_flux_segment_cic_midpoint()
  call test_impact_on_grid_boundary()
  call test_equilibrium_charge_flux_skips_particle_charge_deposit()

  print *, "test_accumulators: all tests passed."

contains

  subroutine test_impact_on_grid_boundary()
    type(t_FluxAccumulator) :: flux
    type(t_DustParticle) :: particle
    real(dp) :: total_impact

    flux%enabled = .true.
    flux%grid_shape = [1, 1, 2]
    flux%nsize = 1
    flux%lower = 0.0_dp
    flux%upper = [1.0_dp, 1.0_dp, 2.0_dp]
    flux%spacing = 1.0_dp
    call allocate_flux_storage(flux, 2)
    total_impact = 0.0_dp
    particle%weight = 2.0_dp
    particle%position = [0.5_dp, 0.5_dp, -epsilon(1.0_dp)]
    call accumulate_grid_impact_cic(flux, particle%position, particle, total_impact)
    particle%position(3) = nearest(2.0_dp, 1.0_dp)
    call accumulate_grid_impact_cic(flux, particle%position, particle, total_impact)
    particle%position(3) = -0.01_dp
    call accumulate_grid_impact_cic(flux, particle%position, particle, total_impact)
    call assert_close("lower edge impact", flux%impact_count(1), 2.0_dp)
    call assert_close("upper edge impact", flux%impact_count(2), 2.0_dp)
    call assert_close("total includes impacts outside the output grid", total_impact, 6.0_dp)
  end subroutine test_impact_on_grid_boundary

  subroutine test_flux_segment_cic_midpoint()
    type(t_FluxAccumulator) :: flux
    type(t_DustParticle) :: particle
    real(dp) :: segment_start(3)
    logical :: periodic_axes(3)

    flux%enabled = .true.
    flux%grid_shape = [2, 1, 1]
    flux%nsize = 1
    flux%lower = [0.0_dp, 0.0_dp, 0.0_dp]
    flux%upper = [2.0_dp, 1.0_dp, 1.0_dp]
    flux%spacing = [1.0_dp, 1.0_dp, 1.0_dp]
    flux%cell_volume = 1.0_dp
    allocate ( &
      flux%n_d(2), flux%rho_q(2), flux%solid_volume_fraction(2), &
      flux%gamma_x(2), flux%gamma_y(2), flux%gamma_z(2), &
      flux%charge_gamma_x(2), flux%charge_gamma_y(2), flux%charge_gamma_z(2), &
      flux%volume_gamma_x(2), flux%volume_gamma_y(2), flux%volume_gamma_z(2) &
    )
    flux%n_d = 0.0_dp
    flux%rho_q = 0.0_dp
    flux%solid_volume_fraction = 0.0_dp
    flux%gamma_x = 0.0_dp
    flux%gamma_y = 0.0_dp
    flux%gamma_z = 0.0_dp
    flux%charge_gamma_x = 0.0_dp
    flux%charge_gamma_y = 0.0_dp
    flux%charge_gamma_z = 0.0_dp
    flux%volume_gamma_x = 0.0_dp
    flux%volume_gamma_y = 0.0_dp
    flux%volume_gamma_z = 0.0_dp

    particle%position = [1.0_dp, 0.5_dp, 0.5_dp]
    particle%weight = 1.0_dp
    particle%charge = 3.0_dp
    particle%radius = 0.0_dp
    particle%size_bin = 0
    segment_start = [1.0_dp, 0.5_dp, 0.5_dp]
    periodic_axes = [.false., .false., .false.]

    call accumulate_flux_segment( &
      flux, segment_start, particle, 2.0_dp, periodic_axes &
    )

    call assert_close("flux CIC n_d cell 1", flux%n_d(1), 1.0_dp)
    call assert_close("flux CIC n_d cell 2", flux%n_d(2), 1.0_dp)
    call assert_close("flux CIC rho cell 1", flux%rho_q(1), 3.0_dp)
    call assert_close("flux CIC rho cell 2", flux%rho_q(2), 3.0_dp)
    call assert_close("flux CIC zero gamma cell 1", flux%gamma_x(1), 0.0_dp)
    call assert_close("flux CIC zero gamma cell 2", flux%gamma_x(2), 0.0_dp)
  end subroutine test_flux_segment_cic_midpoint

  subroutine test_equilibrium_charge_flux_skips_particle_charge_deposit()
    type(t_FluxAccumulator) :: flux
    type(t_ChargingTable) :: table
    type(t_DustParticle) :: particle
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp
    real(dp) :: expected_charge
    real(dp) :: segment_start(3)
    real(dp) :: size_radius(1)
    logical :: periodic_axes(3)

    flux%enabled = .true.
    flux%grid_shape = [1, 1, 1]
    flux%nsize = 1
    flux%lower = [0.0_dp, 0.0_dp, 0.0_dp]
    flux%upper = [1.0_dp, 1.0_dp, 1.0_dp]
    flux%spacing = [1.0_dp, 1.0_dp, 1.0_dp]
    flux%cell_volume = 1.0_dp
    call allocate_flux_storage(flux, 1)

    table%enabled = .true.
    table%shape = [1, 1, 1]
    table%nsize = 1
    table%lower = flux%lower
    table%spacing = flux%spacing
    allocate (table%psi_eq(1), table%tau_q(1))
    table%psi_eq = 2.0_dp
    table%tau_q = 1.0_dp

    size_radius = [2.0e-6_dp]
    call configure_flux_equilibrium_charge(flux, size_radius=size_radius, charging_table=table)
    expected_charge = 4.0_dp * pi * epsilon_0 * 2.0e-6_dp * 2.0_dp
    call assert_close("equilibrium flux charge table", flux%equilibrium_charge(1), expected_charge)

    particle%position = [0.75_dp, 0.5_dp, 0.5_dp]
    particle%weight = 1.0_dp
    particle%charge = 99.0_dp
    particle%radius = 2.0e-6_dp
    particle%size_bin = 0
    segment_start = [0.25_dp, 0.5_dp, 0.5_dp]
    periodic_axes = [.false., .false., .false.]

    call accumulate_grid_generation_cic(flux, particle)
    call accumulate_flux_segment( &
      flux, segment_start, particle, 1.0_dp, periodic_axes &
    )

    call assert_close("equilibrium generated count deposits", flux%generated_count(1), 1.0_dp)
    call assert_close("equilibrium generated charge skipped", flux%generated_charge(1), 0.0_dp)
    call assert_close("equilibrium n_d deposits", flux%n_d(1), 1.0_dp)
    call assert_close("equilibrium rho_q skipped", flux%rho_q(1), 0.0_dp)
    call assert_close("equilibrium Gamma_x deposits", flux%gamma_x(1), 0.5_dp)
    call assert_close("equilibrium Jx skipped", flux%charge_gamma_x(1), 0.0_dp)
  end subroutine test_equilibrium_charge_flux_skips_particle_charge_deposit
end program test_accumulators
