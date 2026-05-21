program test_accumulators
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_accumulators, only: accumulate_flux_segment
  use drift_simulation_types, only: t_FluxAccumulator
  use test_helpers, only: assert_close
  implicit none

  call test_flux_segment_cic_midpoint()

  print *, "test_accumulators: all tests passed."

contains

  subroutine test_flux_segment_cic_midpoint()
    type(t_FluxAccumulator) :: flux
    type(t_DustParticle) :: particle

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

    call accumulate_flux_segment( &
      flux, [1.0_dp, 0.5_dp, 0.5_dp], particle, 2.0_dp, [.false., .false., .false.] &
    )

    call assert_close("flux CIC n_d cell 1", flux%n_d(1), 1.0_dp)
    call assert_close("flux CIC n_d cell 2", flux%n_d(2), 1.0_dp)
    call assert_close("flux CIC rho cell 1", flux%rho_q(1), 3.0_dp)
    call assert_close("flux CIC rho cell 2", flux%rho_q(2), 3.0_dp)
    call assert_close("flux CIC zero gamma cell 1", flux%gamma_x(1), 0.0_dp)
    call assert_close("flux CIC zero gamma cell 2", flux%gamma_x(2), 0.0_dp)
  end subroutine test_flux_segment_cic_midpoint
end program test_accumulators
