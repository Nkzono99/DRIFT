module drift_simulator
  use drift_config, only: t_DriftConfig
  use drift_field, only: t_UniformField
  use drift_integrator, only: advance_uniform_particle, advance_uniform_particle_with_gravity
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  implicit none
  private

  public :: t_DriftSimulation
  public :: run_uniform_steps
  public :: run_configured_simulation

  type :: t_DriftSimulation
    type(t_UniformField) :: field
    real(dp) :: dt = 0.0_dp
    integer :: step = 0
  end type t_DriftSimulation

  type :: t_FluxAccumulator
    logical :: enabled = .false.
    integer :: grid_shape(3) = [1, 1, 1]
    real(dp) :: lower(3) = 0.0_dp
    real(dp) :: upper(3) = 0.0_dp
    real(dp) :: spacing(3) = 1.0_dp
    real(dp) :: cell_volume = 1.0_dp
    real(dp), allocatable :: n_d(:)
    real(dp), allocatable :: rho_q(:)
    real(dp), allocatable :: solid_volume_fraction(:)
    real(dp), allocatable :: gamma_x(:)
    real(dp), allocatable :: gamma_y(:)
    real(dp), allocatable :: gamma_z(:)
    real(dp), allocatable :: charge_gamma_x(:)
    real(dp), allocatable :: charge_gamma_y(:)
    real(dp), allocatable :: charge_gamma_z(:)
    real(dp), allocatable :: volume_gamma_x(:)
    real(dp), allocatable :: volume_gamma_y(:)
    real(dp), allocatable :: volume_gamma_z(:)
  end type t_FluxAccumulator

contains

  pure subroutine run_uniform_steps(particle, simulation, nsteps)
    type(t_DustParticle), intent(inout) :: particle
    type(t_DriftSimulation), intent(inout) :: simulation
    integer, intent(in) :: nsteps
    integer :: istep

    do istep = 1, max(0, nsteps)
      call advance_uniform_particle(particle, simulation%field, simulation%dt)
      simulation%step = simulation%step + 1
    end do
  end subroutine run_uniform_steps

  subroutine run_configured_simulation(config)
    type(t_DriftConfig), intent(in) :: config
    type(t_UniformField) :: field
    type(t_DustParticle), allocatable :: particles(:)
    integer :: max_particles
    integer :: particle_count
    integer :: next_particle_id
    integer :: step
    integer :: trajectory_unit
    integer :: diagnostics_unit
    integer :: generated_this_step
    real(dp) :: particle_weight
    real(dp) :: total_generated_weight
    real(dp) :: total_active_weight
    real(dp) :: total_escape_weight
    real(dp) :: total_impact_weight
    real(dp) :: generated_charge
    real(dp) :: generated_volume
    real(dp) :: escape_boundary_count(6)
    real(dp) :: escape_boundary_charge(6)
    real(dp) :: impact_boundary_count(6)
    real(dp) :: impact_boundary_charge(6)
    real(dp) :: impact_boundary_volume(6)
    type(t_FluxAccumulator) :: flux
    character(len=512) :: trajectory_path
    character(len=512) :: diagnostics_path
    character(len=512) :: flux_path
    character(len=512) :: generated_path
    character(len=512) :: accumulation_path

    field = t_UniformField(electric=config%electric_field, magnetic=config%magnetic_field)
    call initialize_flux_accumulator(flux, config)
    max_particles = configured_max_particles(config)
    allocate (particles(max_particles))
    particle_count = 0
    next_particle_id = 1
    total_generated_weight = 0.0_dp
    total_escape_weight = 0.0_dp
    total_impact_weight = 0.0_dp
    generated_charge = 0.0_dp
    generated_volume = 0.0_dp
    escape_boundary_count = 0.0_dp
    escape_boundary_charge = 0.0_dp
    impact_boundary_count = 0.0_dp
    impact_boundary_charge = 0.0_dp
    impact_boundary_volume = 0.0_dp

    call ensure_output_directory(config%output_directory)
    trajectory_path = trim(config%output_directory)//"/dust_trajectories.csv"
    diagnostics_path = trim(config%output_directory)//"/drift_diagnostics.txt"
    flux_path = trim(config%output_directory)//"/dust_flux.csv"
    generated_path = trim(config%output_directory)//"/generated_dust.csv"
    accumulation_path = trim(config%output_directory)//"/accumulation_map.csv"
    open (newunit=trajectory_unit, file=trim(trajectory_path), status="replace", action="write")
    write (trajectory_unit, "(A)") "particle_id,step,t,x,y,z,vx,vy,vz,Q,weight,status"

    do step = 0, config%max_steps
      call inject_particles(config, particles, particle_count, next_particle_id, step, generated_this_step, particle_weight)
      if (generated_this_step > 0) then
        total_generated_weight = total_generated_weight + particle_weight * real(generated_this_step, dp)
        generated_charge = generated_charge + particle_weight * real(generated_this_step, dp) * config%dust_charge
        generated_volume = generated_volume + &
          particle_weight * real(generated_this_step, dp) * particle_solid_volume(config%dust_radius)
      end if

      if (mod(step, max(1, config%output_interval)) == 0) then
        call write_trajectory_snapshot(trajectory_unit, particles, particle_count, step, real(step, dp) * config%dt)
      end if
      if (step == config%max_steps) exit

      call advance_active_particles( &
        particles, particle_count, field, config%gravity, config%dt, config%particle_parallel, &
        config%domain_configured, config%domain_lower, config%domain_upper, config%periodic_axes, &
        escape_boundary_count, escape_boundary_charge, total_escape_weight, &
        impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, &
        trim(config%collision_mode), flux &
      )
    end do

    close (trajectory_unit)
    if (flux%enabled) call write_flux_csv(trim(flux_path), flux)
    call write_generated_csv(trim(generated_path), total_generated_weight, generated_charge, generated_volume)
    if (config%domain_configured) call write_accumulation_csv( &
      trim(accumulation_path), config%domain_lower, config%domain_upper, &
      impact_boundary_count, impact_boundary_charge, impact_boundary_volume &
    )
    total_active_weight = particle_weight_by_status(particles, particle_count, 0)
    open (newunit=diagnostics_unit, file=trim(diagnostics_path), status="replace", action="write")
    write (diagnostics_unit, "(A,I0)") "particle_count=", particle_count
    write (diagnostics_unit, "(A,ES24.16)") "total_generated_weight=", total_generated_weight
    write (diagnostics_unit, "(A,ES24.16)") "total_emission_rate=", total_generated_weight
    write (diagnostics_unit, "(A,ES24.16)") "total_impact_rate=", total_impact_weight
    write (diagnostics_unit, "(A,ES24.16)") "total_escape_rate=", total_escape_weight
    write (diagnostics_unit, "(A,ES24.16)") "active_rate=", total_active_weight
    write (diagnostics_unit, "(A,ES24.16)") "particle_conservation_error=", &
      total_generated_weight - total_impact_weight - total_escape_weight - total_active_weight
    call write_escape_diagnostics(diagnostics_unit, escape_boundary_count, escape_boundary_charge)
    write (diagnostics_unit, "(A,I0)") "max_steps=", config%max_steps
    write (diagnostics_unit, "(A,ES24.16)") "dt=", config%dt
    close (diagnostics_unit)
  end subroutine run_configured_simulation

  subroutine initialize_flux_accumulator(flux, config)
    type(t_FluxAccumulator), intent(inout) :: flux
    type(t_DriftConfig), intent(in) :: config
    integer :: ncell

    flux%enabled = config%domain_configured .and. all(config%domain_upper > config%domain_lower)
    if (.not. flux%enabled) return

    flux%grid_shape = max(1, config%flux_grid_shape)
    flux%lower = config%domain_lower
    flux%upper = config%domain_upper
    flux%spacing = (flux%upper - flux%lower) / real(flux%grid_shape, dp)
    flux%cell_volume = max(product(flux%spacing), tiny(1.0_dp))
    ncell = product(flux%grid_shape)
    allocate ( &
      flux%n_d(ncell), flux%rho_q(ncell), flux%solid_volume_fraction(ncell), &
      flux%gamma_x(ncell), flux%gamma_y(ncell), flux%gamma_z(ncell), &
      flux%charge_gamma_x(ncell), flux%charge_gamma_y(ncell), flux%charge_gamma_z(ncell), &
      flux%volume_gamma_x(ncell), flux%volume_gamma_y(ncell), flux%volume_gamma_z(ncell) &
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
  end subroutine initialize_flux_accumulator

  integer function configured_max_particles(config) result(max_particles)
    type(t_DriftConfig), intent(in) :: config
    integer :: end_step

    end_step = config%source_end_step
    if (end_step < 0) end_step = config%max_steps
    max_particles = max(1, config%macro_particles_per_step * max(0, end_step - config%source_start_step + 1))
  end function configured_max_particles

  subroutine inject_particles(config, particles, particle_count, next_particle_id, step, generated_count, particle_weight)
    type(t_DriftConfig), intent(in) :: config
    type(t_DustParticle), intent(inout) :: particles(:)
    integer, intent(inout) :: particle_count
    integer, intent(inout) :: next_particle_id
    integer, intent(in) :: step
    integer, intent(out) :: generated_count
    real(dp), intent(out) :: particle_weight
    integer :: i
    integer :: end_step

    generated_count = 0
    particle_weight = 0.0_dp
    if (config%macro_particles_per_step <= 0) return
    if (config%source_flux <= 0.0_dp) return
    if (step < config%source_start_step) return
    end_step = config%source_end_step
    if (end_step < 0) end_step = config%max_steps
    if (step > end_step) return

    particle_weight = config%source_flux * config%dt / real(config%macro_particles_per_step, dp)
    do i = 1, config%macro_particles_per_step
      if (particle_count >= size(particles)) exit
      particle_count = particle_count + 1
      particles(particle_count)%id = next_particle_id
      particles(particle_count)%position = config%source_position
      particles(particle_count)%velocity = config%source_velocity
      particles(particle_count)%radius = config%dust_radius
      particles(particle_count)%mass = config%dust_mass
      particles(particle_count)%charge = config%dust_charge
      particles(particle_count)%weight = particle_weight
      particles(particle_count)%status = 0
      next_particle_id = next_particle_id + 1
      generated_count = generated_count + 1
    end do
  end subroutine inject_particles

  subroutine advance_active_particles( &
    particles, particle_count, field, gravity, dt, particle_parallel, &
    domain_configured, domain_lower, domain_upper, periodic_axes, &
    escape_boundary_count, escape_boundary_charge, total_escape_weight, &
    impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, &
    collision_mode, flux &
  )
    type(t_DustParticle), intent(inout) :: particles(:)
    integer, intent(in) :: particle_count
    type(t_UniformField), intent(in) :: field
    real(dp), intent(in) :: gravity(3)
    real(dp), intent(in) :: dt
    logical, intent(in) :: particle_parallel
    logical, intent(in) :: domain_configured
    real(dp), intent(in) :: domain_lower(3)
    real(dp), intent(in) :: domain_upper(3)
    logical, intent(in) :: periodic_axes(3)
    real(dp), intent(inout) :: escape_boundary_count(6)
    real(dp), intent(inout) :: escape_boundary_charge(6)
    real(dp), intent(inout) :: total_escape_weight
    real(dp), intent(inout) :: impact_boundary_count(6)
    real(dp), intent(inout) :: impact_boundary_charge(6)
    real(dp), intent(inout) :: impact_boundary_volume(6)
    real(dp), intent(inout) :: total_impact_weight
    character(len=*), intent(in) :: collision_mode
    type(t_FluxAccumulator), intent(inout) :: flux
    integer :: iparticle
    integer :: boundary
    real(dp) :: old_position(3)

    !$omp parallel do default(none) &
    !$omp& shared(particles, particle_count, field, gravity, dt, particle_parallel, domain_configured, domain_lower, &
    !$omp& domain_upper, periodic_axes, escape_boundary_count, escape_boundary_charge, total_escape_weight, &
    !$omp& impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, &
    !$omp& collision_mode, flux) &
    !$omp& private(iparticle, boundary, old_position) if(particle_parallel)
    do iparticle = 1, particle_count
      if (particles(iparticle)%status == 0) then
        old_position = particles(iparticle)%position
        call advance_uniform_particle_with_gravity(particles(iparticle), field, gravity, dt)
        call accumulate_flux_segment(flux, old_position, particles(iparticle), dt, periodic_axes)
        if (domain_configured) then
          call apply_domain_boundary(particles(iparticle), domain_lower, domain_upper, periodic_axes, boundary)
          if (boundary > 0) then
            if (is_sticking_boundary(boundary, collision_mode)) then
              particles(iparticle)%status = 2
              !$omp atomic update
              impact_boundary_count(boundary) = impact_boundary_count(boundary) + particles(iparticle)%weight
              !$omp atomic update
              impact_boundary_charge(boundary) = impact_boundary_charge(boundary) + &
                particles(iparticle)%weight * particles(iparticle)%charge
              !$omp atomic update
              impact_boundary_volume(boundary) = impact_boundary_volume(boundary) + &
                particles(iparticle)%weight * particle_solid_volume(particles(iparticle)%radius)
              !$omp atomic update
              total_impact_weight = total_impact_weight + particles(iparticle)%weight
            else
              particles(iparticle)%status = 1
              !$omp atomic update
              escape_boundary_count(boundary) = escape_boundary_count(boundary) + particles(iparticle)%weight
              !$omp atomic update
              escape_boundary_charge(boundary) = escape_boundary_charge(boundary) + &
                particles(iparticle)%weight * particles(iparticle)%charge
              !$omp atomic update
              total_escape_weight = total_escape_weight + particles(iparticle)%weight
            end if
          end if
        end if
      end if
    end do
    !$omp end parallel do
  end subroutine advance_active_particles

  subroutine accumulate_flux_segment(flux, old_position, particle, dt, periodic_axes)
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(in) :: old_position(3)
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(in) :: dt
    logical, intent(in) :: periodic_axes(3)
    real(dp) :: midpoint(3)
    real(dp) :: displacement(3)
    real(dp) :: solid_volume
    integer :: cell

    if (.not. flux%enabled) return
    midpoint = 0.5_dp * (old_position + particle%position)
    displacement = particle%position - old_position
    call wrap_periodic_point(midpoint, flux%lower, flux%upper, periodic_axes)
    call minimum_image_displacement(displacement, flux%lower, flux%upper, periodic_axes)
    if (.not. point_inside_domain(midpoint, flux%lower, flux%upper)) return
    cell = flux_cell_index(flux, midpoint)
    solid_volume = particle_solid_volume(particle%radius)

    !$omp atomic update
    flux%n_d(cell) = flux%n_d(cell) + particle%weight * dt / flux%cell_volume
    !$omp atomic update
    flux%rho_q(cell) = flux%rho_q(cell) + particle%weight * particle%charge * dt / flux%cell_volume
    !$omp atomic update
    flux%solid_volume_fraction(cell) = flux%solid_volume_fraction(cell) + &
      particle%weight * solid_volume * dt / flux%cell_volume
    !$omp atomic update
    flux%gamma_x(cell) = flux%gamma_x(cell) + particle%weight * displacement(1) / flux%cell_volume
    !$omp atomic update
    flux%gamma_y(cell) = flux%gamma_y(cell) + particle%weight * displacement(2) / flux%cell_volume
    !$omp atomic update
    flux%gamma_z(cell) = flux%gamma_z(cell) + particle%weight * displacement(3) / flux%cell_volume
    !$omp atomic update
    flux%charge_gamma_x(cell) = flux%charge_gamma_x(cell) + particle%weight * particle%charge * displacement(1) / flux%cell_volume
    !$omp atomic update
    flux%charge_gamma_y(cell) = flux%charge_gamma_y(cell) + particle%weight * particle%charge * displacement(2) / flux%cell_volume
    !$omp atomic update
    flux%charge_gamma_z(cell) = flux%charge_gamma_z(cell) + particle%weight * particle%charge * displacement(3) / flux%cell_volume
    !$omp atomic update
    flux%volume_gamma_x(cell) = flux%volume_gamma_x(cell) + particle%weight * solid_volume * displacement(1) / flux%cell_volume
    !$omp atomic update
    flux%volume_gamma_y(cell) = flux%volume_gamma_y(cell) + particle%weight * solid_volume * displacement(2) / flux%cell_volume
    !$omp atomic update
    flux%volume_gamma_z(cell) = flux%volume_gamma_z(cell) + particle%weight * solid_volume * displacement(3) / flux%cell_volume
  end subroutine accumulate_flux_segment

  integer function flux_cell_index(flux, position) result(cell)
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), intent(in) :: position(3)
    integer :: ijk(3)
    integer :: axis

    do axis = 1, 3
      ijk(axis) = int(floor((position(axis) - flux%lower(axis)) / flux%spacing(axis))) + 1
      ijk(axis) = max(1, min(flux%grid_shape(axis), ijk(axis)))
    end do
    cell = ijk(1) + (ijk(2) - 1) * flux%grid_shape(1) + &
      (ijk(3) - 1) * flux%grid_shape(1) * flux%grid_shape(2)
  end function flux_cell_index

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

  real(dp) function particle_solid_volume(radius) result(volume)
    real(dp), intent(in) :: radius
    real(dp), parameter :: pi = acos(-1.0_dp)

    volume = (4.0_dp / 3.0_dp) * pi * radius**3
  end function particle_solid_volume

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

  real(dp) function particle_weight_by_status(particles, particle_count, status) result(weight)
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    integer, intent(in) :: status
    integer :: iparticle

    weight = 0.0_dp
    do iparticle = 1, particle_count
      if (particles(iparticle)%status == status) weight = weight + particles(iparticle)%weight
    end do
  end function particle_weight_by_status

  subroutine write_escape_diagnostics(unit, escape_boundary_count, escape_boundary_charge)
    integer, intent(in) :: unit
    real(dp), intent(in) :: escape_boundary_count(6)
    real(dp), intent(in) :: escape_boundary_charge(6)

    write (unit, "(A,6(ES24.16,','))") "escape_boundary_count=x_min,x_max,y_min,y_max,z_min,z_max,", &
      escape_boundary_count
    write (unit, "(A,6(ES24.16,','))") "escape_boundary_charge=x_min,x_max,y_min,y_max,z_min,z_max,", &
      escape_boundary_charge
  end subroutine write_escape_diagnostics

  subroutine write_flux_csv(path, flux)
    character(len=*), intent(in) :: path
    type(t_FluxAccumulator), intent(in) :: flux
    integer :: unit
    integer :: i
    integer :: j
    integer :: k
    integer :: cell

    open (newunit=unit, file=path, status="replace", action="write")
    write (unit, "(A)") "i,j,k,n_d,rho_q,solid_volume_fraction,Gamma_x,Gamma_y,Gamma_z,Jx,Jy,Jz,Vx,Vy,Vz"
    do k = 1, flux%grid_shape(3)
      do j = 1, flux%grid_shape(2)
        do i = 1, flux%grid_shape(1)
          cell = i + (j - 1) * flux%grid_shape(1) + (k - 1) * flux%grid_shape(1) * flux%grid_shape(2)
          write (unit, "(I0,',',I0,',',I0,12(',',ES24.16))") &
            i, j, k, &
            flux%n_d(cell), flux%rho_q(cell), flux%solid_volume_fraction(cell), &
            flux%gamma_x(cell), flux%gamma_y(cell), flux%gamma_z(cell), &
            flux%charge_gamma_x(cell), flux%charge_gamma_y(cell), flux%charge_gamma_z(cell), &
            flux%volume_gamma_x(cell), flux%volume_gamma_y(cell), flux%volume_gamma_z(cell)
        end do
      end do
    end do
    close (unit)
  end subroutine write_flux_csv

  subroutine write_generated_csv(path, generated_count, generated_charge, generated_volume)
    character(len=*), intent(in) :: path
    real(dp), intent(in) :: generated_count
    real(dp), intent(in) :: generated_charge
    real(dp), intent(in) :: generated_volume
    integer :: unit

    open (newunit=unit, file=path, status="replace", action="write")
    write (unit, "(A)") "source_id,generated_count,generated_flux,generated_charge,"// &
      "generated_charge_flux,generated_volume,generated_volume_flux"
    write (unit, "(I0,6(',',ES24.16))") 0, generated_count, generated_count, generated_charge, &
      generated_charge, generated_volume, generated_volume
    close (unit)
  end subroutine write_generated_csv

  subroutine write_accumulation_csv(path, domain_lower, domain_upper, impact_count, impact_charge, impact_volume)
    character(len=*), intent(in) :: path
    real(dp), intent(in) :: domain_lower(3)
    real(dp), intent(in) :: domain_upper(3)
    real(dp), intent(in) :: impact_count(6)
    real(dp), intent(in) :: impact_charge(6)
    real(dp), intent(in) :: impact_volume(6)
    integer :: unit
    integer :: face
    real(dp) :: area

    open (newunit=unit, file=path, status="replace", action="write")
    write (unit, "(A)") "face_id,face_name,impact_count,impact_flux,impact_charge,"// &
      "impact_charge_flux,impact_volume,impact_volume_flux,sticking_count,sticking_flux,"// &
      "sticking_charge,sticking_charge_flux,sticking_volume,sticking_volume_flux"
    do face = 1, 6
      area = boundary_area(domain_lower, domain_upper, face)
      write (unit, "(I0,',',A,12(',',ES24.16))") &
        face, boundary_name(face), &
        impact_count(face), impact_count(face) / area, &
        impact_charge(face), impact_charge(face) / area, &
        impact_volume(face), impact_volume(face) / area, &
        impact_count(face), impact_count(face) / area, &
        impact_charge(face), impact_charge(face) / area, &
        impact_volume(face), impact_volume(face) / area
    end do
    close (unit)
  end subroutine write_accumulation_csv

  real(dp) function boundary_area(domain_lower, domain_upper, face) result(area)
    real(dp), intent(in) :: domain_lower(3)
    real(dp), intent(in) :: domain_upper(3)
    integer, intent(in) :: face
    real(dp) :: span(3)

    span = max(domain_upper - domain_lower, tiny(1.0_dp))
    select case (face)
    case (1, 2)
      area = span(2) * span(3)
    case (3, 4)
      area = span(1) * span(3)
    case default
      area = span(1) * span(2)
    end select
  end function boundary_area

  character(len=5) function boundary_name(face) result(name)
    integer, intent(in) :: face

    select case (face)
    case (1)
      name = "x_min"
    case (2)
      name = "x_max"
    case (3)
      name = "y_min"
    case (4)
      name = "y_max"
    case (5)
      name = "z_min"
    case default
      name = "z_max"
    end select
  end function boundary_name

  subroutine write_trajectory_snapshot(unit, particles, particle_count, step, time)
    integer, intent(in) :: unit
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    integer, intent(in) :: step
    real(dp), intent(in) :: time
    integer :: iparticle

    do iparticle = 1, particle_count
      write (unit, "(I0,',',I0,',',ES24.16,8(',',ES24.16),',',I0)") &
        particles(iparticle)%id, step, time, &
        particles(iparticle)%position(1), particles(iparticle)%position(2), particles(iparticle)%position(3), &
        particles(iparticle)%velocity(1), particles(iparticle)%velocity(2), particles(iparticle)%velocity(3), &
        particles(iparticle)%charge, particles(iparticle)%weight, particles(iparticle)%status
    end do
  end subroutine write_trajectory_snapshot

  subroutine ensure_output_directory(directory)
    character(len=*), intent(in) :: directory
    character(len=512) :: command

    command = 'mkdir -p "'//trim(directory)//'"'
    call execute_command_line(trim(command))
  end subroutine ensure_output_directory
end module drift_simulator
