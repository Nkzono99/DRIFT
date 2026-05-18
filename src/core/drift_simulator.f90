module drift_simulator
  use drift_config, only: t_DriftConfig
  use drift_field, only: t_UniformField
  use drift_integrator, only: advance_uniform_particle, advance_uniform_particle_with_gravity, cross_product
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
    integer :: nsize = 1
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

  type :: t_LaunchTable
    logical :: enabled = .false.
    integer :: count = 0
    integer :: cursor = 1
    integer :: stride = 1
    real(dp), allocatable :: position(:, :)
    real(dp), allocatable :: velocity(:, :)
    real(dp), allocatable :: radius(:)
    real(dp), allocatable :: mass(:)
    real(dp), allocatable :: charge(:)
    real(dp), allocatable :: weight_rate(:)
    integer, allocatable :: source_face(:)
    integer, allocatable :: size_bin(:)
  end type t_LaunchTable

  type :: t_FieldGrid
    logical :: enabled = .false.
    integer :: shape(3) = [0, 0, 0]
    real(dp) :: lower(3) = 0.0_dp
    real(dp) :: spacing(3) = 1.0_dp
    real(dp), allocatable :: electric_x(:)
    real(dp), allocatable :: electric_y(:)
    real(dp), allocatable :: electric_z(:)
  end type t_FieldGrid

  type :: t_ChargingTable
    logical :: enabled = .false.
    integer :: shape(3) = [0, 0, 0]
    integer :: nsize = 0
    real(dp) :: lower(3) = 0.0_dp
    real(dp) :: spacing(3) = 1.0_dp
    real(dp), allocatable :: q_eq(:)
    real(dp), allocatable :: psi_eq(:)
    real(dp), allocatable :: tau_q(:)
  end type t_ChargingTable

  type :: t_SurfaceMesh
    logical :: enabled = .false.
    integer :: nfaces = 0
    integer :: nsize = 1
    integer, allocatable :: face_id(:)
    real(dp), allocatable :: triangle(:, :, :)
    real(dp), allocatable :: face_area(:)
    real(dp), allocatable :: face_normal(:, :)
    real(dp), allocatable :: surface_charge_density(:)
    integer, allocatable :: illumination_flag(:)
    real(dp), allocatable :: solar_incidence_angle(:)
    real(dp), allocatable :: impact_count(:, :)
    real(dp), allocatable :: impact_charge(:, :)
    real(dp), allocatable :: impact_volume(:, :)
    real(dp), allocatable :: impact_speed(:, :)
    real(dp), allocatable :: source_to_sink(:, :)
  end type t_SurfaceMesh

  type :: t_GenerationAccumulator
    integer :: count = 0
    integer :: capacity = 0
    integer, allocatable :: source_face(:)
    integer, allocatable :: size_bin(:)
    real(dp), allocatable :: generated_count(:)
    real(dp), allocatable :: generated_charge(:)
    real(dp), allocatable :: generated_volume(:)
  end type t_GenerationAccumulator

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
    integer :: mpi_rank
    integer :: mpi_world_size
    integer :: local_macro_particles_per_step
    integer :: step
    integer :: trajectory_unit
    integer :: diagnostics_unit
    integer :: generated_this_step
    integer :: old_particle_count
    integer :: iparticle
    real(dp) :: particle_weight
    real(dp) :: total_generated_weight
    real(dp) :: total_active_weight
    real(dp) :: total_escape_weight
    real(dp) :: total_impact_weight
    real(dp) :: generated_charge
    real(dp) :: generated_volume
    real(dp) :: step_generated_charge
    real(dp) :: step_generated_volume
    real(dp) :: step_generated_weight
    real(dp) :: escape_boundary_count(6)
    real(dp) :: escape_boundary_charge(6)
    real(dp) :: impact_boundary_count(6)
    real(dp) :: impact_boundary_charge(6)
    real(dp) :: impact_boundary_volume(6)
    real(dp) :: mean_flight_time
    real(dp) :: mean_flight_distance
    real(dp) :: mean_charge
    real(dp) :: mean_velocity
    type(t_FluxAccumulator) :: flux
    type(t_LaunchTable) :: launch_table
    type(t_FieldGrid) :: field_grid
    type(t_ChargingTable) :: charging_table
    type(t_SurfaceMesh) :: surface_mesh
    type(t_GenerationAccumulator) :: generation
    character(len=512) :: trajectory_path
    character(len=512) :: diagnostics_path
    character(len=512) :: flux_path
    character(len=512) :: generated_path
    character(len=512) :: accumulation_path
    character(len=512) :: source_sink_path
    character(len=512) :: output_directory
    logical :: mpi_split_enabled
    integer :: size_bin_count

    field = t_UniformField(electric=config%electric_field, magnetic=config%magnetic_field)
    call resolve_parallel_runtime(config, mpi_rank, mpi_world_size, mpi_split_enabled)
    local_macro_particles_per_step = local_macro_count(config%macro_particles_per_step, mpi_rank, mpi_world_size, mpi_split_enabled)
    call effective_output_directory(config%output_directory, mpi_rank, mpi_world_size, mpi_split_enabled, output_directory)
    call initialize_random_seed(config%random_seed + 7919 * mpi_rank)
    call read_launch_table(trim(config%source_launch_table), launch_table)
    call configure_launch_table_parallel(launch_table, mpi_rank, mpi_world_size, mpi_split_enabled)
    call read_field_grid(trim(config%field_table), field_grid)
    call read_charging_table(trim(config%charging_table), charging_table)
    size_bin_count = configured_size_bin_count(config, launch_table)
    call read_surface_mesh(trim(config%collision_surface_table), surface_mesh, size_bin_count)
    call initialize_flux_accumulator(flux, config, size_bin_count)
    max_particles = configured_max_particles(config, launch_table, local_macro_particles_per_step)
    allocate (particles(max_particles))
    particle_count = 0
    next_particle_id = mpi_rank * max_particles + 1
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

    call ensure_output_directory(trim(output_directory))
    trajectory_path = trim(output_directory)//"/dust_trajectories.csv"
    diagnostics_path = trim(output_directory)//"/drift_diagnostics.txt"
    flux_path = trim(output_directory)//"/dust_flux.csv"
    generated_path = trim(output_directory)//"/generated_dust.csv"
    accumulation_path = trim(output_directory)//"/accumulation_map.csv"
    source_sink_path = trim(output_directory)//"/source_to_sink_matrix.csv"
    open (newunit=trajectory_unit, file=trim(trajectory_path), status="replace", action="write")
    write (trajectory_unit, "(A)") "particle_id,step,t,x,y,z,vx,vy,vz,Q,psi,cell_id,weight,radius,mass,"// &
      "source_time,source_face,size_bin,status"

    do step = 0, config%max_steps
      old_particle_count = particle_count
      call inject_particles( &
        config, launch_table, particles, particle_count, next_particle_id, step, generated_this_step, &
        local_macro_particles_per_step, particle_weight, step_generated_weight, step_generated_charge, step_generated_volume &
      )
      if (generated_this_step > 0) then
        total_generated_weight = total_generated_weight + step_generated_weight
        generated_charge = generated_charge + step_generated_charge
        generated_volume = generated_volume + step_generated_volume
        do iparticle = old_particle_count + 1, particle_count
          call accumulate_generation(generation, particles(iparticle))
        end do
      end if

      if (mod(step, max(1, config%output_interval)) == 0) then
        call write_trajectory_snapshot(trajectory_unit, particles, particle_count, step, real(step, dp) * config%dt, flux)
      end if
      if (step == config%max_steps) exit

      call advance_active_particles( &
        particles, particle_count, field, config%gravity, config%dt, config%particle_parallel, &
        field_grid, charging_table, trim(config%charging_mode), surface_mesh, &
        config%photoemission_explicit_charging, config%photoemission_current_density, config%force_electrostatic, &
        config%force_polarization, config%polarization_factor, config%polarization_step, &
        config%force_image, config%image_force_factor, config%image_force_min_distance, &
        config%force_ion_drag, config%ion_drag_velocity, config%ion_drag_density, &
        config%ion_drag_ion_mass, config%ion_drag_coefficient, config%ion_drag_thermal_speed, &
        config%force_near_surface, config%near_surface_factor, config%near_surface_debye_length, &
        config%near_surface_cutoff_distance, &
        config%domain_configured, config%domain_lower, config%domain_upper, config%periodic_axes, &
        escape_boundary_count, escape_boundary_charge, total_escape_weight, &
        impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, &
        trim(config%collision_mode), flux &
      )
    end do

    close (trajectory_unit)
    if (flux%enabled) call write_flux_csv(trim(flux_path), flux)
    call write_generated_csv(trim(generated_path), generation, surface_mesh)
    if (surface_mesh%enabled) then
      call write_surface_accumulation_csv(trim(accumulation_path), surface_mesh)
      call write_surface_source_sink_csv(trim(source_sink_path), surface_mesh)
    else if (config%domain_configured) then
      call write_accumulation_csv( &
      trim(accumulation_path), config%domain_lower, config%domain_upper, &
      impact_boundary_count, impact_boundary_charge, impact_boundary_volume &
      )
    end if
    total_active_weight = particle_weight_by_status(particles, particle_count, 0)
    call particle_weighted_means( &
      particles, particle_count, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity &
    )
    open (newunit=diagnostics_unit, file=trim(diagnostics_path), status="replace", action="write")
    write (diagnostics_unit, "(A,I0)") "particle_count=", particle_count
    write (diagnostics_unit, "(A,I0)") "mpi_rank=", mpi_rank
    write (diagnostics_unit, "(A,I0)") "mpi_world_size=", mpi_world_size
    write (diagnostics_unit, "(A,I0)") "local_macro_particles_per_step=", local_macro_particles_per_step
    write (diagnostics_unit, "(A,ES24.16)") "total_generated_weight=", total_generated_weight
    write (diagnostics_unit, "(A,ES24.16)") "total_emission_rate=", total_generated_weight
    write (diagnostics_unit, "(A,ES24.16)") "total_impact_rate=", total_impact_weight
    write (diagnostics_unit, "(A,ES24.16)") "total_escape_rate=", total_escape_weight
    write (diagnostics_unit, "(A,ES24.16)") "active_rate=", total_active_weight
    write (diagnostics_unit, "(A,ES24.16)") "particle_conservation_error=", &
      total_generated_weight - total_impact_weight - total_escape_weight - total_active_weight
    write (diagnostics_unit, "(A,ES24.16)") "mean_flight_time=", mean_flight_time
    write (diagnostics_unit, "(A,ES24.16)") "mean_flight_distance=", mean_flight_distance
    write (diagnostics_unit, "(A,ES24.16)") "mean_charge=", mean_charge
    write (diagnostics_unit, "(A,ES24.16)") "mean_velocity=", mean_velocity
    call write_escape_diagnostics(diagnostics_unit, escape_boundary_count, escape_boundary_charge)
    write (diagnostics_unit, "(A,I0)") "max_steps=", config%max_steps
    write (diagnostics_unit, "(A,ES24.16)") "dt=", config%dt
    close (diagnostics_unit)
  end subroutine run_configured_simulation

  subroutine initialize_flux_accumulator(flux, config, nsize)
    type(t_FluxAccumulator), intent(inout) :: flux
    type(t_DriftConfig), intent(in) :: config
    integer, intent(in) :: nsize
    integer :: ncell

    flux%enabled = config%domain_configured .and. all(config%domain_upper > config%domain_lower)
    if (.not. flux%enabled) return

    flux%grid_shape = max(1, config%flux_grid_shape)
    flux%nsize = max(1, nsize)
    flux%lower = config%domain_lower
    flux%upper = config%domain_upper
    flux%spacing = (flux%upper - flux%lower) / real(flux%grid_shape, dp)
    flux%cell_volume = max(product(flux%spacing), tiny(1.0_dp))
    ncell = product(flux%grid_shape) * flux%nsize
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

  integer function configured_max_particles(config, launch_table, local_macro_particles_per_step) result(max_particles)
    type(t_DriftConfig), intent(in) :: config
    type(t_LaunchTable), intent(in) :: launch_table
    integer, intent(in) :: local_macro_particles_per_step
    integer :: end_step
    integer :: source_steps

    end_step = config%source_end_step
    if (end_step < 0) end_step = config%max_steps
    source_steps = max(0, end_step - config%source_start_step + 1)
    max_particles = max(1, local_macro_particles_per_step * source_steps)
    if (launch_table%enabled .and. .not. config%source_launch_table_repeat) then
      max_particles = max(1, min(max_particles, launch_table%count))
    end if
  end function configured_max_particles

  integer function configured_size_bin_count(config, launch_table) result(nsize)
    type(t_DriftConfig), intent(in) :: config
    type(t_LaunchTable), intent(in) :: launch_table

    nsize = 1
    if (allocated(config%dust_radius_bins)) nsize = max(nsize, size(config%dust_radius_bins))
    if (allocated(config%dust_size_weights)) nsize = max(nsize, size(config%dust_size_weights))
    if (launch_table%enabled .and. launch_table%count > 0) then
      nsize = max(nsize, maxval(launch_table%size_bin(1:launch_table%count)) + 1)
    end if
  end function configured_size_bin_count

  subroutine resolve_parallel_runtime(config, rank, world_size, split_enabled)
    type(t_DriftConfig), intent(in) :: config
    integer, intent(out) :: rank
    integer, intent(out) :: world_size
    logical, intent(out) :: split_enabled

    rank = config%parallel_rank
    if (rank < 0) then
      call read_first_env_integer(rank, [ &
        character(len=32) :: "OMPI_COMM_WORLD_RANK", "PMI_RANK", "SLURM_PROCID", "MV2_COMM_WORLD_RANK" &
      ])
    end if
    world_size = config%parallel_world_size
    if (world_size <= 0) then
      call read_first_env_integer(world_size, [ &
        character(len=32) :: "OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "SLURM_NTASKS", "MV2_COMM_WORLD_SIZE" &
      ])
    end if
    if (rank < 0) rank = 0
    if (world_size <= 0) world_size = 1
    if (rank >= world_size) rank = modulo(rank, world_size)
    split_enabled = config%mpi_particle_split .and. world_size > 1
  end subroutine resolve_parallel_runtime

  subroutine read_first_env_integer(value, names)
    integer, intent(inout) :: value
    character(len=*), intent(in) :: names(:)
    integer :: i
    logical :: found

    do i = 1, size(names)
      call read_env_integer(trim(names(i)), value, found)
      if (found) return
    end do
  end subroutine read_first_env_integer

  subroutine read_env_integer(name, value, found)
    character(len=*), intent(in) :: name
    integer, intent(inout) :: value
    logical, intent(out) :: found
    character(len=64) :: text
    integer :: status
    integer :: ios
    integer :: parsed_value

    found = .false.
    call get_environment_variable(trim(name), text, status=status)
    if (status /= 0 .or. len_trim(text) == 0) return
    read (text, *, iostat=ios) parsed_value
    if (ios == 0) then
      value = parsed_value
      found = .true.
    end if
  end subroutine read_env_integer

  integer function local_macro_count(global_count, rank, world_size, split_enabled) result(count)
    integer, intent(in) :: global_count
    integer, intent(in) :: rank
    integer, intent(in) :: world_size
    logical, intent(in) :: split_enabled

    if (.not. split_enabled .or. world_size <= 1) then
      count = global_count
    else
      count = global_count / world_size
      if (rank < mod(global_count, world_size)) count = count + 1
    end if
  end function local_macro_count

  subroutine effective_output_directory(base_directory, rank, world_size, split_enabled, output_directory)
    character(len=*), intent(in) :: base_directory
    integer, intent(in) :: rank
    integer, intent(in) :: world_size
    logical, intent(in) :: split_enabled
    character(len=*), intent(out) :: output_directory
    character(len=32) :: rank_name

    if (split_enabled .and. world_size > 1) then
      write (rank_name, '("rank_", I6.6)') rank
      output_directory = trim(base_directory)//"/"//trim(rank_name)
    else
      output_directory = trim(base_directory)
    end if
  end subroutine effective_output_directory

  subroutine configure_launch_table_parallel(table, rank, world_size, split_enabled)
    type(t_LaunchTable), intent(inout) :: table
    integer, intent(in) :: rank
    integer, intent(in) :: world_size
    logical, intent(in) :: split_enabled

    table%cursor = 1
    table%stride = 1
    if (.not. table%enabled) return
    if (split_enabled .and. world_size > 1) then
      table%cursor = rank + 1
      table%stride = world_size
    end if
  end subroutine configure_launch_table_parallel

  subroutine inject_particles( &
      config, launch_table, particles, particle_count, next_particle_id, step, generated_count, &
      local_macro_particles_per_step, particle_weight, generated_weight, generated_charge, generated_volume &
  )
    type(t_DriftConfig), intent(in) :: config
    type(t_LaunchTable), intent(inout) :: launch_table
    type(t_DustParticle), intent(inout) :: particles(:)
    integer, intent(inout) :: particle_count
    integer, intent(inout) :: next_particle_id
    integer, intent(in) :: step
    integer, intent(out) :: generated_count
    integer, intent(in) :: local_macro_particles_per_step
    real(dp), intent(out) :: particle_weight
    real(dp), intent(out) :: generated_weight
    real(dp), intent(out) :: generated_charge
    real(dp), intent(out) :: generated_volume
    integer :: i
    integer :: end_step
    real(dp) :: radius
    real(dp) :: mass

    generated_count = 0
    particle_weight = 0.0_dp
    generated_weight = 0.0_dp
    generated_charge = 0.0_dp
    generated_volume = 0.0_dp
    if (config%macro_particles_per_step <= 0 .or. local_macro_particles_per_step <= 0) return
    if (config%source_flux <= 0.0_dp .and. .not. launch_table%enabled) return
    if (step < config%source_start_step) return
    end_step = config%source_end_step
    if (end_step < 0) end_step = config%max_steps
    if (step > end_step) return

    particle_weight = config%source_flux * config%dt / real(config%macro_particles_per_step, dp)
    do i = 1, local_macro_particles_per_step
      if (particle_count >= size(particles)) exit
      particle_count = particle_count + 1
      if (launch_table%enabled) then
        call fill_particle_from_launch_table(config, launch_table, particles(particle_count), particle_weight)
        if (particle_weight < 0.0_dp) then
          particle_count = particle_count - 1
          exit
        end if
      else
        radius = sample_particle_radius(config)
        mass = particle_mass_for_radius(config, radius)
        particles(particle_count)%position = config%source_position
        particles(particle_count)%velocity = config%source_velocity
        particles(particle_count)%radius = radius
        particles(particle_count)%mass = mass
        particles(particle_count)%charge = config%dust_charge
        particles(particle_count)%source_face = 0
        particles(particle_count)%size_bin = 0
        particle_weight = config%source_flux * config%dt / real(config%macro_particles_per_step, dp)
      end if
      particles(particle_count)%id = next_particle_id
      particles(particle_count)%weight = particle_weight
      particles(particle_count)%source_time = real(step, dp) * config%dt
      particles(particle_count)%flight_time = 0.0_dp
      particles(particle_count)%flight_distance = 0.0_dp
      particles(particle_count)%status = 0
      generated_weight = generated_weight + particle_weight
      generated_charge = generated_charge + particle_weight * particles(particle_count)%charge
      generated_volume = generated_volume + particle_weight * particle_solid_volume(particles(particle_count)%radius)
      next_particle_id = next_particle_id + 1
      generated_count = generated_count + 1
    end do
  end subroutine inject_particles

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

  subroutine fill_particle_from_launch_table(config, table, particle, particle_weight)
    type(t_DriftConfig), intent(in) :: config
    type(t_LaunchTable), intent(inout) :: table
    type(t_DustParticle), intent(inout) :: particle
    real(dp), intent(out) :: particle_weight
    integer :: row

    particle_weight = -1.0_dp
    if (.not. table%enabled) return
    if (table%cursor > table%count) then
      if (config%source_launch_table_repeat) then
        do while (table%cursor > table%count)
          table%cursor = table%cursor - table%count
        end do
      else
        return
      end if
    end if

    row = table%cursor
    table%cursor = table%cursor + max(1, table%stride)
    particle%position = table%position(:, row)
    particle%velocity = table%velocity(:, row)
    particle%radius = table%radius(row)
    particle%mass = table%mass(row)
    if (particle%mass <= 0.0_dp) particle%mass = particle_mass_for_radius(config, particle%radius)
    particle%charge = table%charge(row)
    particle%source_face = table%source_face(row)
    particle%size_bin = table%size_bin(row)

    particle_weight = table%weight_rate(row) * config%dt
    if (particle_weight <= 0.0_dp .and. config%source_flux > 0.0_dp) then
      particle_weight = config%source_flux * config%dt / real(max(1, config%macro_particles_per_step), dp)
    end if
    if (particle_weight <= 0.0_dp) particle_weight = 1.0_dp
  end subroutine fill_particle_from_launch_table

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

  subroutine initialize_random_seed(seed)
    integer, intent(in) :: seed
    integer, allocatable :: seed_values(:)
    integer :: n
    integer :: i

    call random_seed(size=n)
    allocate (seed_values(n))
    do i = 1, n
      seed_values(i) = max(1, mod(seed + 104729 * i, 2147483647))
    end do
    call random_seed(put=seed_values)
  end subroutine initialize_random_seed

  real(dp) function sample_particle_radius(config) result(radius)
    type(t_DriftConfig), intent(in) :: config
    integer :: bin
    real(dp) :: u
    real(dp) :: lower
    real(dp) :: upper

    if (allocated(config%dust_radius_edges) .and. size(config%dust_radius_edges) >= 2 .and. &
        trim(config%dust_radius_sampling) /= "bin_center") then
      bin = sample_radius_bin(config, size(config%dust_radius_edges) - 1)
      lower = config%dust_radius_edges(bin)
      upper = config%dust_radius_edges(bin + 1)
      if (lower <= 0.0_dp .or. upper <= lower) error stop "dust.radius_edges must be positive and increasing"
      call random_number(u)
      if (trim(config%dust_radius_sampling) == "log_uniform") then
        radius = exp(log(lower) + u * (log(upper) - log(lower)))
      else if (trim(config%dust_radius_sampling) == "uniform") then
        radius = lower + u * (upper - lower)
      else
        error stop "dust.radius_sampling must be bin_center, uniform, or log_uniform"
      end if
      return
    end if

    if (allocated(config%dust_radius_bins) .and. size(config%dust_radius_bins) > 0) then
      bin = sample_radius_bin(config, size(config%dust_radius_bins))
      radius = config%dust_radius_bins(bin)
    else
      radius = config%dust_radius
    end if
  end function sample_particle_radius

  integer function sample_radius_bin(config, nbin) result(bin)
    type(t_DriftConfig), intent(in) :: config
    integer, intent(in) :: nbin
    real(dp) :: total
    real(dp) :: threshold
    real(dp) :: running
    integer :: i

    if (nbin <= 1) then
      bin = 1
      return
    end if

    if (allocated(config%dust_size_weights) .and. size(config%dust_size_weights) == nbin .and. &
        all(config%dust_size_weights >= 0.0_dp) .and. sum(config%dust_size_weights) > 0.0_dp) then
      total = sum(config%dust_size_weights)
      call random_number(threshold)
      threshold = threshold * total
      running = 0.0_dp
      do i = 1, nbin
        running = running + config%dust_size_weights(i)
        if (threshold <= running) then
          bin = i
          return
        end if
      end do
      bin = nbin
      return
    end if

    call random_number(threshold)
    bin = min(nbin, int(threshold * real(nbin, dp)) + 1)
  end function sample_radius_bin

  real(dp) function particle_mass_for_radius(config, radius) result(mass)
    type(t_DriftConfig), intent(in) :: config
    real(dp), intent(in) :: radius

    if (config%dust_density > 0.0_dp) then
      mass = config%dust_density * particle_solid_volume(radius)
    else
      mass = config%dust_mass
    end if
  end function particle_mass_for_radius

  subroutine accumulate_generation(generation, particle)
    type(t_GenerationAccumulator), intent(inout) :: generation
    type(t_DustParticle), intent(in) :: particle
    integer :: entry

    entry = generation_entry(generation, particle%source_face, particle%size_bin)
    generation%generated_count(entry) = generation%generated_count(entry) + particle%weight
    generation%generated_charge(entry) = generation%generated_charge(entry) + particle%weight * particle%charge
    generation%generated_volume(entry) = generation%generated_volume(entry) + &
      particle%weight * particle_solid_volume(particle%radius)
  end subroutine accumulate_generation

  integer function generation_entry(generation, source_face, size_bin) result(entry)
    type(t_GenerationAccumulator), intent(inout) :: generation
    integer, intent(in) :: source_face
    integer, intent(in) :: size_bin
    integer :: i

    do i = 1, generation%count
      if (generation%source_face(i) == source_face .and. generation%size_bin(i) == size_bin) then
        entry = i
        return
      end if
    end do

    if (generation%count >= generation%capacity) call grow_generation(generation)
    generation%count = generation%count + 1
    entry = generation%count
    generation%source_face(entry) = source_face
    generation%size_bin(entry) = size_bin
    generation%generated_count(entry) = 0.0_dp
    generation%generated_charge(entry) = 0.0_dp
    generation%generated_volume(entry) = 0.0_dp
  end function generation_entry

  subroutine grow_generation(generation)
    type(t_GenerationAccumulator), intent(inout) :: generation
    type(t_GenerationAccumulator) :: old
    integer :: new_capacity

    old = generation
    new_capacity = max(4, 2 * generation%capacity)
    if (allocated(generation%source_face)) deallocate ( &
      generation%source_face, generation%size_bin, generation%generated_count, &
      generation%generated_charge, generation%generated_volume &
    )
    allocate ( &
      generation%source_face(new_capacity), generation%size_bin(new_capacity), &
      generation%generated_count(new_capacity), generation%generated_charge(new_capacity), &
      generation%generated_volume(new_capacity) &
    )
    generation%source_face = 0
    generation%size_bin = 0
    generation%generated_count = 0.0_dp
    generation%generated_charge = 0.0_dp
    generation%generated_volume = 0.0_dp
    if (old%count > 0) then
      generation%source_face(1:old%count) = old%source_face(1:old%count)
      generation%size_bin(1:old%count) = old%size_bin(1:old%count)
      generation%generated_count(1:old%count) = old%generated_count(1:old%count)
      generation%generated_charge(1:old%count) = old%generated_charge(1:old%count)
      generation%generated_volume(1:old%count) = old%generated_volume(1:old%count)
    end if
    generation%count = old%count
    generation%capacity = new_capacity
  end subroutine grow_generation

  subroutine advance_active_particles( &
    particles, particle_count, field, gravity, dt, particle_parallel, &
    field_grid, charging_table, charging_mode, surface_mesh, &
    explicit_photoemission, photoemission_current_density, electrostatic_enabled, &
    polarization_enabled, polarization_factor, polarization_step, &
    image_enabled, image_factor, image_min_distance, &
    ion_drag_enabled, ion_drag_velocity, ion_drag_density, ion_drag_ion_mass, &
    ion_drag_coefficient, ion_drag_thermal_speed, &
    near_surface_enabled, near_surface_factor, near_surface_debye_length, near_surface_cutoff_distance, &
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
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_ChargingTable), intent(in) :: charging_table
    character(len=*), intent(in) :: charging_mode
    type(t_SurfaceMesh), intent(inout) :: surface_mesh
    logical, intent(in) :: explicit_photoemission
    real(dp), intent(in) :: photoemission_current_density
    logical, intent(in) :: electrostatic_enabled
    logical, intent(in) :: polarization_enabled
    real(dp), intent(in) :: polarization_factor
    real(dp), intent(in) :: polarization_step
    logical, intent(in) :: image_enabled
    real(dp), intent(in) :: image_factor
    real(dp), intent(in) :: image_min_distance
    logical, intent(in) :: ion_drag_enabled
    real(dp), intent(in) :: ion_drag_velocity(3)
    real(dp), intent(in) :: ion_drag_density
    real(dp), intent(in) :: ion_drag_ion_mass
    real(dp), intent(in) :: ion_drag_coefficient
    real(dp), intent(in) :: ion_drag_thermal_speed
    logical, intent(in) :: near_surface_enabled
    real(dp), intent(in) :: near_surface_factor
    real(dp), intent(in) :: near_surface_debye_length
    real(dp), intent(in) :: near_surface_cutoff_distance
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
    integer :: hit_face
    real(dp) :: old_position(3)
    real(dp) :: hit_position(3)
    real(dp) :: segment_length
    real(dp) :: segment_dt

    !$omp parallel do default(none) &
    !$omp& shared(particles, particle_count, field, gravity, dt, particle_parallel, field_grid, charging_table, &
    !$omp& charging_mode, surface_mesh, explicit_photoemission, photoemission_current_density, &
    !$omp& electrostatic_enabled, domain_configured, domain_lower, &
    !$omp& polarization_enabled, polarization_factor, polarization_step, &
    !$omp& image_enabled, image_factor, image_min_distance, &
    !$omp& ion_drag_enabled, ion_drag_velocity, ion_drag_density, ion_drag_ion_mass, &
    !$omp& ion_drag_coefficient, ion_drag_thermal_speed, &
    !$omp& near_surface_enabled, near_surface_factor, near_surface_debye_length, near_surface_cutoff_distance, &
    !$omp& domain_upper, periodic_axes, escape_boundary_count, escape_boundary_charge, total_escape_weight, &
    !$omp& impact_boundary_count, impact_boundary_charge, impact_boundary_volume, total_impact_weight, &
    !$omp& collision_mode, flux) &
    !$omp& private(iparticle, boundary, hit_face, old_position, hit_position, segment_length, segment_dt) if(particle_parallel)
    do iparticle = 1, particle_count
      if (particles(iparticle)%status == 0) then
        old_position = particles(iparticle)%position
        call update_particle_charge( &
          particles(iparticle), charging_table, charging_mode, surface_mesh, &
          explicit_photoemission, photoemission_current_density, dt &
        )
        call advance_particle_with_runtime_field( &
          particles(iparticle), field, field_grid, surface_mesh, gravity, dt, electrostatic_enabled, &
          polarization_enabled, polarization_factor, polarization_step, &
          image_enabled, image_factor, image_min_distance, &
          ion_drag_enabled, ion_drag_velocity, ion_drag_density, ion_drag_ion_mass, &
          ion_drag_coefficient, ion_drag_thermal_speed, &
          near_surface_enabled, near_surface_factor, near_surface_debye_length, near_surface_cutoff_distance &
        )
        if (surface_mesh%enabled) then
          call first_surface_intersection( &
            surface_mesh, old_position, particles(iparticle)%position, hit_face, hit_position, segment_dt &
          )
          if (hit_face > 0) then
            particles(iparticle)%position = hit_position
            segment_length = vector_norm(hit_position - old_position)
            segment_dt = max(0.0_dp, min(1.0_dp, segment_dt)) * dt
            particles(iparticle)%flight_time = particles(iparticle)%flight_time + segment_dt
            particles(iparticle)%flight_distance = particles(iparticle)%flight_distance + segment_length
            call accumulate_flux_segment(flux, old_position, particles(iparticle), segment_dt, periodic_axes)
            particles(iparticle)%status = 2
            call accumulate_surface_impact(surface_mesh, hit_face, particles(iparticle), total_impact_weight)
            cycle
          end if
        end if
        segment_length = vector_norm(particles(iparticle)%position - old_position)
        particles(iparticle)%flight_time = particles(iparticle)%flight_time + dt
        particles(iparticle)%flight_distance = particles(iparticle)%flight_distance + segment_length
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

  subroutine update_particle_charge( &
      particle, charging_table, charging_mode, surface, explicit_photoemission, current_density, dt &
  )
    type(t_DustParticle), intent(inout) :: particle
    type(t_ChargingTable), intent(in) :: charging_table
    character(len=*), intent(in) :: charging_mode
    type(t_SurfaceMesh), intent(in) :: surface
    logical, intent(in) :: explicit_photoemission
    real(dp), intent(in) :: current_density
    real(dp), intent(in) :: dt
    real(dp) :: q_eq
    real(dp) :: tau_q
    character(len=32) :: mode

    mode = trim(charging_mode)
    if (charging_table%enabled) then
      call charging_values_at(charging_table, particle%position, particle%size_bin, q_eq, tau_q)
      if (mode == "equilibrium") then
        particle%charge = q_eq
      else if (mode == "relaxation") then
        if (tau_q <= 0.0_dp) then
          particle%charge = q_eq
        else
          particle%charge = q_eq + (particle%charge - q_eq) * exp(-max(0.0_dp, dt) / tau_q)
        end if
      end if
    end if
    if (explicit_photoemission) then
      particle%charge = particle%charge + photoelectron_charge_increment(surface, particle, current_density, dt)
    end if
  end subroutine update_particle_charge

  real(dp) function photoelectron_charge_increment(surface, particle, current_density, dt) result(dq)
    type(t_SurfaceMesh), intent(in) :: surface
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(in) :: current_density
    real(dp), intent(in) :: dt
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp) :: projected_area
    real(dp) :: cosine
    integer :: face

    dq = 0.0_dp
    if (current_density == 0.0_dp .or. dt <= 0.0_dp .or. particle%radius <= 0.0_dp) return
    cosine = 1.0_dp
    if (surface%enabled) then
      face = surface_index_for_source(surface, particle%source_face)
      if (face <= 0) return
      if (surface%illumination_flag(face) == 0) return
      cosine = max(0.0_dp, cos(surface%solar_incidence_angle(face)))
    end if
    projected_area = pi * particle%radius**2 * cosine
    dq = dt * current_density * projected_area
  end function photoelectron_charge_increment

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

  subroutine accumulate_surface_impact(surface, hit_face, particle, total_impact_weight)
    type(t_SurfaceMesh), intent(inout) :: surface
    integer, intent(in) :: hit_face
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(inout) :: total_impact_weight
    integer :: size_index
    integer :: source_index
    real(dp) :: speed

    size_index = surface_size_index(surface, particle%size_bin)
    source_index = surface_index_for_source(surface, particle%source_face)
    speed = sqrt(dot_product(particle%velocity, particle%velocity))
    !$omp atomic update
    surface%impact_count(hit_face, size_index) = surface%impact_count(hit_face, size_index) + particle%weight
    !$omp atomic update
    surface%impact_charge(hit_face, size_index) = surface%impact_charge(hit_face, size_index) + &
      particle%weight * particle%charge
    !$omp atomic update
    surface%impact_volume(hit_face, size_index) = surface%impact_volume(hit_face, size_index) + &
      particle%weight * particle_solid_volume(particle%radius)
    !$omp atomic update
    surface%impact_speed(hit_face, size_index) = surface%impact_speed(hit_face, size_index) + &
      particle%weight * speed
    if (source_index > 0) then
      !$omp atomic update
      surface%source_to_sink(source_index, hit_face) = surface%source_to_sink(source_index, hit_face) + particle%weight
    end if
    !$omp atomic update
    total_impact_weight = total_impact_weight + particle%weight
  end subroutine accumulate_surface_impact

  integer function surface_size_index(surface, size_bin) result(index)
    type(t_SurfaceMesh), intent(in) :: surface
    integer, intent(in) :: size_bin

    index = max(1, min(surface%nsize, size_bin + 1))
  end function surface_size_index

  subroutine charging_values_at(charging_table, position, size_bin, q_eq, tau_q)
    type(t_ChargingTable), intent(in) :: charging_table
    real(dp), intent(in) :: position(3)
    integer, intent(in) :: size_bin
    real(dp), intent(out) :: q_eq
    real(dp), intent(out) :: tau_q
    integer :: index3(3)
    integer :: axis
    integer :: cell
    integer :: size_index
    integer :: slot
    real(dp) :: coord

    do axis = 1, 3
      if (charging_table%shape(axis) <= 1 .or. charging_table%spacing(axis) <= 0.0_dp) then
        index3(axis) = 1
      else
        coord = (position(axis) - charging_table%lower(axis)) / charging_table%spacing(axis)
        index3(axis) = int(nint(coord)) + 1
        index3(axis) = max(1, min(charging_table%shape(axis), index3(axis)))
      end if
    end do

    size_index = max(1, min(charging_table%nsize, size_bin + 1))
    cell = index3(1) + (index3(2) - 1) * charging_table%shape(1) + &
      (index3(3) - 1) * charging_table%shape(1) * charging_table%shape(2)
    slot = cell + (size_index - 1) * product(charging_table%shape)
    q_eq = charging_table%q_eq(slot)
    tau_q = charging_table%tau_q(slot)
  end subroutine charging_values_at

  subroutine advance_particle_with_runtime_field( &
    particle, uniform_field, field_grid, surface_mesh, gravity, dt, electrostatic_enabled, &
    polarization_enabled, polarization_factor, polarization_step, &
    image_enabled, image_factor, image_min_distance, &
    ion_drag_enabled, ion_drag_velocity, ion_drag_density, ion_drag_ion_mass, &
    ion_drag_coefficient, ion_drag_thermal_speed, &
    near_surface_enabled, near_surface_factor, near_surface_debye_length, near_surface_cutoff_distance &
  )
    type(t_DustParticle), intent(inout) :: particle
    type(t_UniformField), intent(in) :: uniform_field
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_SurfaceMesh), intent(in) :: surface_mesh
    real(dp), intent(in) :: gravity(3)
    real(dp), intent(in) :: dt
    logical, intent(in) :: electrostatic_enabled
    logical, intent(in) :: polarization_enabled
    real(dp), intent(in) :: polarization_factor
    real(dp), intent(in) :: polarization_step
    logical, intent(in) :: image_enabled
    real(dp), intent(in) :: image_factor
    real(dp), intent(in) :: image_min_distance
    logical, intent(in) :: ion_drag_enabled
    real(dp), intent(in) :: ion_drag_velocity(3)
    real(dp), intent(in) :: ion_drag_density
    real(dp), intent(in) :: ion_drag_ion_mass
    real(dp), intent(in) :: ion_drag_coefficient
    real(dp), intent(in) :: ion_drag_thermal_speed
    logical, intent(in) :: near_surface_enabled
    real(dp), intent(in) :: near_surface_factor
    real(dp), intent(in) :: near_surface_debye_length
    real(dp), intent(in) :: near_surface_cutoff_distance
    real(dp) :: electric(3)
    real(dp) :: acceleration(3)

    electric = electric_at(uniform_field, field_grid, particle%position)

    if (particle%mass <= 0.0_dp) then
      acceleration = gravity
    else
      acceleration = &
        (particle%charge / particle%mass) * cross_product(particle%velocity, uniform_field%magnetic) + gravity
      if (electrostatic_enabled) acceleration = acceleration + (particle%charge / particle%mass) * electric
      if (polarization_enabled) then
        acceleration = acceleration + polarization_acceleration( &
          particle, uniform_field, field_grid, polarization_factor, polarization_step &
        )
      end if
      if (image_enabled) then
        acceleration = acceleration + image_force_acceleration( &
          surface_mesh, particle, image_factor, image_min_distance &
        )
      end if
      if (ion_drag_enabled) then
        acceleration = acceleration + ion_drag_acceleration( &
          particle, ion_drag_velocity, ion_drag_density, ion_drag_ion_mass, &
          ion_drag_coefficient, ion_drag_thermal_speed &
        )
      end if
      if (near_surface_enabled) then
        acceleration = acceleration + near_surface_acceleration( &
          surface_mesh, particle, near_surface_factor, near_surface_debye_length, near_surface_cutoff_distance &
        )
      end if
    end if
    particle%velocity = particle%velocity + dt * acceleration
    particle%position = particle%position + dt * particle%velocity
  end subroutine advance_particle_with_runtime_field

  function polarization_acceleration(particle, uniform_field, field_grid, factor, step) result(accel)
    type(t_DustParticle), intent(in) :: particle
    type(t_UniformField), intent(in) :: uniform_field
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: factor
    real(dp), intent(in) :: step
    real(dp) :: accel(3)
    real(dp) :: gradient(3)
    real(dp) :: delta
    real(dp) :: direction(3)
    real(dp) :: e_plus(3)
    real(dp) :: e_minus(3)
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp
    integer :: axis

    accel = 0.0_dp
    if (particle%mass <= 0.0_dp .or. particle%radius <= 0.0_dp .or. factor == 0.0_dp) return
    gradient = 0.0_dp
    do axis = 1, 3
      delta = polarization_difference_step(field_grid, step, axis)
      if (delta <= 0.0_dp) cycle
      direction = 0.0_dp
      direction(axis) = delta
      e_plus = electric_at(uniform_field, field_grid, particle%position + direction)
      e_minus = electric_at(uniform_field, field_grid, particle%position - direction)
      gradient(axis) = (sum(e_plus * e_plus) - sum(e_minus * e_minus)) / (2.0_dp * delta)
    end do
    accel = 2.0_dp * pi * epsilon_0 * particle%radius**3 * factor * gradient / particle%mass
  end function polarization_acceleration

  real(dp) function polarization_difference_step(field_grid, configured_step, axis) result(delta)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: configured_step
    integer, intent(in) :: axis

    if (configured_step > 0.0_dp) then
      delta = configured_step
    else if (field_grid%enabled .and. field_grid%spacing(axis) > 0.0_dp) then
      delta = 0.5_dp * field_grid%spacing(axis)
    else
      delta = 1.0e-6_dp
    end if
  end function polarization_difference_step

  function image_force_acceleration(surface, particle, factor, min_distance) result(accel)
    type(t_SurfaceMesh), intent(in) :: surface
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(in) :: factor
    real(dp), intent(in) :: min_distance
    real(dp) :: accel(3)
    real(dp) :: closest(3)
    real(dp) :: vector(3)
    real(dp) :: normal(3)
    real(dp) :: direction(3)
    real(dp) :: raw_distance
    real(dp) :: distance
    real(dp) :: normal_norm
    real(dp) :: force_magnitude
    logical :: found
    integer :: face
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp

    accel = 0.0_dp
    if (.not. surface%enabled .or. surface%nfaces <= 0) return
    if (particle%mass <= 0.0_dp .or. particle%charge == 0.0_dp .or. factor == 0.0_dp) return

    call nearest_surface_point(surface, particle%position, closest, vector, raw_distance, normal, face, found)
    if (.not. found) return

    distance = max(raw_distance, min_distance, tiny(1.0_dp))
    if (raw_distance > 0.0_dp) then
      direction = -vector / raw_distance
    else
      normal_norm = vector_norm(normal)
      if (normal_norm <= 0.0_dp) return
      direction = -normal / normal_norm
    end if

    force_magnitude = factor * particle%charge**2 / (16.0_dp * pi * epsilon_0 * distance**2)
    accel = direction * (force_magnitude / particle%mass)
  end function image_force_acceleration

  function near_surface_acceleration(surface, particle, factor, debye_length, cutoff_distance) result(accel)
    type(t_SurfaceMesh), intent(in) :: surface
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(in) :: factor
    real(dp), intent(in) :: debye_length
    real(dp), intent(in) :: cutoff_distance
    real(dp) :: accel(3)
    real(dp) :: closest(3)
    real(dp) :: vector(3)
    real(dp) :: normal(3)
    real(dp) :: direction(3)
    real(dp) :: distance
    real(dp) :: normal_norm
    real(dp) :: screening
    real(dp) :: sigma
    integer :: face
    logical :: found
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp

    accel = 0.0_dp
    if (.not. surface%enabled .or. surface%nfaces <= 0) return
    if (particle%mass <= 0.0_dp .or. particle%charge == 0.0_dp .or. factor == 0.0_dp) return

    call nearest_surface_point(surface, particle%position, closest, vector, distance, normal, face, found)
    if (.not. found .or. face < 1 .or. face > surface%nfaces) return
    if (cutoff_distance > 0.0_dp .and. distance > cutoff_distance) return

    sigma = surface%surface_charge_density(face)
    if (sigma == 0.0_dp) return

    normal_norm = vector_norm(normal)
    if (normal_norm <= 0.0_dp) return
    direction = normal / normal_norm
    if (dot_product(vector, direction) < 0.0_dp) direction = -direction

    screening = 1.0_dp
    if (debye_length > 0.0_dp) screening = exp(-distance / debye_length)
    accel = &
      particle%charge * factor * sigma * screening * direction / (2.0_dp * epsilon_0 * particle%mass)
  end function near_surface_acceleration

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

  function ion_drag_acceleration( &
    particle, ion_velocity, ion_density, ion_mass, coefficient, thermal_speed &
  ) result(accel)
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(in) :: ion_velocity(3)
    real(dp), intent(in) :: ion_density
    real(dp), intent(in) :: ion_mass
    real(dp), intent(in) :: coefficient
    real(dp), intent(in) :: thermal_speed
    real(dp) :: accel(3)
    real(dp) :: relative_velocity(3)
    real(dp) :: speed
    real(dp) :: effective_speed
    real(dp) :: cross_section
    real(dp), parameter :: pi = acos(-1.0_dp)

    accel = 0.0_dp
    if (particle%mass <= 0.0_dp .or. particle%radius <= 0.0_dp) return
    if (ion_density <= 0.0_dp .or. ion_mass <= 0.0_dp .or. coefficient == 0.0_dp) return

    relative_velocity = ion_velocity - particle%velocity
    speed = sqrt(sum(relative_velocity * relative_velocity))
    effective_speed = sqrt(speed * speed + max(0.0_dp, thermal_speed)**2)
    cross_section = pi * particle%radius**2
    accel = coefficient * cross_section * ion_density * ion_mass * effective_speed * relative_velocity / particle%mass
  end function ion_drag_acceleration

  function electric_at(uniform_field, field_grid, position) result(electric)
    type(t_UniformField), intent(in) :: uniform_field
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: position(3)
    real(dp) :: electric(3)

    if (field_grid%enabled) then
      electric = interpolate_field_grid(field_grid, position)
    else
      electric = uniform_field%electric
    end if
  end function electric_at

  function interpolate_field_grid(field_grid, position) result(electric)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: position(3)
    real(dp) :: electric(3)
    integer :: i0(3)
    integer :: i1(3)
    real(dp) :: frac(3)
    real(dp) :: wx
    real(dp) :: wy
    real(dp) :: wz
    integer :: ix
    integer :: iy
    integer :: iz

    if (.not. field_grid%enabled) then
      electric = 0.0_dp
      return
    end if

    call interpolation_bounds(field_grid, position, i0, i1, frac)
    electric = 0.0_dp
    do iz = 0, 1
      wz = merge(frac(3), 1.0_dp - frac(3), iz == 1)
      do iy = 0, 1
        wy = merge(frac(2), 1.0_dp - frac(2), iy == 1)
        do ix = 0, 1
          wx = merge(frac(1), 1.0_dp - frac(1), ix == 1)
          electric = electric + wx * wy * wz * field_value_at(field_grid, [ &
            merge(i1(1), i0(1), ix == 1), &
            merge(i1(2), i0(2), iy == 1), &
            merge(i1(3), i0(3), iz == 1) &
          ])
        end do
      end do
    end do
  end function interpolate_field_grid

  subroutine interpolation_bounds(field_grid, position, i0, i1, frac)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: position(3)
    integer, intent(out) :: i0(3)
    integer, intent(out) :: i1(3)
    real(dp), intent(out) :: frac(3)
    integer :: axis
    real(dp) :: coord

    do axis = 1, 3
      if (field_grid%shape(axis) <= 1 .or. field_grid%spacing(axis) <= 0.0_dp) then
        i0(axis) = 1
        i1(axis) = 1
        frac(axis) = 0.0_dp
      else
        coord = (position(axis) - field_grid%lower(axis)) / field_grid%spacing(axis)
        coord = max(0.0_dp, min(real(field_grid%shape(axis) - 1, dp), coord))
        i0(axis) = min(field_grid%shape(axis) - 1, int(floor(coord)) + 1)
        i1(axis) = i0(axis) + 1
        frac(axis) = coord - real(i0(axis) - 1, dp)
      end if
    end do
  end subroutine interpolation_bounds

  function field_value_at(field_grid, index3) result(electric)
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: index3(3)
    real(dp) :: electric(3)
    integer :: cell

    cell = index3(1) + (index3(2) - 1) * field_grid%shape(1) + &
      (index3(3) - 1) * field_grid%shape(1) * field_grid%shape(2)
    electric = [ &
      field_grid%electric_x(cell), &
      field_grid%electric_y(cell), &
      field_grid%electric_z(cell) &
    ]
  end function field_value_at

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
    integer :: slot

    if (.not. flux%enabled) return
    midpoint = 0.5_dp * (old_position + particle%position)
    displacement = particle%position - old_position
    call wrap_periodic_point(midpoint, flux%lower, flux%upper, periodic_axes)
    call minimum_image_displacement(displacement, flux%lower, flux%upper, periodic_axes)
    if (.not. point_inside_domain(midpoint, flux%lower, flux%upper)) return
    cell = flux_cell_index(flux, midpoint)
    slot = flux_size_slot(flux, cell, particle%size_bin)
    solid_volume = particle_solid_volume(particle%radius)

    !$omp atomic update
    flux%n_d(slot) = flux%n_d(slot) + particle%weight * dt / flux%cell_volume
    !$omp atomic update
    flux%rho_q(slot) = flux%rho_q(slot) + particle%weight * particle%charge * dt / flux%cell_volume
    !$omp atomic update
    flux%solid_volume_fraction(slot) = flux%solid_volume_fraction(slot) + &
      particle%weight * solid_volume * dt / flux%cell_volume
    !$omp atomic update
    flux%gamma_x(slot) = flux%gamma_x(slot) + particle%weight * displacement(1) / flux%cell_volume
    !$omp atomic update
    flux%gamma_y(slot) = flux%gamma_y(slot) + particle%weight * displacement(2) / flux%cell_volume
    !$omp atomic update
    flux%gamma_z(slot) = flux%gamma_z(slot) + particle%weight * displacement(3) / flux%cell_volume
    !$omp atomic update
    flux%charge_gamma_x(slot) = flux%charge_gamma_x(slot) + &
      particle%weight * particle%charge * displacement(1) / flux%cell_volume
    !$omp atomic update
    flux%charge_gamma_y(slot) = flux%charge_gamma_y(slot) + &
      particle%weight * particle%charge * displacement(2) / flux%cell_volume
    !$omp atomic update
    flux%charge_gamma_z(slot) = flux%charge_gamma_z(slot) + &
      particle%weight * particle%charge * displacement(3) / flux%cell_volume
    !$omp atomic update
    flux%volume_gamma_x(slot) = flux%volume_gamma_x(slot) + &
      particle%weight * solid_volume * displacement(1) / flux%cell_volume
    !$omp atomic update
    flux%volume_gamma_y(slot) = flux%volume_gamma_y(slot) + &
      particle%weight * solid_volume * displacement(2) / flux%cell_volume
    !$omp atomic update
    flux%volume_gamma_z(slot) = flux%volume_gamma_z(slot) + &
      particle%weight * solid_volume * displacement(3) / flux%cell_volume
  end subroutine accumulate_flux_segment

  integer function flux_size_slot(flux, cell, size_bin) result(slot)
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: cell
    integer, intent(in) :: size_bin
    integer :: size_index
    integer :: ncell

    ncell = product(flux%grid_shape)
    size_index = max(1, min(flux%nsize, size_bin + 1))
    slot = cell + (size_index - 1) * ncell
  end function flux_size_slot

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

  subroutine particle_weighted_means( &
    particles, particle_count, mean_time, mean_distance, mean_charge, mean_velocity &
  )
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    real(dp), intent(out) :: mean_time
    real(dp), intent(out) :: mean_distance
    real(dp), intent(out) :: mean_charge
    real(dp), intent(out) :: mean_velocity
    integer :: iparticle
    real(dp) :: total_weight
    real(dp) :: weight

    total_weight = 0.0_dp
    mean_time = 0.0_dp
    mean_distance = 0.0_dp
    mean_charge = 0.0_dp
    mean_velocity = 0.0_dp
    do iparticle = 1, particle_count
      weight = particles(iparticle)%weight
      total_weight = total_weight + weight
      mean_time = mean_time + weight * particles(iparticle)%flight_time
      mean_distance = mean_distance + weight * particles(iparticle)%flight_distance
      mean_charge = mean_charge + weight * particles(iparticle)%charge
      mean_velocity = mean_velocity + weight * vector_norm(particles(iparticle)%velocity)
    end do
    if (total_weight > 0.0_dp) then
      mean_time = mean_time / total_weight
      mean_distance = mean_distance / total_weight
      mean_charge = mean_charge / total_weight
      mean_velocity = mean_velocity / total_weight
    end if
  end subroutine particle_weighted_means

  real(dp) function vector_norm(vector) result(norm)
    real(dp), intent(in) :: vector(3)

    norm = sqrt(sum(vector * vector))
  end function vector_norm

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
    integer :: size_index
    integer :: slot

    open (newunit=unit, file=path, status="replace", action="write")
    write (unit, "(A)") "i,j,k,size_bin,n_d,rho_q,solid_volume_fraction,Gamma_x,Gamma_y,Gamma_z,Jx,Jy,Jz,Vx,Vy,Vz"
    do k = 1, flux%grid_shape(3)
      do j = 1, flux%grid_shape(2)
        do i = 1, flux%grid_shape(1)
          cell = i + (j - 1) * flux%grid_shape(1) + (k - 1) * flux%grid_shape(1) * flux%grid_shape(2)
          do size_index = 1, flux%nsize
            slot = cell + (size_index - 1) * product(flux%grid_shape)
            write (unit, "(I0,',',I0,',',I0,',',I0,12(',',ES24.16))") &
              i, j, k, size_index - 1, &
              flux%n_d(slot), flux%rho_q(slot), flux%solid_volume_fraction(slot), &
              flux%gamma_x(slot), flux%gamma_y(slot), flux%gamma_z(slot), &
              flux%charge_gamma_x(slot), flux%charge_gamma_y(slot), flux%charge_gamma_z(slot), &
              flux%volume_gamma_x(slot), flux%volume_gamma_y(slot), flux%volume_gamma_z(slot)
          end do
        end do
      end do
    end do
    close (unit)
  end subroutine write_flux_csv

  subroutine write_generated_csv(path, generation, surface)
    character(len=*), intent(in) :: path
    type(t_GenerationAccumulator), intent(in) :: generation
    type(t_SurfaceMesh), intent(in) :: surface
    integer :: unit
    integer :: entry
    real(dp) :: area

    open (newunit=unit, file=path, status="replace", action="write")
    write (unit, "(A)") "source_face,size_bin,generated_count,generated_flux,generated_charge,"// &
      "generated_charge_flux,generated_volume,generated_volume_flux"
    do entry = 1, generation%count
      area = generation_surface_area(surface, generation%source_face(entry))
      write (unit, "(I0,',',I0,6(',',ES24.16))") &
        generation%source_face(entry), generation%size_bin(entry), &
        generation%generated_count(entry), generation%generated_count(entry) / area, &
        generation%generated_charge(entry), generation%generated_charge(entry) / area, &
        generation%generated_volume(entry), generation%generated_volume(entry) / area
    end do
    close (unit)
  end subroutine write_generated_csv

  real(dp) function generation_surface_area(surface, source_face) result(area)
    type(t_SurfaceMesh), intent(in) :: surface
    integer, intent(in) :: source_face
    integer :: face

    area = 1.0_dp
    if (.not. surface%enabled) return
    face = surface_index_for_source(surface, source_face)
    if (face > 0) area = max(surface%face_area(face), tiny(1.0_dp))
  end function generation_surface_area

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
    write (unit, "(A)") "face_id,size_bin,face_name,impact_count,impact_flux,impact_charge,"// &
      "impact_charge_flux,impact_volume,impact_volume_flux,sticking_count,sticking_flux,"// &
      "sticking_charge,sticking_charge_flux,sticking_volume,sticking_volume_flux,"// &
      "mean_impact_velocity,mean_impact_charge"
    do face = 1, 6
      area = boundary_area(domain_lower, domain_upper, face)
      write (unit, "(I0,',',I0,',',A,14(',',ES24.16))") &
        face - 1, 0, boundary_name(face), &
        impact_count(face), impact_count(face) / area, &
        impact_charge(face), impact_charge(face) / area, &
        impact_volume(face), impact_volume(face) / area, &
        impact_count(face), impact_count(face) / area, &
        impact_charge(face), impact_charge(face) / area, &
        impact_volume(face), impact_volume(face) / area, &
        0.0_dp, safe_mean(impact_charge(face), impact_count(face))
    end do
    close (unit)
  end subroutine write_accumulation_csv

  subroutine write_surface_accumulation_csv(path, surface)
    character(len=*), intent(in) :: path
    type(t_SurfaceMesh), intent(in) :: surface
    integer :: unit
    integer :: face
    real(dp) :: area
    character(len=32) :: name
    integer :: size_index
    real(dp) :: mean_speed
    real(dp) :: mean_charge

    open (newunit=unit, file=path, status="replace", action="write")
    write (unit, "(A)") "face_id,size_bin,face_name,impact_count,impact_flux,impact_charge,"// &
      "impact_charge_flux,impact_volume,impact_volume_flux,sticking_count,sticking_flux,"// &
      "sticking_charge,sticking_charge_flux,sticking_volume,sticking_volume_flux,"// &
      "mean_impact_velocity,mean_impact_charge"
    do face = 1, surface%nfaces
      area = max(surface%face_area(face), tiny(1.0_dp))
      write (name, "('surface_',I0)") surface%face_id(face)
      do size_index = 1, surface%nsize
        mean_speed = safe_mean(surface%impact_speed(face, size_index), surface%impact_count(face, size_index))
        mean_charge = safe_mean(surface%impact_charge(face, size_index), surface%impact_count(face, size_index))
        write (unit, "(I0,',',I0,',',A,14(',',ES24.16))") &
          surface%face_id(face), size_index - 1, trim(name), &
          surface%impact_count(face, size_index), surface%impact_count(face, size_index) / area, &
          surface%impact_charge(face, size_index), surface%impact_charge(face, size_index) / area, &
          surface%impact_volume(face, size_index), surface%impact_volume(face, size_index) / area, &
          surface%impact_count(face, size_index), surface%impact_count(face, size_index) / area, &
          surface%impact_charge(face, size_index), surface%impact_charge(face, size_index) / area, &
          surface%impact_volume(face, size_index), surface%impact_volume(face, size_index) / area, &
          mean_speed, mean_charge
      end do
    end do
    close (unit)
  end subroutine write_surface_accumulation_csv

  subroutine write_surface_source_sink_csv(path, surface)
    character(len=*), intent(in) :: path
    type(t_SurfaceMesh), intent(in) :: surface
    integer :: unit
    integer :: source
    integer :: sink

    open (newunit=unit, file=path, status="replace", action="write")
    write (unit, "(A)") "source_face,sink_face,count"
    do source = 1, surface%nfaces
      do sink = 1, surface%nfaces
        write (unit, "(I0,',',I0,',',ES24.16)") &
          surface%face_id(source), surface%face_id(sink), surface%source_to_sink(source, sink)
      end do
    end do
    close (unit)
  end subroutine write_surface_source_sink_csv

  real(dp) function safe_mean(total, weight) result(mean)
    real(dp), intent(in) :: total
    real(dp), intent(in) :: weight

    if (weight > 0.0_dp) then
      mean = total / weight
    else
      mean = 0.0_dp
    end if
  end function safe_mean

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

  subroutine write_trajectory_snapshot(unit, particles, particle_count, step, time, flux)
    integer, intent(in) :: unit
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    integer, intent(in) :: step
    real(dp), intent(in) :: time
    type(t_FluxAccumulator), intent(in) :: flux
    integer :: iparticle
    integer :: cell_id

    do iparticle = 1, particle_count
      cell_id = trajectory_cell_id(flux, particles(iparticle)%position)
      write (unit, "(I0,',',I0,',',ES24.16,8(',',ES24.16),',',I0,4(',',ES24.16),3(',',I0))") &
        particles(iparticle)%id, step, time, &
        particles(iparticle)%position(1), particles(iparticle)%position(2), particles(iparticle)%position(3), &
        particles(iparticle)%velocity(1), particles(iparticle)%velocity(2), particles(iparticle)%velocity(3), &
        particles(iparticle)%charge, particle_psi(particles(iparticle)), cell_id, &
        particles(iparticle)%weight, particles(iparticle)%radius, particles(iparticle)%mass, &
        particles(iparticle)%source_time, &
        particles(iparticle)%source_face, particles(iparticle)%size_bin, &
        particles(iparticle)%status
    end do
  end subroutine write_trajectory_snapshot

  integer function trajectory_cell_id(flux, position) result(cell_id)
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), intent(in) :: position(3)

    cell_id = -1
    if (.not. flux%enabled) return
    if (.not. point_inside_domain(position, flux%lower, flux%upper)) return
    cell_id = flux_cell_index(flux, position) - 1
  end function trajectory_cell_id

  real(dp) function particle_psi(particle) result(psi)
    type(t_DustParticle), intent(in) :: particle
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp

    if (particle%radius > 0.0_dp) then
      psi = particle%charge / (4.0_dp * pi * epsilon_0 * particle%radius)
    else
      psi = 0.0_dp
    end if
  end function particle_psi

  subroutine ensure_output_directory(directory)
    character(len=*), intent(in) :: directory
    character(len=512) :: command
    integer :: exitstat

    if (len_trim(directory) == 0) return
    if (is_windows()) then
      command = 'cmd /c if not exist "'//trim(directory)//'" mkdir "'//trim(directory)//'"'
    else
      command = 'mkdir -p "'//trim(directory)//'"'
    end if
    call execute_command_line(trim(command), exitstat=exitstat)
    if (exitstat /= 0) error stop "failed to create output directory"
  end subroutine ensure_output_directory

  logical function is_windows()
    character(len=64) :: os_name

    os_name = ""
    call get_environment_variable("OS", os_name)
    is_windows = index(os_name, "Windows") > 0 .or. index(os_name, "windows") > 0 .or. &
        index(os_name, "WINDOWS") > 0
  end function is_windows
end module drift_simulator
