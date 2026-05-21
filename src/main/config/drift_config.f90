module drift_config
  use drift_kinds, only: dp
  implicit none
  private

  real(dp), parameter :: atomic_mass_unit_kg = 1.66053906660e-27_dp

  public :: t_DriftConfig
  public :: read_drift_config
  public :: parse_real_vector3

  type :: t_DriftConfig
    integer :: run_n_particles = 0
    integer :: random_seed = 0
    real(dp) :: dt = 0.0_dp
    real(dp) :: max_time = -1.0_dp
    integer :: max_steps = 0
    integer :: output_interval = 1
    character(len=256) :: output_directory = "drift_output"
    character(len=256) :: output_hdf5 = ""
    logical :: output_raw_csv = .false.
    integer :: output_particle_records = 0
    character(len=256) :: field_snapshot = ""
    real(dp) :: electric_field(3) = 0.0_dp
    real(dp) :: magnetic_field(3) = 0.0_dp
    real(dp) :: gravity(3) = [0.0_dp, 0.0_dp, -1.62_dp]
    logical :: gravity_enabled = .true.
    logical :: force_electrostatic = .true.
    logical :: force_polarization = .false.
    logical :: force_image = .false.
    logical :: force_ion_drag = .false.
    logical :: force_near_surface = .false.
    real(dp) :: polarization_factor = 1.0_dp
    real(dp) :: polarization_step = 0.0_dp
    real(dp) :: image_force_factor = 1.0_dp
    real(dp) :: image_force_min_distance = 0.0_dp
    real(dp) :: ion_drag_density = 0.0_dp
    real(dp) :: ion_drag_velocity(3) = 0.0_dp
    real(dp) :: ion_drag_ion_mass = 1.67262192369e-27_dp
    real(dp) :: ion_drag_coefficient = 1.0_dp
    real(dp) :: ion_drag_thermal_speed = 0.0_dp
    real(dp) :: near_surface_factor = 1.0_dp
    real(dp) :: near_surface_debye_length = 0.0_dp
    real(dp) :: near_surface_cutoff_distance = 0.0_dp
    real(dp) :: dust_radius = 1.0e-6_dp
    real(dp), allocatable :: dust_radius_bins(:)
    real(dp), allocatable :: dust_radius_edges(:)
    real(dp), allocatable :: dust_size_weights(:)
    character(len=256) :: dust_radius_sampling = "bin_center"
    real(dp) :: dust_density = 0.0_dp
    real(dp) :: dust_mass = 1.0_dp
    real(dp) :: dust_charge = 0.0_dp
    character(len=256) :: charging_mode = "fixed"
    character(len=256) :: charging_lut = ""
    logical :: photoemission_explicit_charging = .false.
    real(dp) :: photoemission_current_density = 0.0_dp
    logical :: photoemission_decrease_current = .true.
    real(dp) :: source_flux = 0.0_dp
    integer :: macro_particles_per_step = 0
    integer :: source_start_step = 0
    integer :: source_end_step = -1
    real(dp) :: source_position(3) = 0.0_dp
    real(dp) :: source_velocity(3) = 0.0_dp
    character(len=256) :: source_release_kernel = ""
    logical :: domain_configured = .false.
    real(dp) :: domain_lower(3) = 0.0_dp
    real(dp) :: domain_upper(3) = 0.0_dp
    logical :: periodic_axes(3) = [.false., .false., .false.]
    integer :: flux_grid_shape(3) = [1, 1, 1]
    logical :: flux_grid_shape_configured = .false.
    character(len=256) :: collision_mode = "stick"
    logical :: particle_parallel = .true.
    integer :: parallel_nodes(3) = [1, 1, 1]
    logical :: dust_mass_configured = .false.
  end type t_DriftConfig

contains

  subroutine read_drift_config(path, config)
    character(len=*), intent(in) :: path
    type(t_DriftConfig), intent(out) :: config
    integer :: unit
    integer :: ios
    integer :: eqpos
    character(len=512) :: line
    character(len=128) :: section
    character(len=128) :: key
    character(len=384) :: value

    section = ""
    open (newunit=unit, file=path, status="old", action="read", iostat=ios)
    if (ios /= 0) then
      error stop "failed to open drift.toml"
    end if

    do
      read (unit, "(A)", iostat=ios) line
      if (ios /= 0) exit
      call strip_comment(line)
      line = adjustl(line)
      if (len_trim(line) == 0) cycle

      if (line(1:1) == "[") then
        call parse_section(line, section)
        call validate_section(section)
        cycle
      end if

      eqpos = index(line, "=")
      if (eqpos <= 0) cycle
      key = trim(adjustl(line(:eqpos - 1)))
      value = trim(adjustl(line(eqpos + 1:)))
      call apply_key_value(config, trim(section), trim(key), trim(value))
    end do

    close (unit)
    call finalize_config(config)
  end subroutine read_drift_config

  subroutine apply_key_value(config, section, key, value)
    type(t_DriftConfig), intent(inout) :: config
    character(len=*), intent(in) :: section
    character(len=*), intent(in) :: key
    character(len=*), intent(in) :: value

    select case (trim(section)//"."//trim(key))
    case ("run.n_particles")
      call parse_integer(value, config%run_n_particles)
    case ("run.random_seed")
      call parse_integer(value, config%random_seed)
    case ("time.dt")
      call parse_real(value, config%dt)
    case ("time.max_time")
      call parse_real(value, config%max_time)
    case ("time.max_steps")
      call parse_integer(value, config%max_steps)
    case ("time.output_interval")
      call parse_integer(value, config%output_interval)
    case ("output.directory")
      call parse_string(value, config%output_directory)
    case ("output.hdf5")
      call parse_string(value, config%output_hdf5)
    case ("output.raw_csv")
      call parse_logical(value, config%output_raw_csv)
    case ("output.particle_records")
      call parse_integer(value, config%output_particle_records)
    case ("output.grid_shape")
      call parse_integer_vector3(value, config%flux_grid_shape)
      config%flux_grid_shape_configured = .true.
    case ("fields.field_snapshot")
      call parse_string(value, config%field_snapshot)
    case ("fields.electric")
      call parse_real_vector3(value, config%electric_field)
    case ("fields.magnetic")
      call parse_real_vector3(value, config%magnetic_field)
    case ("forces.gravity")
      if (index(value, "[") > 0) then
        call parse_real_vector3(value, config%gravity)
        config%gravity_enabled = .true.
      else
        call parse_logical(value, config%gravity_enabled)
      end if
    case ("forces.electrostatic")
      call parse_logical(value, config%force_electrostatic)
    case ("forces.polarization")
      call parse_logical(value, config%force_polarization)
    case ("forces.polarization_factor")
      call parse_real(value, config%polarization_factor)
    case ("forces.polarization_step")
      call parse_real(value, config%polarization_step)
    case ("forces.image_force")
      call parse_logical(value, config%force_image)
    case ("forces.image_force_factor")
      call parse_real(value, config%image_force_factor)
    case ("forces.image_force_min_distance")
      call parse_real(value, config%image_force_min_distance)
    case ("forces.ion_drag")
      call parse_logical(value, config%force_ion_drag)
    case ("ion_drag.ion_density")
      call parse_real(value, config%ion_drag_density)
    case ("ion_drag.ion_velocity")
      call parse_real_vector3(value, config%ion_drag_velocity)
    case ("ion_drag.ion_mass")
      call parse_real(value, config%ion_drag_ion_mass)
    case ("ion_drag.ion_mass_amu")
      call parse_real(value, config%ion_drag_ion_mass)
      config%ion_drag_ion_mass = config%ion_drag_ion_mass * atomic_mass_unit_kg
    case ("ion_drag.coefficient")
      call parse_real(value, config%ion_drag_coefficient)
    case ("ion_drag.thermal_speed")
      call parse_real(value, config%ion_drag_thermal_speed)
    case ("forces.near_surface")
      call parse_logical(value, config%force_near_surface)
    case ("near_surface.factor")
      call parse_real(value, config%near_surface_factor)
    case ("near_surface.debye_length")
      call parse_real(value, config%near_surface_debye_length)
    case ("near_surface.cutoff_distance")
      call parse_real(value, config%near_surface_cutoff_distance)
    case ("dust.radius")
      call parse_real(value, config%dust_radius)
    case ("dust.size_bins")
      call parse_real_array(value, config%dust_radius_bins)
      if (allocated(config%dust_radius_bins)) config%dust_radius = config%dust_radius_bins(1)
    case ("dust.radius_edges")
      call parse_real_array(value, config%dust_radius_edges)
    case ("dust.size_weights")
      call parse_real_array(value, config%dust_size_weights)
    case ("dust.radius_sampling")
      call parse_string(value, config%dust_radius_sampling)
    case ("dust.density")
      call parse_real(value, config%dust_density)
    case ("dust.mass")
      call parse_real(value, config%dust_mass)
      config%dust_mass_configured = .true.
    case ("dust.charge")
      call parse_real(value, config%dust_charge)
    case ("charging.mode")
      call parse_string(value, config%charging_mode)
    case ("charging.charging_lut")
      call parse_string(value, config%charging_lut)
    case ("photoemission.explicit_charging")
      call parse_logical(value, config%photoemission_explicit_charging)
    case ("photoemission.current_density")
      call parse_real(value, config%photoemission_current_density)
    case ("photoemission.decrease_current_according_to_incident_angle")
      call parse_logical(value, config%photoemission_decrease_current)
    case ("source.flux")
      call parse_real(value, config%source_flux)
    case ("source.macro_particles_per_step")
      call parse_integer(value, config%macro_particles_per_step)
    case ("source.start_step")
      call parse_integer(value, config%source_start_step)
    case ("source.end_step")
      call parse_integer(value, config%source_end_step)
    case ("source.position")
      call parse_real_vector3(value, config%source_position)
    case ("source.velocity")
      call parse_real_vector3(value, config%source_velocity)
    case ("source.release_kernels")
      call parse_string(value, config%source_release_kernel)
    case ("domain.lower")
      call parse_real_vector3(value, config%domain_lower)
      config%domain_configured = .true.
    case ("domain.upper")
      call parse_real_vector3(value, config%domain_upper)
      config%domain_configured = .true.
    case ("domain.periodic_axes")
      call parse_logical_vector3(value, config%periodic_axes)
    case ("collision.mode")
      call parse_string(value, config%collision_mode)
    case ("parallel.particle_parallel")
      call parse_logical(value, config%particle_parallel)
    case ("parallel.nodes")
      call parse_integer_vector3(value, config%parallel_nodes)
    case ( &
        "fields.plasma_toml", "fields.emses_output_directory", "charging.surface_charging_lut", &
        "photoemission.plasma_toml", "photoemission.species_index", "photoemission.ray_zenith_angle_deg", &
        "photoemission.ray_azimuth_angle_deg", "photoemission.periodic_raycast", &
        "photoemission.max_periodic_shift", "vdist.psi_grid", "vdist.command_template", "vdist.workdir", &
        "vdist.input_unit_system", "vdist.output_unit_system", "vdist.max_grid_targets", &
        "vdist.grid_selection", "vdist.interpolation_neighbors", "vdist_velocity_range.enabled", &
        "vdist_velocity_range.reference", "vdist_velocity_range.reference_phi_mode", &
        "vdist_velocity_range.margin_fraction", "vdist_velocity_range.margin_speed", &
        "vdist_velocity_range.speed_min", "beach_cases.representative_count", &
        "beach_cases.velocity_distribution", "beach_cases.velocity_distance_metric", &
        "beach_cases.velocity_weight", "beach_cases.feature_weight", "beach_cases.velocity_radial_bins", &
        "beach_cases.assignment_neighbors", "beach_cases.assignment_sigma", "beach_cases.command_template", &
        "beach_cases.workdir" &
      )
      continue
    case default
      error stop "unknown key in drift.toml"
    end select
  end subroutine apply_key_value

  subroutine finalize_config(config)
    type(t_DriftConfig), intent(inout) :: config
    real(dp), parameter :: pi = acos(-1.0_dp)

    if (config%max_steps <= 0 .and. config%max_time > 0.0_dp .and. config%dt > 0.0_dp) then
      config%max_steps = ceiling(config%max_time / config%dt)
    end if
    if (.not. config%dust_mass_configured .and. config%dust_density > 0.0_dp .and. config%dust_radius > 0.0_dp) then
      config%dust_mass = (4.0_dp / 3.0_dp) * pi * config%dust_radius**3 * config%dust_density
    end if
    if (.not. config%gravity_enabled) config%gravity = 0.0_dp
    select case (trim(config%charging_mode))
    case ("fixed", "equilibrium", "relaxation", "explicit")
      continue
    case default
      error stop "charging.mode must be fixed, equilibrium, relaxation, or explicit"
    end select
    if (trim(config%collision_mode) /= "stick") then
      error stop "collision.mode must be 'stick'"
    end if
    if (config%force_ion_drag .and. config%ion_drag_density <= 0.0_dp) then
      error stop "ion_drag.ion_density must be positive when forces.ion_drag=true"
    end if
    if (config%force_ion_drag .and. config%ion_drag_ion_mass <= 0.0_dp) then
      error stop "ion_drag.ion_mass must be positive when forces.ion_drag=true"
    end if
    if (config%force_image .and. len_trim(config%field_snapshot) == 0) then
      error stop "fields.field_snapshot must be set when forces.image_force=true"
    end if
    if (config%force_near_surface .and. len_trim(config%field_snapshot) == 0) then
      error stop "fields.field_snapshot must be set when forces.near_surface=true"
    end if
    if (config%force_near_surface .and. &
        config%near_surface_debye_length <= 0.0_dp .and. config%near_surface_cutoff_distance <= 0.0_dp) then
      error stop "near_surface length scale must be positive when forces.near_surface=true"
    end if
    if (any(config%parallel_nodes <= 0)) error stop "parallel.nodes entries must be positive"
  end subroutine finalize_config

  subroutine strip_comment(line)
    character(len=*), intent(inout) :: line
    integer :: i
    logical :: in_string

    in_string = .false.
    do i = 1, len_trim(line)
      if (line(i:i) == '"') in_string = .not. in_string
      if (.not. in_string .and. line(i:i) == "#") then
        line(i:) = " "
        exit
      end if
    end do
  end subroutine strip_comment

  subroutine parse_section(line, section)
    character(len=*), intent(in) :: line
    character(len=*), intent(out) :: section
    integer :: close_pos

    close_pos = index(line, "]")
    if (close_pos > 2) then
      section = trim(adjustl(line(2:close_pos - 1)))
    end if
  end subroutine parse_section

  subroutine validate_section(section)
    character(len=*), intent(in) :: section

    select case (trim(section))
    case ("", "run", "time", "fields", "dust", "charging", "photoemission", "forces", "ion_drag", &
        "near_surface", "collision", "domain", "source", "vdist", "vdist_velocity_range", "beach_cases", &
        "output", "parallel")
      continue
    case ("release", "beach_postprocess", "source_geometry", "launch", "adhesion", "peeling", &
        "energy_partition", "overcharge", "monte_carlo")
      error stop "release_kernel.toml section found in drift.toml"
    case default
      error stop "unknown section in drift.toml"
    end select
  end subroutine validate_section

  subroutine parse_string(value, output)
    character(len=*), intent(in) :: value
    character(len=*), intent(out) :: output
    character(len=384) :: text
    integer :: n

    text = trim(adjustl(value))
    n = len_trim(text)
    if (n >= 2 .and. text(1:1) == '"' .and. text(n:n) == '"') then
      output = text(2:n - 1)
    else
      output = text(:n)
    end if
  end subroutine parse_string

  subroutine parse_real(value, output)
    character(len=*), intent(in) :: value
    real(dp), intent(out) :: output
    integer :: ios

    read (value, *, iostat=ios) output
    if (ios /= 0) error stop "failed to parse real value in drift.toml"
  end subroutine parse_real

  subroutine parse_first_real(value, output)
    character(len=*), intent(in) :: value
    real(dp), intent(out) :: output
    character(len=384) :: text
    integer :: ios
    integer :: i

    text = trim(adjustl(value))
    do i = 1, len_trim(text)
      if (text(i:i) == "[" .or. text(i:i) == "]" .or. text(i:i) == ",") text(i:i) = " "
    end do
    read (text, *, iostat=ios) output
    if (ios /= 0) error stop "failed to parse first real value in drift.toml"
  end subroutine parse_first_real

  subroutine parse_real_array(value, output)
    character(len=*), intent(in) :: value
    real(dp), allocatable, intent(inout) :: output(:)
    character(len=384) :: text
    integer :: ios
    integer :: i
    integer :: n

    text = trim(adjustl(value))
    do i = 1, len_trim(text)
      if (text(i:i) == "[" .or. text(i:i) == "]" .or. text(i:i) == ",") text(i:i) = " "
    end do

    n = count_tokens(text)
    if (n <= 0) error stop "failed to parse real array value in drift.toml"
    if (allocated(output)) deallocate (output)
    allocate (output(n))
    read (text, *, iostat=ios) output
    if (ios /= 0) error stop "failed to parse real array value in drift.toml"
  end subroutine parse_real_array

  integer function count_tokens(text) result(n)
    character(len=*), intent(in) :: text
    integer :: i
    logical :: in_token

    n = 0
    in_token = .false.
    do i = 1, len_trim(text)
      if (text(i:i) /= " " .and. .not. in_token) then
        n = n + 1
        in_token = .true.
      else if (text(i:i) == " ") then
        in_token = .false.
      end if
    end do
  end function count_tokens

  subroutine parse_integer(value, output)
    character(len=*), intent(in) :: value
    integer, intent(out) :: output
    integer :: ios

    read (value, *, iostat=ios) output
    if (ios /= 0) error stop "failed to parse integer value in drift.toml"
  end subroutine parse_integer

  subroutine parse_integer_vector3(value, output)
    character(len=*), intent(in) :: value
    integer, intent(out) :: output(3)
    character(len=384) :: text
    integer :: ios
    integer :: i

    text = trim(adjustl(value))
    do i = 1, len_trim(text)
      if (text(i:i) == "[" .or. text(i:i) == "]" .or. text(i:i) == ",") text(i:i) = " "
    end do
    read (text, *, iostat=ios) output
    if (ios /= 0) error stop "failed to parse integer 3-vector value in drift.toml"
  end subroutine parse_integer_vector3

  subroutine parse_logical(value, output)
    character(len=*), intent(in) :: value
    logical, intent(out) :: output
    character(len=32) :: text

    text = trim(adjustl(value))
    output = text == "true" .or. text == ".true." .or. text == "True"
  end subroutine parse_logical

  subroutine parse_logical_vector3(value, output)
    character(len=*), intent(in) :: value
    logical, intent(out) :: output(3)
    character(len=384) :: text
    integer :: ios
    integer :: int_values(3)
    integer :: i

    text = trim(adjustl(value))
    do i = 1, len_trim(text)
      if (text(i:i) == "[" .or. text(i:i) == "]" .or. text(i:i) == ",") text(i:i) = " "
    end do
    read (text, *, iostat=ios) output
    if (ios == 0) return
    read (text, *, iostat=ios) int_values
    if (ios /= 0) error stop "failed to parse logical 3-vector value in drift.toml"
    output = int_values /= 0
  end subroutine parse_logical_vector3

  subroutine parse_real_vector3(value, output)
    character(len=*), intent(in) :: value
    real(dp), intent(out) :: output(3)
    character(len=384) :: text
    integer :: ios
    integer :: i

    text = trim(adjustl(value))
    do i = 1, len_trim(text)
      if (text(i:i) == "[" .or. text(i:i) == "]" .or. text(i:i) == ",") text(i:i) = " "
    end do
    read (text, *, iostat=ios) output
    if (ios /= 0) error stop "failed to parse 3-vector value in drift.toml"
  end subroutine parse_real_vector3
end module drift_config
