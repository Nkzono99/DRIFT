module drift_config
  use drift_kinds, only: dp
  implicit none
  private

  real(dp), parameter :: atomic_mass_unit_kg = 1.66053906660e-27_dp

  public :: t_DriftConfig
  public :: read_drift_config
  public :: parse_real_vector3

  type :: t_DriftConfig
    integer :: random_seed = 0
    real(dp) :: dt = 0.0_dp
    real(dp) :: max_time = -1.0_dp
    integer :: max_steps = 0
    integer :: output_interval = 1
    character(len=256) :: output_directory = "drift_output"
    character(len=256) :: output_hdf5 = ""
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
    real(dp) :: dust_density = 0.0_dp
    real(dp) :: stochastic_max_mean_per_substep = 0.25_dp
    real(dp) :: relaxation_time_s = 0.0_dp  ! zero when the LUT supplies tau_Q
    character(len=256) :: charging_mode = "fixed"
    character(len=256) :: charging_lut = ""
    real(dp) :: source_scale = 1.0_dp
    integer :: macro_particles_per_step = 0
    integer :: source_start_step = 0
    integer :: source_end_step = -1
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
    integer :: ohhelp_maxfrac = 10
    integer :: ohhelp_capacity_percent = 10
    integer :: ohhelp_min_local_particles = 0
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
    call normalize_config_paths(config, config_base_directory(path))
  end subroutine read_drift_config

  subroutine apply_key_value(config, section, key, value)
    type(t_DriftConfig), intent(inout) :: config
    character(len=*), intent(in) :: section
    character(len=*), intent(in) :: key
    character(len=*), intent(in) :: value

    if (is_prepare_only_section(section)) return

    select case (trim(section)//"."//trim(key))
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
      call parse_logical(value, config%gravity_enabled)
    case ("gravity.acceleration")
      call parse_real_vector3(value, config%gravity)
      config%gravity_enabled = .true.
    case ("forces.electrostatic")
      call parse_logical(value, config%force_electrostatic)
    case ("forces.polarization")
      call parse_logical(value, config%force_polarization)
    case ("polarization.factor")
      call parse_real(value, config%polarization_factor)
    case ("polarization.step")
      call parse_real(value, config%polarization_step)
    case ("forces.image_force")
      call parse_logical(value, config%force_image)
    case ("image_force.factor")
      call parse_real(value, config%image_force_factor)
    case ("image_force.min_distance")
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
    case ("dust.density")
      call parse_real(value, config%dust_density)
    case ("charging.stochastic_max_mean_per_substep")
      call parse_real(value, config%stochastic_max_mean_per_substep)
    case ("charging.mode")
      call parse_string(value, config%charging_mode)
    case ("charging.relaxation_time_s")
      call parse_real(value, config%relaxation_time_s)
      if (.not. (config%relaxation_time_s > 0.0_dp .and. config%relaxation_time_s <= huge(1.0_dp))) &
        error stop "charging.relaxation_time_s must be finite and positive"
    case ("charging.charging_lut")
      call parse_string(value, config%charging_lut)
    case ("source.scale")
      call parse_real(value, config%source_scale)
    case ("source.macro_particles_per_step")
      call parse_integer(value, config%macro_particles_per_step)
    case ("source.start_step")
      call parse_integer(value, config%source_start_step)
    case ("source.end_step")
      call parse_integer(value, config%source_end_step)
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
    case ("parallel.ohhelp_maxfrac")
      call parse_integer(value, config%ohhelp_maxfrac)
    case ("parallel.ohhelp_capacity_percent")
      call parse_integer(value, config%ohhelp_capacity_percent)
    case ("parallel.ohhelp_min_local_particles")
      call parse_integer(value, config%ohhelp_min_local_particles)
    case default
      if (is_prepare_only_key(section, key)) return
      error stop "unknown key in drift.toml"
    end select
  end subroutine apply_key_value

  subroutine finalize_config(config)
    type(t_DriftConfig), intent(inout) :: config
    if (config%max_steps <= 0 .and. config%max_time > 0.0_dp .and. config%dt > 0.0_dp) then
      config%max_steps = ceiling(config%max_time / config%dt)
    end if
    if (.not. config%gravity_enabled) config%gravity = 0.0_dp
    select case (trim(config%charging_mode))
    case ("fixed", "equilibrium", "relaxation", "explicit", "current_balance", "stochastic")
      continue
    case default
      error stop "charging.mode must be fixed, equilibrium, relaxation, explicit, current_balance, or stochastic"
    end select
    if (.not. (config%stochastic_max_mean_per_substep > 0.0_dp) .or. &
        config%stochastic_max_mean_per_substep > huge(1.0_dp)) &
      error stop "charging.stochastic_max_mean_per_substep must be finite and positive"
    if (config%relaxation_time_s > 0.0_dp .and. trim(config%charging_mode) /= "relaxation") &
      error stop "charging.relaxation_time_s requires charging.mode=relaxation"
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
    if (config%ohhelp_maxfrac < 1 .or. config%ohhelp_maxfrac > 100) then
      error stop "parallel.ohhelp_maxfrac must be in [1,100]"
    end if
    if (config%ohhelp_capacity_percent < 0) then
      error stop "parallel.ohhelp_capacity_percent must be non-negative"
    end if
    if (config%ohhelp_min_local_particles < 0) then
      error stop "parallel.ohhelp_min_local_particles must be non-negative"
    end if
  end subroutine finalize_config

  subroutine normalize_config_paths(config, base_directory)
    type(t_DriftConfig), intent(inout) :: config
    character(len=*), intent(in) :: base_directory

    call resolve_config_path(config%output_directory, base_directory)
    call resolve_config_path(config%output_hdf5, base_directory)
    call resolve_config_path(config%field_snapshot, base_directory)
    call resolve_config_path(config%charging_lut, base_directory)
    call resolve_config_path(config%source_release_kernel, base_directory)
  end subroutine normalize_config_paths

  subroutine resolve_config_path(path_value, base_directory)
    character(len=*), intent(inout) :: path_value
    character(len=*), intent(in) :: base_directory

    if (len_trim(path_value) == 0) return
    if (is_absolute_path(path_value)) return
    if (len_trim(base_directory) == 0 .or. trim(base_directory) == ".") return
    if (trim(base_directory) == "/") then
      path_value = "/"//trim(path_value)
    else
      path_value = trim(base_directory)//"/"//trim(path_value)
    end if
  end subroutine resolve_config_path

  pure function config_base_directory(path) result(base_directory)
    character(len=*), intent(in) :: path
    character(len=256) :: base_directory
    integer :: pos

    base_directory = "."
    do pos = len_trim(path), 1, -1
      if (path(pos:pos) == "/") then
        if (pos == 1) then
          base_directory = "/"
        else
          base_directory = path(:pos - 1)
        end if
        return
      end if
    end do
  end function config_base_directory

  pure logical function is_absolute_path(path) result(absolute)
    character(len=*), intent(in) :: path

    absolute = len_trim(path) > 0 .and. path(1:1) == "/"
  end function is_absolute_path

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
    integer :: first

    first = 2
    if (line(1:2) == "[[") first = 3
    close_pos = index(line, "]")
    if (close_pos > 2) then
      section = trim(adjustl(line(first:close_pos - 1)))
    end if
  end subroutine parse_section

  subroutine validate_section(section)
    character(len=*), intent(in) :: section

    if (is_prepare_only_section(section)) return
    if (is_drift_config_section(section)) return
    if (is_release_kernel_section(section)) then
      error stop "release_kernel.toml section found in drift.toml"
    end if
    error stop "unknown section in drift.toml"
  end subroutine validate_section

  logical function is_drift_config_section(section) result(known)
    character(len=*), intent(in) :: section

    select case (trim(section))
    case ("", "run", "time", "fields", "dust", "charging", "photoemission", "forces", "gravity", &
        "polarization", "image_force", "ion_drag", "near_surface", "collision", "domain", "source", "output", "parallel")
      known = .true.
    case default
      known = .false.
    end select
  end function is_drift_config_section

  logical function is_release_kernel_section(section) result(release_kernel_section)
    character(len=*), intent(in) :: section

    select case (trim(section))
    case ("release", "beach_postprocess", "source_geometry", "launch", "adhesion", "peeling", &
        "energy_partition", "overcharge", "monte_carlo")
      release_kernel_section = .true.
    case default
      release_kernel_section = .false.
    end select
  end function is_release_kernel_section

  logical function is_prepare_only_section(section) result(prepare_only)
    character(len=*), intent(in) :: section
    character(len=128) :: root
    integer :: dot

    root = trim(section)
    dot = index(root, ".")
    if (dot > 0) root = root(:dot - 1)
    select case (trim(root))
    case ("pipeline", "oml", "vdist", "vdist_velocity_range", "beach_cases", "jobs", "sweep")
      prepare_only = .true.
    case default
      prepare_only = .false.
    end select
  end function is_prepare_only_section

  logical function is_prepare_only_key(section, key) result(prepare_only)
    character(len=*), intent(in) :: section
    character(len=*), intent(in) :: key

    select case (trim(section)//"."//trim(key))
    case ( &
        "fields.plasma_toml", "fields.emses_output_directory", "fields.emses_timestep", &
        "charging.surface_charging_lut", &
        "photoemission.current_density", "photoemission.decrease_current_according_to_incident_angle", &
        "photoemission.plasma_toml", "photoemission.species_index", "photoemission.ray_zenith_angle_deg", &
        "photoemission.ray_azimuth_angle_deg", "photoemission.periodic_raycast", &
        "photoemission.max_periodic_shift" &
      )
      prepare_only = .true.
    case default
      prepare_only = .false.
    end select
  end function is_prepare_only_key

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
