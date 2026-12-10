program test_config
  use drift_config, only: read_drift_config, t_DriftConfig
  use drift_kinds, only: dp
  use test_helpers, only: assert_close, assert_close_vec, assert_equal_int, assert_true, ensure_directory
  implicit none

  type(t_DriftConfig) :: config
  integer :: unit, exitstat, ios, imode
  character(len=15), parameter :: transient_modes(2) = [character(len=15) :: "current_balance", "stochastic"]
  character(len=512) :: executable
  character(len=512) :: error_line
  character(len=64) :: argument
  logical :: unknown_key_reported
  character(len=*), parameter :: path = "build/test_drift_config.toml"
  character(len=*), parameter :: no_gravity_path = "build/test_drift_config_no_gravity.toml"
  character(len=*), parameter :: absolute_path_config = "build/test_drift_config_absolute_paths.toml"

  call get_command_argument(1, argument)
  if (trim(argument) == "--unknown-runtime-key") then
    call read_drift_config("build/test_drift_config_unknown.toml", config)
    stop 0
  end if

  call ensure_directory("build")
  open (newunit=unit, file=path, status="replace", action="write")
  write (unit, "(A)") "[pipeline]"
  write (unit, "(A)") 'level = 1'
  write (unit, "(A)") 'fields = "mpiemses"'
  write (unit, "(A)") 'charging = "oml_maxwell"'
  write (unit, "(A)") 'release = "model"'
  write (unit, "(A)") "[vdist.solver]"
  write (unit, "(A)") 'future_solver_option = "accepted by prepare"'
  write (unit, "(A)") "[[oml.species]]"
  write (unit, "(A)") 'name = "electron"'
  write (unit, "(A)") 'temperature_ev = 10.0'
  write (unit, "(A)") "[[vdist_velocity_range.species]]"
  write (unit, "(A)") 'name = "ion"'
  write (unit, "(A)") "[jobs.vdist]"
  write (unit, "(A)") 'ntasks = 8'
  write (unit, "(A)") "[jobs.sim]"
  write (unit, "(A)") 'executable = "drift-sim"'
  write (unit, "(A)") "[sweep]"
  write (unit, "(A)") 'name = "launch_speed"'
  write (unit, "(A)") "[sweep.parameters]"
  write (unit, "(A)") '"release.launch.speed" = [0.05, 0.1]'
  write (unit, "(A)") "[run]"
  write (unit, "(A)") "random_seed = 42"
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 0.25"
  write (unit, "(A)") "max_time = 0.75"
  write (unit, "(A)") "max_steps = 3"
  write (unit, "(A)") "output_interval = 2"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "emses_timestep = 7"
  write (unit, "(A)") "field_snapshot = ""inputs/field_snapshot.h5"""
  write (unit, "(A)") "electric = [1.0, 2.0, 3.0]"
  write (unit, "(A)") "magnetic = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = true"
  write (unit, "(A)") "electrostatic = true"
  write (unit, "(A)") "polarization = false"
  write (unit, "(A)") "image_force = false"
  write (unit, "(A)") "ion_drag = false"
  write (unit, "(A)") "near_surface = false"
  write (unit, "(A)") "[gravity]"
  write (unit, "(A)") "acceleration = [0.0, 0.0, -9.8]"
  write (unit, "(A)") "[polarization]"
  write (unit, "(A)") "factor = 0.75"
  write (unit, "(A)") "step = 0.25"
  write (unit, "(A)") "[image_force]"
  write (unit, "(A)") "factor = 0.5"
  write (unit, "(A)") "min_distance = 0.25"
  write (unit, "(A)") "[near_surface]"
  write (unit, "(A)") "factor = 0.25"
  write (unit, "(A)") "debye_length = 2.0"
  write (unit, "(A)") "cutoff_distance = 3.0"
  write (unit, "(A)") "[ion_drag]"
  write (unit, "(A)") "ion_density = 3.0"
  write (unit, "(A)") "ion_velocity = [1.0, 2.0, 3.0]"
  write (unit, "(A)") "ion_mass_amu = 2.0"
  write (unit, "(A)") "coefficient = 0.5"
  write (unit, "(A)") "thermal_speed = 4.0"
  write (unit, "(A)") "[dust]"
  write (unit, "(A)") "density = 3000.0"
  write (unit, "(A)") "[charging]"
  write (unit, "(A)") "mode = ""relaxation"""
  write (unit, "(A)") "relaxation_time_s = 2.5"
  write (unit, "(A)") "charging_lut = ""charging_lut.h5"""
  write (unit, "(A)") "[photoemission]"
  write (unit, "(A)") "current_density = 1.5"
  write (unit, "(A)") "decrease_current_according_to_incident_angle = false"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "scale = 8.0"
  write (unit, "(A)") "macro_particles_per_step = 4"
  write (unit, "(A)") "release_kernels = ""release_kernels.h5"""
  write (unit, "(A)") "[domain]"
  write (unit, "(A)") "lower = [-1.0, -2.0, -3.0]"
  write (unit, "(A)") "upper = [1.0, 2.0, 3.0]"
  write (unit, "(A)") "periodic_axes = [true, false, true]"
  write (unit, "(A)") "[collision]"
  write (unit, "(A)") "mode = ""stick"""
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""drift-config-output"""
  write (unit, "(A)") "hdf5 = ""output/dust_output.h5"""
  write (unit, "(A)") "grid_shape = [4, 5, 6]"
  write (unit, "(A)") "[parallel]"
  write (unit, "(A)") "particle_parallel = false"
  write (unit, "(A)") "nodes = [1, 3, 1]"
  write (unit, "(A)") "ohhelp_maxfrac = 75"
  write (unit, "(A)") "ohhelp_capacity_percent = 250"
  write (unit, "(A)") "ohhelp_min_local_particles = 1234"
  close (unit)

  call read_drift_config(path, config)

  call assert_equal_int("random seed", config%random_seed, 42)
  call assert_close("dt", config%dt, 0.25_dp)
  call assert_close("max_time", config%max_time, 0.75_dp)
  call assert_equal_int("max_steps", config%max_steps, 3)
  call assert_equal_int("output_interval", config%output_interval, 2)
  call assert_close_vec("electric", config%electric_field, [1.0_dp, 2.0_dp, 3.0_dp])
  call assert_close("dust density", config%dust_density, 3000.0_dp)
  call assert_true("field snapshot path resolved", trim(config%field_snapshot) == "build/inputs/field_snapshot.h5")
  call assert_close("charging time parsed in seconds", config%relaxation_time_s, 2.5_dp)
  call assert_true("charging mode parsed", trim(config%charging_mode) == "relaxation")
  call assert_true("charging lut path resolved", trim(config%charging_lut) == "build/charging_lut.h5")
  call assert_close("stochastic default threshold", config%stochastic_max_mean_per_substep, 0.25_dp)
  call assert_close("source scale", config%source_scale, 8.0_dp)
  call assert_equal_int("macro particles", config%macro_particles_per_step, 4)
  call assert_true("release kernel path resolved", trim(config%source_release_kernel) == "build/release_kernels.h5")
  call assert_true("domain configured", config%domain_configured)
  call assert_close_vec("domain lower", config%domain_lower, [-1.0_dp, -2.0_dp, -3.0_dp])
  call assert_close_vec("domain upper", config%domain_upper, [1.0_dp, 2.0_dp, 3.0_dp])
  call assert_true("periodic x parsed", config%periodic_axes(1))
  call assert_true("periodic y parsed", .not. config%periodic_axes(2))
  call assert_true("periodic z parsed", config%periodic_axes(3))
  call assert_equal_int("flux grid nx", config%flux_grid_shape(1), 4)
  call assert_equal_int("flux grid ny", config%flux_grid_shape(2), 5)
  call assert_equal_int("flux grid nz", config%flux_grid_shape(3), 6)
  call assert_close_vec("gravity", config%gravity, [0.0_dp, 0.0_dp, -9.8_dp])
  call assert_true("gravity acceleration enables gravity", config%gravity_enabled)
  call assert_true("electrostatic force parsed", config%force_electrostatic)
  call assert_true("polarization force parsed", .not. config%force_polarization)
  call assert_close("polarization factor parsed", config%polarization_factor, 0.75_dp)
  call assert_close("polarization step parsed", config%polarization_step, 0.25_dp)
  call assert_true("image force parsed", .not. config%force_image)
  call assert_close("image force factor parsed", config%image_force_factor, 0.5_dp)
  call assert_close("image force min distance parsed", config%image_force_min_distance, 0.25_dp)
  call assert_true("ion drag force parsed", .not. config%force_ion_drag)
  call assert_close("ion drag density parsed", config%ion_drag_density, 3.0_dp)
  call assert_close_vec("ion drag velocity parsed", config%ion_drag_velocity, [1.0_dp, 2.0_dp, 3.0_dp])
  call assert_close("ion drag amu mass parsed", config%ion_drag_ion_mass, 2.0_dp * 1.66053906660e-27_dp)
  call assert_close("ion drag coefficient parsed", config%ion_drag_coefficient, 0.5_dp)
  call assert_close("ion drag thermal speed parsed", config%ion_drag_thermal_speed, 4.0_dp)
  call assert_true("near surface force parsed", .not. config%force_near_surface)
  call assert_close("near surface factor parsed", config%near_surface_factor, 0.25_dp)
  call assert_close("near surface debye length parsed", config%near_surface_debye_length, 2.0_dp)
  call assert_close("near surface cutoff distance parsed", config%near_surface_cutoff_distance, 3.0_dp)
  call assert_true("collision mode parsed", trim(config%collision_mode) == "stick")
  call assert_true("output directory path resolved", trim(config%output_directory) == "build/drift-config-output")
  call assert_true("output hdf5 path resolved", trim(config%output_hdf5) == "build/output/dust_output.h5")
  call assert_true("particle parallel parsed", .not. config%particle_parallel)
  call assert_equal_int("parallel node x parsed", config%parallel_nodes(1), 1)
  call assert_equal_int("parallel node y parsed", config%parallel_nodes(2), 3)
  call assert_equal_int("parallel node z parsed", config%parallel_nodes(3), 1)
  call assert_equal_int("OhHelp maxfrac parsed", config%ohhelp_maxfrac, 75)
  call assert_equal_int("OhHelp capacity percent parsed", config%ohhelp_capacity_percent, 250)
  call assert_equal_int("OhHelp min local particles parsed", config%ohhelp_min_local_particles, 1234)

  do imode = 1, 2
    open (newunit=unit, file="build/test_charging_config.toml", status="replace", action="write")
    write (unit, "(A)") "[charging]"
    write (unit, "(A)") 'mode = "'//trim(transient_modes(imode))//'"'
    write (unit, "(A)") "stochastic_max_mean_per_substep = 0.125"
    close (unit)
    call read_drift_config("build/test_charging_config.toml", config)
    call assert_true("transient mode parsed", trim(config%charging_mode) == trim(transient_modes(imode)))
    call assert_close("stochastic threshold parsed", config%stochastic_max_mean_per_substep, 0.125_dp)
  end do

  open (newunit=unit, file=no_gravity_path, status="replace", action="write")
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = false"
  close (unit)

  call read_drift_config(no_gravity_path, config)
  call assert_true("gravity boolean parsed", .not. config%gravity_enabled)
  call assert_close_vec("disabled gravity zeroed", config%gravity, [0.0_dp, 0.0_dp, 0.0_dp])

  open (newunit=unit, file=absolute_path_config, status="replace", action="write")
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "field_snapshot = ""/tmp/drift_field_snapshot.h5"""
  write (unit, "(A)") "[charging]"
  write (unit, "(A)") "charging_lut = ""/tmp/drift_charging_lut.h5"""
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "release_kernels = ""/tmp/drift_release_kernels.h5"""
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""/tmp/drift_output"""
  write (unit, "(A)") "hdf5 = ""/tmp/drift_output/dust_output.h5"""
  close (unit)

  call read_drift_config(absolute_path_config, config)
  call assert_true("absolute field snapshot path unchanged", trim(config%field_snapshot) == "/tmp/drift_field_snapshot.h5")
  call assert_true("absolute charging lut path unchanged", trim(config%charging_lut) == "/tmp/drift_charging_lut.h5")
  call assert_true("absolute release kernel path unchanged", trim(config%source_release_kernel) == "/tmp/drift_release_kernels.h5")
  call assert_true("absolute output directory unchanged", trim(config%output_directory) == "/tmp/drift_output")
  call assert_true("absolute output hdf5 unchanged", trim(config%output_hdf5) == "/tmp/drift_output/dust_output.h5")

  open (newunit=unit, file="build/test_drift_config_unknown.toml", status="replace", action="write")
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "unknown_runtime_key = 1"
  close (unit)
  call get_command_argument(0, executable)
  call execute_command_line('"'//trim(executable)//'" --unknown-runtime-key > build/test_config_unknown.log 2>&1', &
    exitstat=exitstat)
  call assert_true("unknown runtime key rejected", exitstat /= 0)
  unknown_key_reported = .false.
  open (newunit=unit, file="build/test_config_unknown.log", status="old", action="read")
  do
    read (unit, "(A)", iostat=ios) error_line
    if (ios /= 0) exit
    unknown_key_reported = unknown_key_reported .or. index(error_line, "unknown key in drift.toml") > 0
  end do
  close (unit)
  call assert_true("unknown runtime key diagnostic", unknown_key_reported)

  print *, "test_config: all tests passed."
end program test_config
