program test_config
  use drift_config, only: read_drift_config, t_DriftConfig
  use drift_kinds, only: dp
  use test_helpers, only: assert_close, assert_close_vec, assert_equal_int, assert_true, ensure_directory
  implicit none

  type(t_DriftConfig) :: config
  integer :: unit
  character(len=*), parameter :: path = "build/test_drift_config.toml"
  character(len=*), parameter :: no_gravity_path = "build/test_drift_config_no_gravity.toml"

  call ensure_directory("build")
  open (newunit=unit, file=path, status="replace", action="write")
  write (unit, "(A)") "[run]"
  write (unit, "(A)") "n_particles = 10"
  write (unit, "(A)") "random_seed = 42"
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 0.25"
  write (unit, "(A)") "max_time = 0.75"
  write (unit, "(A)") "max_steps = 3"
  write (unit, "(A)") "output_interval = 2"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "mode = ""uniform"""
  write (unit, "(A)") "electric = [1.0, 2.0, 3.0]"
  write (unit, "(A)") "magnetic = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "field_table = ""field_table.csv"""
  write (unit, "(A)") "plasma_toml = ""plasma.toml"""
  write (unit, "(A)") "emses_output_directory = ""emses-out"""
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = [0.0, 0.0, -9.8]"
  write (unit, "(A)") "electrostatic = true"
  write (unit, "(A)") "polarization = false"
  write (unit, "(A)") "polarization_factor = 0.75"
  write (unit, "(A)") "polarization_step = 0.25"
  write (unit, "(A)") "image_force = false"
  write (unit, "(A)") "image_force_factor = 0.5"
  write (unit, "(A)") "image_force_min_distance = 0.25"
  write (unit, "(A)") "ion_drag = false"
  write (unit, "(A)") "near_surface_correction = false"
  write (unit, "(A)") "near_surface_factor = 0.25"
  write (unit, "(A)") "near_surface_debye_length = 2.0"
  write (unit, "(A)") "near_surface_cutoff_distance = 3.0"
  write (unit, "(A)") "[ion_drag]"
  write (unit, "(A)") "ion_density = 3.0"
  write (unit, "(A)") "ion_velocity = [1.0, 2.0, 3.0]"
  write (unit, "(A)") "ion_mass_amu = 2.0"
  write (unit, "(A)") "coefficient = 0.5"
  write (unit, "(A)") "thermal_speed = 4.0"
  write (unit, "(A)") "[dust]"
  write (unit, "(A)") "radius = 2.0e-6"
  write (unit, "(A)") "size_bins = [1.0e-6, 2.0e-6]"
  write (unit, "(A)") "radius_edges = [0.5e-6, 1.5e-6, 2.5e-6]"
  write (unit, "(A)") "size_weights = [1.0, 3.0]"
  write (unit, "(A)") "radius_sampling = ""log_uniform"""
  write (unit, "(A)") "density = 3000.0"
  write (unit, "(A)") "mass = 4.0"
  write (unit, "(A)") "charge = 5.0"
  write (unit, "(A)") "[charging]"
  write (unit, "(A)") "mode = ""relaxation"""
  write (unit, "(A)") "charging_table = ""charging_table.csv"""
  write (unit, "(A)") "charging_lut = ""charging_lut.h5"""
  write (unit, "(A)") "[photoemission]"
  write (unit, "(A)") "explicit_charging = true"
  write (unit, "(A)") "current_density = 1.5"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "flux = 8.0"
  write (unit, "(A)") "macro_particles_per_step = 4"
  write (unit, "(A)") "position = [0.0, 1.0, 2.0]"
  write (unit, "(A)") "velocity = [3.0, 4.0, 5.0]"
  write (unit, "(A)") "launch_table = ""launch_table.csv"""
  write (unit, "(A)") "release_kernels = ""release_kernels.h5"""
  write (unit, "(A)") "launch_table_repeat = false"
  write (unit, "(A)") "[domain]"
  write (unit, "(A)") "lower = [-1.0, -2.0, -3.0]"
  write (unit, "(A)") "upper = [1.0, 2.0, 3.0]"
  write (unit, "(A)") "periodic_axes = [true, false, true]"
  write (unit, "(A)") "grid_shape = [4, 5, 6]"
  write (unit, "(A)") "[collision]"
  write (unit, "(A)") "mode = ""stick"""
  write (unit, "(A)") "finbound_table = ""finbound_table.csv"""
  write (unit, "(A)") "surface_table = ""surface_table.csv"""
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-config-output"""
  write (unit, "(A)") "raw_csv = true"
  write (unit, "(A)") "hdf5 = ""output/dust_output.h5"""
  write (unit, "(A)") "[parallel]"
  write (unit, "(A)") "particle_parallel = false"
  write (unit, "(A)") "mpi_particle_split = true"
  write (unit, "(A)") "rank = 1"
  write (unit, "(A)") "world_size = 3"
  close (unit)

  call read_drift_config(path, config)

  call assert_equal_int("run particles", config%run_n_particles, 10)
  call assert_equal_int("random seed", config%random_seed, 42)
  call assert_close("dt", config%dt, 0.25_dp)
  call assert_close("max_time", config%max_time, 0.75_dp)
  call assert_equal_int("max_steps", config%max_steps, 3)
  call assert_equal_int("output_interval", config%output_interval, 2)
  call assert_close_vec("electric", config%electric_field, [1.0_dp, 2.0_dp, 3.0_dp])
  call assert_true("field table parsed", trim(config%field_table) == "field_table.csv")
  call assert_close("dust radius", config%dust_radius, 1.0e-6_dp)
  call assert_true("dust radius bins parsed", allocated(config%dust_radius_bins))
  call assert_true("dust radius edges parsed", allocated(config%dust_radius_edges))
  call assert_true("dust size weights parsed", allocated(config%dust_size_weights))
  call assert_equal_int("dust radius bin count", size(config%dust_radius_bins), 2)
  call assert_equal_int("dust radius edge count", size(config%dust_radius_edges), 3)
  call assert_true("radius sampling parsed", trim(config%dust_radius_sampling) == "log_uniform")
  call assert_close("dust size weight", config%dust_size_weights(2), 3.0_dp)
  call assert_close("dust mass", config%dust_mass, 4.0_dp)
  call assert_close("dust charge", config%dust_charge, 5.0_dp)
  call assert_true("charging mode parsed", trim(config%charging_mode) == "relaxation")
  call assert_true("charging table parsed", trim(config%charging_table) == "charging_table.csv")
  call assert_true("charging lut parsed", trim(config%charging_lut) == "charging_lut.h5")
  call assert_true("explicit photoemission parsed", config%photoemission_explicit_charging)
  call assert_close("photoemission current density", config%photoemission_current_density, 1.5_dp)
  call assert_close("source flux", config%source_flux, 8.0_dp)
  call assert_equal_int("macro particles", config%macro_particles_per_step, 4)
  call assert_close_vec("source position", config%source_position, [0.0_dp, 1.0_dp, 2.0_dp])
  call assert_true("launch table parsed", trim(config%source_launch_table) == "launch_table.csv")
  call assert_true("release kernel parsed", trim(config%source_release_kernel) == "release_kernels.h5")
  call assert_true("launch table repeat parsed", .not. config%source_launch_table_repeat)
  call assert_true("domain configured", config%domain_configured)
  call assert_close_vec("domain lower", config%domain_lower, [-1.0_dp, -2.0_dp, -3.0_dp])
  call assert_close_vec("domain upper", config%domain_upper, [1.0_dp, 2.0_dp, 3.0_dp])
  call assert_true("periodic x parsed", config%periodic_axes(1))
  call assert_true("periodic y parsed", .not. config%periodic_axes(2))
  call assert_true("periodic z parsed", config%periodic_axes(3))
  call assert_equal_int("flux grid nx", config%flux_grid_shape(1), 4)
  call assert_equal_int("flux grid ny", config%flux_grid_shape(2), 5)
  call assert_equal_int("flux grid nz", config%flux_grid_shape(3), 6)
  call assert_true("plasma toml parsed", trim(config%plasma_toml) == "plasma.toml")
  call assert_true("emses output parsed", trim(config%emses_output_directory) == "emses-out")
  call assert_close_vec("gravity", config%gravity, [0.0_dp, 0.0_dp, -9.8_dp])
  call assert_true("gravity vector enables gravity", config%gravity_enabled)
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
  call assert_true("collision surface parsed", trim(config%collision_surface_table) == "surface_table.csv")
  call assert_true("output hdf5 parsed", trim(config%output_hdf5) == "output/dust_output.h5")
  call assert_true("output raw csv parsed", config%output_raw_csv)
  call assert_true("particle parallel parsed", .not. config%particle_parallel)
  call assert_true("mpi split parsed", config%mpi_particle_split)
  call assert_equal_int("parallel rank parsed", config%parallel_rank, 1)
  call assert_equal_int("parallel world size parsed", config%parallel_world_size, 3)

  open (newunit=unit, file=no_gravity_path, status="replace", action="write")
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = false"
  close (unit)

  call read_drift_config(no_gravity_path, config)
  call assert_true("gravity boolean parsed", .not. config%gravity_enabled)
  call assert_close_vec("disabled gravity zeroed", config%gravity, [0.0_dp, 0.0_dp, 0.0_dp])

  print *, "test_config: all tests passed."
end program test_config
