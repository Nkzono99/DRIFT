program test_fortran_runner
  use drift_config, only: read_drift_config, t_DriftConfig
  use drift_kinds, only: dp
  use drift_simulator, only: run_configured_simulation
  use test_helpers, only: assert_close, assert_equal_int, assert_true, ensure_directory
  implicit none

  type(t_DriftConfig) :: config
  integer :: unit
  integer :: ios
  integer :: nlines
  logical :: found_escape_rate
  logical :: found_active_rate
  logical :: found_escape_boundary
  logical :: found_mean_flight_time
  logical :: found_mean_velocity
  logical :: found_trajectory_header
  logical :: found_source_time
  logical :: found_flux_header
  logical :: found_generated_header
  logical :: found_launch_table_weight
  logical :: found_field_table_position
  logical :: found_charging_table_charge
  logical :: found_surface_collision
  logical :: found_finbound_collision
  logical :: found_photoelectron_charge
  logical :: found_accumulation_header
  logical :: found_impact_rate
  logical :: found_sticking_boundary
  logical :: found_surface_generated_flux
  logical :: found_source_sink_matrix
  logical :: found_mpi_rank
  logical :: found_local_macro
  logical :: found_mpi_emission
  integer :: flux_lines
  integer :: row_particle_id
  integer :: row_step
  integer :: row_cell_id
  integer :: row_source_face
  integer :: row_size_bin
  integer :: row_status
  real(dp) :: row_time
  real(dp) :: row_x
  real(dp) :: row_y
  real(dp) :: row_z
  real(dp) :: row_vx
  real(dp) :: row_vy
  real(dp) :: row_vz
  real(dp) :: row_charge
  real(dp) :: row_psi
  real(dp) :: row_weight
  real(dp) :: row_radius
  real(dp) :: row_mass
  real(dp) :: row_source_time
  real(dp) :: disabled_electrostatic_x
  real(dp) :: disabled_electrostatic_vx
  real(dp) :: polarization_vx
  real(dp) :: ion_drag_vx
  real(dp) :: image_force_vz
  real(dp) :: near_surface_vz
  character(len=512) :: line
  character(len=*), parameter :: path = "build/test_fortran_runner.toml"
  character(len=*), parameter :: impact_path = "build/test_fortran_runner_impact.toml"
  character(len=*), parameter :: table_path = "build/test_fortran_runner_table.toml"
  character(len=*), parameter :: field_path = "build/test_fortran_runner_field.toml"
  character(len=*), parameter :: polarization_path = "build/test_fortran_runner_polarization.toml"
  character(len=*), parameter :: electrostatic_path = "build/test_fortran_runner_no_electrostatic.toml"
  character(len=*), parameter :: ion_drag_path = "build/test_fortran_runner_ion_drag.toml"
  character(len=*), parameter :: image_path = "build/test_fortran_runner_image.toml"
  character(len=*), parameter :: near_surface_path = "build/test_fortran_runner_near_surface.toml"
  character(len=*), parameter :: charge_path = "build/test_fortran_runner_charge.toml"
  character(len=*), parameter :: surface_path = "build/test_fortran_runner_surface.toml"
  character(len=*), parameter :: finbound_path = "build/test_fortran_runner_finbound.toml"
  character(len=*), parameter :: photo_path = "build/test_fortran_runner_photo.toml"
  character(len=*), parameter :: mpi_path = "build/test_fortran_runner_mpi.toml"

  call ensure_directory("build")
  open (newunit=unit, file=path, status="replace", action="write")
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 0.5"
  write (unit, "(A)") "max_steps = 2"
  write (unit, "(A)") "output_interval = 1"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "electric = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[dust]"
  write (unit, "(A)") "mass = 1.0"
  write (unit, "(A)") "charge = 0.0"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "flux = 4.0"
  write (unit, "(A)") "macro_particles_per_step = 2"
  write (unit, "(A)") "position = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "velocity = [1.0, 0.0, 0.0]"
  write (unit, "(A)") "[domain]"
  write (unit, "(A)") "lower = [0.0, -1.0, -1.0]"
  write (unit, "(A)") "upper = [0.75, 1.0, 1.0]"
  write (unit, "(A)") "periodic_axes = [false, false, false]"
  write (unit, "(A)") "grid_shape = [2, 1, 1]"
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-runner-output"""
  write (unit, "(A)") "raw_csv = true"
  close (unit)

  call read_drift_config(path, config)
  call run_configured_simulation(config)

  open (newunit=unit, file="build/drift-runner-output/dust_trajectories.csv", status="old", action="read")
  nlines = 0
  found_trajectory_header = .false.
  found_source_time = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    nlines = nlines + 1
    if (index(line, "psi") > 0 .and. index(line, "cell_id") > 0 .and. &
        index(line, "source_time") > 0) found_trajectory_header = .true.
    if (index(line, "5.0000000000000000E-01") > 0) found_source_time = .true.
  end do
  close (unit)

  call assert_equal_int("trajectory csv line count", nlines, 13)
  call assert_true("trajectory csv psi, cell id, and source time header", found_trajectory_header)
  call assert_true("trajectory csv source time", found_source_time)
  call assert_equal_int("particle count", config%macro_particles_per_step * (config%max_steps + 1), 6)
  call assert_close("particle weight", config%source_flux * config%dt / real(config%macro_particles_per_step, dp), 1.0_dp)

  open (newunit=unit, file="build/drift-runner-output/drift_diagnostics.txt", status="old", action="read")
  found_escape_rate = .false.
  found_active_rate = .false.
  found_escape_boundary = .false.
  found_mean_flight_time = .false.
  found_mean_velocity = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "total_escape_rate=") == 1 .and. index(line, "2.0000000000000000E+00") > 0) then
      found_escape_rate = .true.
    end if
    if (index(line, "active_rate=") == 1 .and. index(line, "4.0000000000000000E+00") > 0) then
      found_active_rate = .true.
    end if
    if (index(line, "escape_boundary_count=") == 1 .and. index(line, "2.0000000000000000E+00") > 0) then
      found_escape_boundary = .true.
    end if
    if (index(line, "mean_flight_time=") == 1 .and. index(line, "5.0000000000000000E-01") > 0) then
      found_mean_flight_time = .true.
    end if
    if (index(line, "mean_velocity=") == 1 .and. index(line, "1.0000000000000000E+00") > 0) then
      found_mean_velocity = .true.
    end if
  end do
  close (unit)
  call assert_true("escape rate diagnostic", found_escape_rate)
  call assert_true("active rate diagnostic", found_active_rate)
  call assert_true("escape boundary diagnostic", found_escape_boundary)
  call assert_true("mean flight time diagnostic", found_mean_flight_time)
  call assert_true("mean velocity diagnostic", found_mean_velocity)

  open (newunit=unit, file=mpi_path, status="replace", action="write")
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 1.0"
  write (unit, "(A)") "max_steps = 0"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "electric = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[dust]"
  write (unit, "(A)") "mass = 1.0"
  write (unit, "(A)") "charge = 0.0"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "flux = 10.0"
  write (unit, "(A)") "macro_particles_per_step = 5"
  write (unit, "(A)") "position = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "velocity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[parallel]"
  write (unit, "(A)") "rank = 1"
  write (unit, "(A)") "world_size = 2"
  write (unit, "(A)") "mpi_particle_split = true"
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-mpi-output"""
  write (unit, "(A)") "raw_csv = true"
  close (unit)

  call read_drift_config(mpi_path, config)
  call run_configured_simulation(config)

  open (newunit=unit, file="build/drift-mpi-output/rank_000001/dust_trajectories.csv", status="old", action="read")
  nlines = 0
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    nlines = nlines + 1
  end do
  close (unit)
  call assert_equal_int("mpi rank trajectory lines", nlines, 3)

  open (newunit=unit, file="build/drift-mpi-output/rank_000001/drift_diagnostics.txt", status="old", action="read")
  found_mpi_rank = .false.
  found_local_macro = .false.
  found_mpi_emission = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "mpi_rank=1") == 1) found_mpi_rank = .true.
    if (index(line, "local_macro_particles_per_step=2") == 1) found_local_macro = .true.
    if (index(line, "total_emission_rate=") == 1 .and. index(line, "4.0000000000000000E+00") > 0) then
      found_mpi_emission = .true.
    end if
  end do
  close (unit)
  call assert_true("mpi rank diagnostic", found_mpi_rank)
  call assert_true("mpi local macro diagnostic", found_local_macro)
  call assert_true("mpi split emission weight", found_mpi_emission)

  open (newunit=unit, file="build/drift-runner-output/dust_flux.csv", status="old", action="read")
  flux_lines = 0
  found_flux_header = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    flux_lines = flux_lines + 1
    if (index(line, "size_bin") > 0 .and. index(line, "solid_volume_fraction") > 0 .and. &
        index(line, "Jx") > 0 .and. index(line, "Vx") > 0) then
      found_flux_header = .true.
    end if
  end do
  close (unit)
  call assert_equal_int("flux csv line count", flux_lines, 3)
  call assert_true("flux csv header", found_flux_header)

  open (newunit=unit, file="build/drift-runner-output/generated_dust.csv", status="old", action="read")
  found_generated_header = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "source_face") > 0 .and. index(line, "size_bin") > 0 .and. &
        index(line, "generated_volume_flux") > 0) then
      found_generated_header = .true.
    end if
  end do
  close (unit)
  call assert_true("generated csv header", found_generated_header)

  open (newunit=unit, file="build/drift-runner-output/accumulation_map.csv", status="old", action="read")
  found_accumulation_header = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "size_bin") > 0 .and. index(line, "sticking_volume_flux") > 0 .and. &
        index(line, "mean_impact_velocity") > 0) then
      found_accumulation_header = .true.
    end if
  end do
  close (unit)
  call assert_true("accumulation csv header", found_accumulation_header)

  open (newunit=unit, file=impact_path, status="replace", action="write")
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 0.5"
  write (unit, "(A)") "max_steps = 1"
  write (unit, "(A)") "output_interval = 1"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "electric = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[dust]"
  write (unit, "(A)") "mass = 1.0"
  write (unit, "(A)") "charge = 2.0"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "flux = 10.0"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "position = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "velocity = [0.0, 0.0, -3.0]"
  write (unit, "(A)") "[domain]"
  write (unit, "(A)") "lower = [-1.0, -1.0, -1.0]"
  write (unit, "(A)") "upper = [1.0, 1.0, 1.0]"
  write (unit, "(A)") "grid_shape = [1, 1, 1]"
  write (unit, "(A)") "[collision]"
  write (unit, "(A)") "mode = ""stick"""
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-impact-output"""
  write (unit, "(A)") "raw_csv = true"
  close (unit)

  call read_drift_config(impact_path, config)
  call run_configured_simulation(config)

  open (newunit=unit, file="build/drift-impact-output/drift_diagnostics.txt", status="old", action="read")
  found_impact_rate = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "total_impact_rate=") == 1 .and. index(line, "5.0000000000000000E+00") > 0) then
      found_impact_rate = .true.
    end if
  end do
  close (unit)
  call assert_true("impact rate diagnostic", found_impact_rate)

  open (newunit=unit, file="build/drift-impact-output/accumulation_map.csv", status="old", action="read")
  found_sticking_boundary = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "z_min") > 0 .and. index(line, "5.0000000000000000E+00") > 0) then
      found_sticking_boundary = .true.
    end if
  end do
  close (unit)
  call assert_true("z_min sticking accumulation", found_sticking_boundary)

  open (newunit=unit, file="build/launch_table.csv", status="replace", action="write")
  write (unit, "(A)") "x,y,z,vx,vy,vz,radius,mass,charge,weight_rate,source_face,size_bin"
  write (unit, "(A)") "1.0,2.0,3.0,0.0,0.0,0.0,2.0,8.0,4.0,3.0,7,2"
  close (unit)

  open (newunit=unit, file=table_path, status="replace", action="write")
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 0.5"
  write (unit, "(A)") "max_steps = 0"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "electric = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "launch_table = ""build/launch_table.csv"""
  write (unit, "(A)") "launch_table_repeat = false"
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-table-output"""
  write (unit, "(A)") "raw_csv = true"
  close (unit)

  call read_drift_config(table_path, config)
  call run_configured_simulation(config)

  open (newunit=unit, file="build/drift-table-output/generated_dust.csv", status="old", action="read")
  found_launch_table_weight = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "1.5000000000000000E+00") > 0 .and. &
        index(line, "6.0000000000000000E+00") > 0) then
      found_launch_table_weight = .true.
    end if
  end do
  close (unit)
  call assert_true("launch table generated weight and charge", found_launch_table_weight)

  open (newunit=unit, file="build/field_table.csv", status="replace", action="write")
  write (unit, "(A)") "i,j,k,x,y,z,Ex,Ey,Ez"
  write (unit, "(A)") "0,0,0,0.0,0.0,0.0,0.0,0.0,0.0"
  write (unit, "(A)") "1,0,0,1.0,0.0,0.0,2.0,0.0,0.0"
  close (unit)

  open (newunit=unit, file=field_path, status="replace", action="write")
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 1.0"
  write (unit, "(A)") "max_steps = 1"
  write (unit, "(A)") "output_interval = 1"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "field_table = ""build/field_table.csv"""
  write (unit, "(A)") "magnetic = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[dust]"
  write (unit, "(A)") "mass = 1.0"
  write (unit, "(A)") "charge = 1.0"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "flux = 1.0"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "end_step = 0"
  write (unit, "(A)") "position = [0.5, 0.0, 0.0]"
  write (unit, "(A)") "velocity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-field-output"""
  write (unit, "(A)") "raw_csv = true"
  close (unit)

  call read_drift_config(field_path, config)
  call run_configured_simulation(config)

  open (newunit=unit, file="build/drift-field-output/dust_trajectories.csv", status="old", action="read")
  found_field_table_position = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "1.5000000000000000E+00") > 0) found_field_table_position = .true.
  end do
  close (unit)
  call assert_true("field table interpolation advances particle", found_field_table_position)

  open (newunit=unit, file=polarization_path, status="replace", action="write")
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 1.0"
  write (unit, "(A)") "max_steps = 1"
  write (unit, "(A)") "output_interval = 1"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "field_table = ""build/field_table.csv"""
  write (unit, "(A)") "magnetic = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "polarization = true"
  write (unit, "(A)") "polarization_factor = 1.0"
  write (unit, "(A)") "polarization_step = 0.25"
  write (unit, "(A)") "[dust]"
  write (unit, "(A)") "radius = 100.0"
  write (unit, "(A)") "mass = 1.0"
  write (unit, "(A)") "charge = 0.0"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "flux = 1.0"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "end_step = 0"
  write (unit, "(A)") "position = [0.5, 0.0, 0.0]"
  write (unit, "(A)") "velocity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-polarization-output"""
  write (unit, "(A)") "raw_csv = true"
  close (unit)

  call read_drift_config(polarization_path, config)
  call run_configured_simulation(config)

  polarization_vx = -1.0_dp
  open (newunit=unit, file="build/drift-polarization-output/dust_trajectories.csv", status="old", action="read")
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "particle_id") > 0) cycle
    read (line, *, iostat=ios) row_particle_id, row_step, row_time, &
      row_x, row_y, row_z, row_vx, row_vy, row_vz, row_charge, row_psi, row_cell_id, &
      row_weight, row_radius, row_mass, row_source_time, row_source_face, row_size_bin, row_status
    if (ios == 0 .and. row_step == 1) polarization_vx = row_vx
  end do
  close (unit)
  call assert_close( &
    "polarization accelerates Fortran particle", polarization_vx, &
    8.0_dp * acos(-1.0_dp) * 8.8541878128e-12_dp * 100.0_dp**3 &
  )

  open (newunit=unit, file=electrostatic_path, status="replace", action="write")
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 1.0"
  write (unit, "(A)") "max_steps = 1"
  write (unit, "(A)") "output_interval = 1"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "electric = [1.0, 0.0, 0.0]"
  write (unit, "(A)") "magnetic = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "electrostatic = false"
  write (unit, "(A)") "[dust]"
  write (unit, "(A)") "mass = 1.0"
  write (unit, "(A)") "charge = 1.0"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "flux = 1.0"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "end_step = 0"
  write (unit, "(A)") "position = [0.25, 0.0, 0.0]"
  write (unit, "(A)") "velocity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-no-electrostatic-output"""
  write (unit, "(A)") "raw_csv = true"
  close (unit)

  call read_drift_config(electrostatic_path, config)
  call run_configured_simulation(config)

  disabled_electrostatic_x = -1.0_dp
  disabled_electrostatic_vx = -1.0_dp
  open (newunit=unit, file="build/drift-no-electrostatic-output/dust_trajectories.csv", status="old", action="read")
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "particle_id") > 0) cycle
    read (line, *, iostat=ios) row_particle_id, row_step, row_time, &
      row_x, row_y, row_z, row_vx, row_vy, row_vz, row_charge, row_psi, row_cell_id, &
      row_weight, row_radius, row_mass, row_source_time, row_source_face, row_size_bin, row_status
    if (ios == 0 .and. row_step == 1) then
      disabled_electrostatic_x = row_x
      disabled_electrostatic_vx = row_vx
    end if
  end do
  close (unit)
  call assert_close("electrostatic false keeps x position", disabled_electrostatic_x, 0.25_dp)
  call assert_close("electrostatic false keeps x velocity", disabled_electrostatic_vx, 0.0_dp)

  open (newunit=unit, file=ion_drag_path, status="replace", action="write")
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 1.0"
  write (unit, "(A)") "max_steps = 1"
  write (unit, "(A)") "output_interval = 1"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "electric = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "magnetic = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "ion_drag = true"
  write (unit, "(A)") "[ion_drag]"
  write (unit, "(A)") "ion_density = 1.0"
  write (unit, "(A)") "ion_velocity = [1.0, 0.0, 0.0]"
  write (unit, "(A)") "ion_mass = 1.0"
  write (unit, "(A)") "coefficient = 1.0"
  write (unit, "(A)") "thermal_speed = 0.0"
  write (unit, "(A)") "[dust]"
  write (unit, "(A)") "radius = 1.0"
  write (unit, "(A)") "mass = 1.0"
  write (unit, "(A)") "charge = 0.0"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "flux = 1.0"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "end_step = 0"
  write (unit, "(A)") "position = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "velocity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-ion-drag-output"""
  write (unit, "(A)") "raw_csv = true"
  close (unit)

  call read_drift_config(ion_drag_path, config)
  call run_configured_simulation(config)

  ion_drag_vx = -1.0_dp
  open (newunit=unit, file="build/drift-ion-drag-output/dust_trajectories.csv", status="old", action="read")
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "particle_id") > 0) cycle
    read (line, *, iostat=ios) row_particle_id, row_step, row_time, &
      row_x, row_y, row_z, row_vx, row_vy, row_vz, row_charge, row_psi, row_cell_id, &
      row_weight, row_radius, row_mass, row_source_time, row_source_face, row_size_bin, row_status
    if (ios == 0 .and. row_step == 1) ion_drag_vx = row_vx
  end do
  close (unit)
  call assert_close("ion drag accelerates Fortran particle", ion_drag_vx, acos(-1.0_dp))

  open (newunit=unit, file="build/charging_table.csv", status="replace", action="write")
  write (unit, "(A)") "node,i,j,k,x,y,z,size_bin,radius,psi_eq,tau_Q"
  write (unit, "(A)") "0,0,0,0,0.0,0.0,0.0,0,1.0e-6,1.0,0.0"
  close (unit)

  open (newunit=unit, file=charge_path, status="replace", action="write")
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 1.0"
  write (unit, "(A)") "max_steps = 1"
  write (unit, "(A)") "output_interval = 1"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "electric = [1.0, 0.0, 0.0]"
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[dust]"
  write (unit, "(A)") "radius = 2.0e-6"
  write (unit, "(A)") "mass = 1.0"
  write (unit, "(A)") "charge = 0.0"
  write (unit, "(A)") "[charging]"
  write (unit, "(A)") "mode = ""equilibrium"""
  write (unit, "(A)") "charging_table = ""build/charging_table.csv"""
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "flux = 1.0"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "end_step = 0"
  write (unit, "(A)") "position = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "velocity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-charge-output"""
  write (unit, "(A)") "raw_csv = true"
  close (unit)

  call read_drift_config(charge_path, config)
  call run_configured_simulation(config)

  open (newunit=unit, file="build/drift-charge-output/dust_trajectories.csv", status="old", action="read")
  found_charging_table_charge = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "particle_id") > 0) cycle
    read (line, *, iostat=ios) row_particle_id, row_step, row_time, &
      row_x, row_y, row_z, row_vx, row_vy, row_vz, row_charge, row_psi, row_cell_id, &
      row_weight, row_radius, row_mass, row_source_time, row_source_face, row_size_bin, row_status
    if (ios == 0 .and. row_step == 1) then
      found_charging_table_charge = .true.
      call assert_close( &
        "charging table equilibrium charge uses particle radius", &
        row_charge, &
        4.0_dp * acos(-1.0_dp) * 8.8541878128e-12_dp * 2.0e-6_dp &
      )
    end if
  end do
  close (unit)
  call assert_true("charging table equilibrium charge row", found_charging_table_charge)

  open (newunit=unit, file="build/surface_table.csv", status="replace", action="write")
  write (unit, "(A)") "face_id,x0,y0,z0,x1,y1,z1,x2,y2,z2,area,nx,ny,nz,"// &
    "surface_phi,surface_charge_density,illumination_flag,solar_incidence_angle"
  write (unit, "(A)") "0,-1.0,-1.0,0.0,1.0,-1.0,0.0,0.0,1.0,0.0,2.0,0.0,0.0,1.0,0.0,0.0,1,0.0"
  close (unit)

  open (newunit=unit, file="build/charged_surface_table.csv", status="replace", action="write")
  write (unit, "(A)") "face_id,x0,y0,z0,x1,y1,z1,x2,y2,z2,area,nx,ny,nz,"// &
    "surface_phi,surface_charge_density,illumination_flag,solar_incidence_angle"
  write (unit, "(A)") &
    "0,-1.0,-1.0,0.0,1.0,-1.0,0.0,0.0,1.0,0.0,2.0,0.0,0.0,1.0,0.0,1.77083756256e-11,1,0.0"
  close (unit)

  open (newunit=unit, file="build/finbound_table.csv", status="replace", action="write")
  write (unit, "(A)") "primitive_id,type,tag,p0,p1,p2,p3,p4,p5,p6,p7,p8,p9,p10,p11"
  write (unit, "(A)") "0,plane_z,0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0"
  close (unit)

  open (newunit=unit, file=image_path, status="replace", action="write")
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 1.0"
  write (unit, "(A)") "max_steps = 1"
  write (unit, "(A)") "output_interval = 1"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "electric = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "magnetic = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "electrostatic = false"
  write (unit, "(A)") "image_force = true"
  write (unit, "(A)") "image_force_factor = 1.0"
  write (unit, "(A)") "[dust]"
  write (unit, "(A)") "mass = 1.0"
  write (unit, "(A)") "charge = 1.0e-6"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "flux = 1.0"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "end_step = 0"
  write (unit, "(A)") "position = [0.0, 0.0, 1.0]"
  write (unit, "(A)") "velocity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[collision]"
  write (unit, "(A)") "surface_table = ""build/surface_table.csv"""
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-image-output"""
  write (unit, "(A)") "raw_csv = true"
  close (unit)

  call read_drift_config(image_path, config)
  call run_configured_simulation(config)

  image_force_vz = 1.0_dp
  open (newunit=unit, file="build/drift-image-output/dust_trajectories.csv", status="old", action="read")
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "particle_id") > 0) cycle
    read (line, *, iostat=ios) row_particle_id, row_step, row_time, &
      row_x, row_y, row_z, row_vx, row_vy, row_vz, row_charge, row_psi, row_cell_id, &
      row_weight, row_radius, row_mass, row_source_time, row_source_face, row_size_bin, row_status
    if (ios == 0 .and. row_step == 1) image_force_vz = row_vz
  end do
  close (unit)
  call assert_close( &
    "image force accelerates Fortran particle", image_force_vz, &
    -((1.0e-6_dp)**2) / (16.0_dp * acos(-1.0_dp) * 8.8541878128e-12_dp) &
  )

  open (newunit=unit, file=near_surface_path, status="replace", action="write")
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 1.0"
  write (unit, "(A)") "max_steps = 1"
  write (unit, "(A)") "output_interval = 1"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "electric = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "magnetic = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "electrostatic = false"
  write (unit, "(A)") "near_surface = true"
  write (unit, "(A)") "near_surface_factor = 1.0"
  write (unit, "(A)") "[near_surface]"
  write (unit, "(A)") "cutoff_distance = 2.0"
  write (unit, "(A)") "[dust]"
  write (unit, "(A)") "mass = 1.0"
  write (unit, "(A)") "charge = 1.0"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "flux = 1.0"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "end_step = 0"
  write (unit, "(A)") "position = [0.0, 0.0, 1.0]"
  write (unit, "(A)") "velocity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[collision]"
  write (unit, "(A)") "surface_table = ""build/charged_surface_table.csv"""
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-near-surface-output"""
  write (unit, "(A)") "raw_csv = true"
  close (unit)

  call read_drift_config(near_surface_path, config)
  call run_configured_simulation(config)

  near_surface_vz = -1.0_dp
  open (newunit=unit, file="build/drift-near-surface-output/dust_trajectories.csv", status="old", action="read")
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "particle_id") > 0) cycle
    read (line, *, iostat=ios) row_particle_id, row_step, row_time, &
      row_x, row_y, row_z, row_vx, row_vy, row_vz, row_charge, row_psi, row_cell_id, &
      row_weight, row_radius, row_mass, row_source_time, row_source_face, row_size_bin, row_status
    if (ios == 0 .and. row_step == 1) near_surface_vz = row_vz
  end do
  close (unit)
  call assert_close("near-surface correction accelerates Fortran particle", near_surface_vz, 1.0_dp)

  open (newunit=unit, file=surface_path, status="replace", action="write")
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 1.0"
  write (unit, "(A)") "max_steps = 1"
  write (unit, "(A)") "output_interval = 1"
  write (unit, "(A)") "surface_detection_substep = 0.25"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "electric = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[dust]"
  write (unit, "(A)") "mass = 1.0"
  write (unit, "(A)") "charge = 0.0"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "flux = 1.0"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "end_step = 0"
  write (unit, "(A)") "position = [0.0, 0.0, 1.0]"
  write (unit, "(A)") "velocity = [0.0, 0.0, -2.0]"
  write (unit, "(A)") "[collision]"
  write (unit, "(A)") "mode = ""stick"""
  write (unit, "(A)") "surface_table = ""build/surface_table.csv"""
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-surface-output"""
  write (unit, "(A)") "raw_csv = true"
  close (unit)

  call read_drift_config(surface_path, config)
  call assert_close("surface detection substep config", config%surface_detection_substep, 0.25_dp)
  call run_configured_simulation(config)

  open (newunit=unit, file="build/drift-surface-output/accumulation_map.csv", status="old", action="read")
  found_surface_collision = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "surface_0") > 0 .and. index(line, "1.0000000000000000E+00") > 0) then
      found_surface_collision = .true.
    end if
  end do
  close (unit)
  call assert_true("surface table collision accumulation", found_surface_collision)

  open (newunit=unit, file="build/drift-surface-output/generated_dust.csv", status="old", action="read")
  found_surface_generated_flux = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "0,0") == 1 .and. index(line, "5.0000000000000000E-01") > 0) then
      found_surface_generated_flux = .true.
    end if
  end do
  close (unit)
  call assert_true("surface generated flux uses face area", found_surface_generated_flux)

  open (newunit=unit, file="build/drift-surface-output/source_to_sink_matrix.csv", status="old", action="read")
  found_source_sink_matrix = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "0,0") == 1 .and. index(line, "1.0000000000000000E+00") > 0) then
      found_source_sink_matrix = .true.
    end if
  end do
  close (unit)
  call assert_true("surface source-to-sink matrix", found_source_sink_matrix)

  open (newunit=unit, file=finbound_path, status="replace", action="write")
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 1.0"
  write (unit, "(A)") "max_steps = 1"
  write (unit, "(A)") "output_interval = 1"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "electric = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[dust]"
  write (unit, "(A)") "mass = 1.0"
  write (unit, "(A)") "charge = 0.0"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "flux = 1.0"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "end_step = 0"
  write (unit, "(A)") "position = [0.0, 0.0, 1.0]"
  write (unit, "(A)") "velocity = [0.0, 0.0, -2.0]"
  write (unit, "(A)") "[collision]"
  write (unit, "(A)") "mode = ""stick"""
  write (unit, "(A)") "finbound_table = ""build/finbound_table.csv"""
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-finbound-output"""
  write (unit, "(A)") "raw_csv = true"
  close (unit)

  call read_drift_config(finbound_path, config)
  call run_configured_simulation(config)

  open (newunit=unit, file="build/drift-finbound-output/drift_diagnostics.txt", status="old", action="read")
  found_finbound_collision = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "total_impact_rate=") == 1 .and. index(line, "1.0000000000000000E+00") > 0) then
      found_finbound_collision = .true.
    end if
  end do
  close (unit)
  call assert_true("finbound table collision impact", found_finbound_collision)

  open (newunit=unit, file=photo_path, status="replace", action="write")
  write (unit, "(A)") "[time]"
  write (unit, "(A)") "dt = 1.0"
  write (unit, "(A)") "max_steps = 1"
  write (unit, "(A)") "output_interval = 1"
  write (unit, "(A)") "[fields]"
  write (unit, "(A)") "electric = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[forces]"
  write (unit, "(A)") "gravity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[dust]"
  write (unit, "(A)") "radius = 1.0"
  write (unit, "(A)") "mass = 1.0"
  write (unit, "(A)") "charge = 0.0"
  write (unit, "(A)") "[photoemission]"
  write (unit, "(A)") "explicit_charging = true"
  write (unit, "(A)") "current_density = 2.0"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "flux = 1.0"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "end_step = 0"
  write (unit, "(A)") "position = [0.0, 0.0, 1.0]"
  write (unit, "(A)") "velocity = [0.0, 0.0, 0.0]"
  write (unit, "(A)") "[collision]"
  write (unit, "(A)") "surface_table = ""build/surface_table.csv"""
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-photo-output"""
  write (unit, "(A)") "raw_csv = true"
  close (unit)

  call read_drift_config(photo_path, config)
  call run_configured_simulation(config)

  open (newunit=unit, file="build/drift-photo-output/dust_trajectories.csv", status="old", action="read")
  found_photoelectron_charge = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "6.2831853071795862E+00") > 0) found_photoelectron_charge = .true.
  end do
  close (unit)
  call assert_true("explicit photoelectron charge increment", found_photoelectron_charge)

  print *, "test_fortran_runner: all tests passed."
end program test_fortran_runner
