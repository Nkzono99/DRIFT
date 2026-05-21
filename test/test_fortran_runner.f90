program test_fortran_runner
  use drift_config, only: read_drift_config, t_DriftConfig
  use drift_kinds, only: dp
  use drift_simulator, only: run_configured_simulation
  use test_helpers, only: assert_close, assert_equal_int, assert_true, ensure_directory, write_minimal_release_kernel
  implicit none

  type(t_DriftConfig) :: config
  integer :: unit
  integer :: ios
  logical :: found_escape_rate
  logical :: found_active_rate
  logical :: found_escape_boundary
  logical :: found_mean_flight_time
  logical :: found_mean_velocity
  logical :: found_photoelectron_charge
  logical :: found_impact_rate
  logical :: found_electrostatic_disabled
  logical :: found_ion_drag_velocity
  logical :: found_particle_count
  real(dp) :: source_position(3)
  real(dp) :: source_normal(3)
  character(len=512) :: line
  character(len=*), parameter :: path = "build/test_fortran_runner.toml"
  character(len=*), parameter :: impact_path = "build/test_fortran_runner_impact.toml"
  character(len=*), parameter :: electrostatic_path = "build/test_fortran_runner_no_electrostatic.toml"
  character(len=*), parameter :: ion_drag_path = "build/test_fortran_runner_ion_drag.toml"
  character(len=*), parameter :: photo_path = "build/test_fortran_runner_photo.toml"
  character(len=*), parameter :: release_path = "build/test_fortran_runner_release.h5"
  character(len=*), parameter :: impact_release_path = "build/test_fortran_runner_impact_release.h5"
  character(len=*), parameter :: electrostatic_release_path = "build/test_fortran_runner_no_electrostatic_release.h5"
  character(len=*), parameter :: ion_drag_release_path = "build/test_fortran_runner_ion_drag_release.h5"
  character(len=*), parameter :: photo_release_path = "build/test_fortran_runner_photo_release.h5"

  call ensure_directory("build")
  source_position = [0.0_dp, 0.0_dp, 0.0_dp]
  source_normal = [1.0_dp, 0.0_dp, 0.0_dp]
  call write_minimal_release_kernel(release_path, source_position, source_normal, 1.0_dp, 0.0_dp)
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
  write (unit, "(A)") "density = 3000.0"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "scale = 4.0"
  write (unit, "(A)") "macro_particles_per_step = 2"
  write (unit, "(A)") "release_kernels = """//release_path//""""
  write (unit, "(A)") "[domain]"
  write (unit, "(A)") "lower = [0.0, -1.0, -1.0]"
  write (unit, "(A)") "upper = [0.75, 1.0, 1.0]"
  write (unit, "(A)") "periodic_axes = [false, false, false]"
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-runner-output"""
  write (unit, "(A)") "grid_shape = [2, 1, 1]"
  close (unit)

  call read_drift_config(path, config)
  call run_configured_simulation(config)

  call assert_equal_int("particle count", config%macro_particles_per_step * (config%max_steps + 1), 6)
  call assert_close("particle weight", config%source_scale * config%dt / real(config%macro_particles_per_step, dp), 1.0_dp)

  open (newunit=unit, file="build/drift-runner-output/drift_diagnostics.txt", status="old", action="read")
  found_escape_rate = .false.
  found_active_rate = .false.
  found_escape_boundary = .false.
  found_mean_flight_time = .false.
  found_mean_velocity = .false.
  found_particle_count = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "particle_count=") == 1 .and. index(line, "6") > 0) then
      found_particle_count = .true.
    end if
    if (index(line, "total_escape_rate=") == 1 .and. index(line, "2.0000000000000000E+00") > 0) then
      found_escape_rate = .true.
    end if
    if (index(line, "active_rate=") == 1 .and. index(line, "4.0000000000000000E+00") > 0) then
      found_active_rate = .true.
    end if
    if (index(line, "escape_boundary_count=") == 1 .and. index(line, "2.0000000000000000E+00") > 0) then
      found_escape_boundary = .true.
    end if
    if (index(line, "mean_flight_time=") == 1 .and. index(line, "4.1666666666666669E-01") > 0) then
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
  call assert_true("dynamic particle capacity preserves all emissions", found_particle_count)
  call assert_true("mean flight time diagnostic", found_mean_flight_time)
  call assert_true("mean velocity diagnostic", found_mean_velocity)

  source_position = [0.0_dp, 0.0_dp, 0.0_dp]
  source_normal = [0.0_dp, 0.0_dp, -1.0_dp]
  call write_minimal_release_kernel(impact_release_path, source_position, source_normal, 3.0_dp, 2.0_dp)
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
  write (unit, "(A)") "density = 3000.0"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "scale = 10.0"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "release_kernels = """//impact_release_path//""""
  write (unit, "(A)") "[domain]"
  write (unit, "(A)") "lower = [-1.0, -1.0, -1.0]"
  write (unit, "(A)") "upper = [1.0, 1.0, 1.0]"
  write (unit, "(A)") "[collision]"
  write (unit, "(A)") "mode = ""stick"""
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-impact-output"""
  write (unit, "(A)") "grid_shape = [1, 1, 1]"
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

  source_position = [0.25_dp, 0.0_dp, 0.0_dp]
  source_normal = [0.0_dp, 0.0_dp, 1.0_dp]
  call write_minimal_release_kernel(electrostatic_release_path, source_position, source_normal, 0.0_dp, 1.0_dp)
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
  write (unit, "(A)") "density = 3000.0"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "scale = 1.0"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "end_step = 0"
  write (unit, "(A)") "release_kernels = """//electrostatic_release_path//""""
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-no-electrostatic-output"""
  close (unit)

  call read_drift_config(electrostatic_path, config)
  call run_configured_simulation(config)

  open (newunit=unit, file="build/drift-no-electrostatic-output/drift_diagnostics.txt", status="old", action="read")
  found_electrostatic_disabled = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "mean_velocity=") == 1 .and. index(line, "0.0000000000000000E+00") > 0) &
      found_electrostatic_disabled = .true.
  end do
  close (unit)
  call assert_true("electrostatic false keeps velocity zero", found_electrostatic_disabled)

  source_position = [0.0_dp, 0.0_dp, 0.0_dp]
  source_normal = [0.0_dp, 0.0_dp, 1.0_dp]
  call write_minimal_release_kernel(ion_drag_release_path, source_position, source_normal, 0.0_dp, 0.0_dp, radius=1.0_dp)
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
  write (unit, "(A)") "density = 0.238732414637843"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "scale = 1.0"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "end_step = 0"
  write (unit, "(A)") "release_kernels = """//ion_drag_release_path//""""
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-ion-drag-output"""
  close (unit)

  call read_drift_config(ion_drag_path, config)
  call run_configured_simulation(config)

  found_ion_drag_velocity = .false.
  open (newunit=unit, file="build/drift-ion-drag-output/drift_diagnostics.txt", status="old", action="read")
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "mean_velocity=") == 1 .and. index(line, "3.1415926535897936E+00") > 0) &
      found_ion_drag_velocity = .true.
  end do
  close (unit)
  call assert_true("ion drag accelerates Fortran particle", found_ion_drag_velocity)

  source_position = [0.0_dp, 0.0_dp, 1.0_dp]
  source_normal = [0.0_dp, 0.0_dp, 1.0_dp]
  call write_minimal_release_kernel(photo_release_path, source_position, source_normal, 0.0_dp, 0.0_dp, radius=1.0_dp)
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
  write (unit, "(A)") "density = 0.238732414637843"
  write (unit, "(A)") "[photoemission]"
  write (unit, "(A)") "explicit_charging = true"
  write (unit, "(A)") "current_density = 2.0"
  write (unit, "(A)") "[source]"
  write (unit, "(A)") "scale = 1.0"
  write (unit, "(A)") "macro_particles_per_step = 1"
  write (unit, "(A)") "end_step = 0"
  write (unit, "(A)") "release_kernels = """//photo_release_path//""""
  write (unit, "(A)") "[output]"
  write (unit, "(A)") "directory = ""build/drift-photo-output"""
  close (unit)

  call read_drift_config(photo_path, config)
  call run_configured_simulation(config)

  open (newunit=unit, file="build/drift-photo-output/drift_diagnostics.txt", status="old", action="read")
  found_photoelectron_charge = .false.
  do
    read (unit, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (index(line, "mean_charge=") == 1 .and. index(line, "6.2831853071795862E+00") > 0) &
      found_photoelectron_charge = .true.
  end do
  close (unit)
  call assert_true("explicit photoelectron charge increment", found_photoelectron_charge)

  print *, "test_fortran_runner: all tests passed."
end program test_fortran_runner
