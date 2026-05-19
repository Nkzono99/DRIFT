program drift_run
  use drift_config, only: read_drift_config, t_DriftConfig
  use drift_mpi_runtime, only: finalize_mpi_runtime
  use drift_simulator, only: run_configured_simulation
  implicit none

  character(len=512) :: config_path
  integer :: nargs
  type(t_DriftConfig) :: config

  nargs = command_argument_count()
  if (nargs >= 1) then
    call get_command_argument(1, config_path)
  else
    config_path = "drift.toml"
  end if

  call read_drift_config(trim(config_path), config)
  call run_configured_simulation(config)
  call finalize_mpi_runtime()
end program drift_run
