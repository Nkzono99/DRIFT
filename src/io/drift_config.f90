module drift_config
  use drift_kinds, only: dp
  implicit none
  private

  public :: t_DriftConfig

  type :: t_DriftConfig
    real(dp) :: dt = 0.0_dp
    integer :: max_step = 0
    integer :: output_interval = 1
  end type t_DriftConfig
end module drift_config

