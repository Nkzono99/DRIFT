module drift_simulation_types
  use drift_field, only: t_UniformField
  use drift_kinds, only: dp
  implicit none
  private

  public :: t_DriftSimulation
  public :: t_FluxAccumulator
  public :: t_LaunchTable
  public :: t_FieldGrid
  public :: t_ChargingTable
  public :: t_SurfaceMesh
  public :: t_GenerationAccumulator
  public :: t_TrajectoryHistory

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
    integer :: record_count = 0
    integer :: max_records = 0
    integer, allocatable :: record_step(:)
    real(dp), allocatable :: record_n_d(:, :)
    real(dp), allocatable :: record_rho_q(:, :)
    real(dp), allocatable :: record_solid_volume_fraction(:, :)
    real(dp), allocatable :: record_gamma_x(:, :)
    real(dp), allocatable :: record_gamma_y(:, :)
    real(dp), allocatable :: record_gamma_z(:, :)
    real(dp), allocatable :: record_charge_gamma_x(:, :)
    real(dp), allocatable :: record_charge_gamma_y(:, :)
    real(dp), allocatable :: record_charge_gamma_z(:, :)
    real(dp), allocatable :: record_volume_gamma_x(:, :)
    real(dp), allocatable :: record_volume_gamma_y(:, :)
    real(dp), allocatable :: record_volume_gamma_z(:, :)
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
    integer :: record_count = 0
    integer :: max_records = 0
    integer :: record_nface = 0
    integer :: record_nsize = 0
    integer, allocatable :: record_step(:)
    real(dp), allocatable :: record_generated_count(:, :, :)
    real(dp), allocatable :: record_generated_charge(:, :, :)
    real(dp), allocatable :: record_impact_count(:, :, :)
    real(dp), allocatable :: record_impact_charge(:, :, :)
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

  type :: t_TrajectoryHistory
    integer :: max_particles = 0
    integer :: max_records = 0
    integer, allocatable :: record_count(:)
    real(dp), allocatable :: t(:, :)
    real(dp), allocatable :: x(:, :)
    real(dp), allocatable :: y(:, :)
    real(dp), allocatable :: z(:, :)
    real(dp), allocatable :: vx(:, :)
    real(dp), allocatable :: vy(:, :)
    real(dp), allocatable :: vz(:, :)
    real(dp), allocatable :: q(:, :)
    real(dp), allocatable :: psi(:, :)
    integer, allocatable :: cell_id(:, :)
  end type t_TrajectoryHistory
end module drift_simulation_types
