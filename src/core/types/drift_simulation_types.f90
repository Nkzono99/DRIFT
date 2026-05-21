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
    real(dp), allocatable :: generated_count(:)
    real(dp), allocatable :: generated_charge(:)
    real(dp), allocatable :: generated_volume(:)
    real(dp), allocatable :: impact_count(:)
    real(dp), allocatable :: impact_charge(:)
    real(dp), allocatable :: impact_volume(:)
    real(dp), allocatable :: impact_speed(:)
    integer :: record_count = 0
    integer :: max_records = 0
    integer, allocatable :: record_step(:)
  end type t_FluxAccumulator

  type :: t_LaunchTable
    logical :: enabled = .false.
    integer :: count = 0
    integer :: nsize = 0
    integer :: nrep = 0
    integer :: nassign = 0
    real(dp) :: total_rate = 0.0_dp
    real(dp), allocatable :: source_position(:, :)
    real(dp), allocatable :: source_normal(:, :)
    real(dp), allocatable :: launch_height(:, :)
    real(dp), allocatable :: radius(:)
    real(dp), allocatable :: source_area(:)
    real(dp), allocatable :: face_size_rate(:)
    real(dp), allocatable :: face_size_cdf(:)
    real(dp), allocatable :: representative_velocity(:, :)
    real(dp), allocatable :: representative_charge(:, :)
    real(dp), allocatable :: assignment_cdf(:)
    integer, allocatable :: source_face(:)
    integer, allocatable :: size_bin(:)
    integer, allocatable :: representative_id(:)
    integer, allocatable :: assignment_start(:)
    integer, allocatable :: assignment_end(:)
    integer, allocatable :: assignment_rep_slot(:)
  end type t_LaunchTable

  type :: t_FieldGrid
    logical :: enabled = .false.
    integer :: shape(3) = [0, 0, 0]
    real(dp) :: lower(3) = 0.0_dp
    real(dp) :: spacing(3) = 1.0_dp
    real(dp) :: electric_x_offset(3) = 0.0_dp
    real(dp) :: electric_y_offset(3) = 0.0_dp
    real(dp) :: electric_z_offset(3) = 0.0_dp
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
  end type t_SurfaceMesh

  type :: t_GenerationAccumulator
    integer :: count = 0
    integer :: capacity = 0
    integer, allocatable :: source_face(:)
    integer, allocatable :: size_bin(:)
    real(dp), allocatable :: source_area(:)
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
