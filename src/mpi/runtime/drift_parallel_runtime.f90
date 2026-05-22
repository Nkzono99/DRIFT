module drift_parallel_runtime
  use drift_config, only: t_DriftConfig
  use drift_kinds, only: dp
  use drift_mpi_runtime, only: start_mpi_runtime
  use drift_ohhelp_spatial, only: ohhelp_owner_rank_for_position
  use drift_simulation_types, only: t_FieldGrid, t_LaunchTable
  implicit none
  private
  public :: resolve_parallel_runtime, effective_output_directory, configure_launch_table_spatial

contains

  subroutine resolve_parallel_runtime(config, rank, world_size)
    type(t_DriftConfig), intent(in) :: config
    integer, intent(out) :: rank
    integer, intent(out) :: world_size
    logical :: mpi_active
    integer :: node_product

    rank = 0
    world_size = 1
    node_product = product(config%parallel_nodes)
    if (node_product <= 0) then
      error stop "parallel.nodes product must be positive"
    end if
    call start_mpi_runtime(.true., rank, world_size, mpi_active)

    if (.not. mpi_active) then
      error stop "DRIFT configured simulation requires MPI runtime support"
    end if
    if (node_product /= world_size) then
      error stop "parallel.nodes product must match MPI world size"
    end if
  end subroutine resolve_parallel_runtime

  subroutine effective_output_directory(base_directory, rank, world_size, rank_directory_enabled, output_directory)
    character(len=*), intent(in) :: base_directory
    integer, intent(in) :: rank
    integer, intent(in) :: world_size
    logical, intent(in) :: rank_directory_enabled
    character(len=*), intent(out) :: output_directory
    character(len=32) :: rank_name

    if (rank_directory_enabled .and. world_size > 1) then
      write (rank_name, '("rank_", I6.6)') rank
      output_directory = trim(base_directory)//"/"//trim(rank_name)
    else
      output_directory = trim(base_directory)
    end if
  end subroutine effective_output_directory

  subroutine configure_launch_table_spatial(table, field_grid, rank, nodes)
    type(t_LaunchTable), intent(inout) :: table
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: rank
    integer, intent(in) :: nodes(3)
    integer :: face_slot
    integer :: size_slot
    integer :: flat
    integer :: owner
    real(dp) :: source_position(3)

    if (.not. table%enabled) return
    if (.not. field_grid%enabled) return
    if (any(field_grid%shape <= 0) .or. any(field_grid%spacing <= 0.0_dp)) return
    if (any(nodes <= 0)) error stop "parallel.nodes entries must be positive for spatial launch ownership"

    do face_slot = 1, table%count
      source_position = table%source_position(face_slot, :)
      owner = ohhelp_owner_rank_for_position(field_grid, source_position, nodes)
      if (owner == rank) cycle
      do size_slot = 1, table%nsize
        flat = (face_slot - 1) * table%nsize + size_slot
        table%face_size_rate(flat) = 0.0_dp
      end do
    end do
    call rebuild_launch_table_cdf(table)
  end subroutine configure_launch_table_spatial

  subroutine rebuild_launch_table_cdf(table)
    type(t_LaunchTable), intent(inout) :: table
    integer :: flat

    table%total_rate = 0.0_dp
    do flat = 1, size(table%face_size_cdf)
      table%total_rate = table%total_rate + max(0.0_dp, table%face_size_rate(flat))
      table%face_size_cdf(flat) = table%total_rate
    end do
  end subroutine rebuild_launch_table_cdf
end module drift_parallel_runtime
