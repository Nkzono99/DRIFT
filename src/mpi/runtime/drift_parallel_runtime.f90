module drift_parallel_runtime
  use drift_config, only: t_DriftConfig
  use drift_kinds, only: dp
  use drift_mpi_runtime, only: start_mpi_runtime
  use drift_ohhelp_spatial, only: ohhelp_owner_rank_for_position
  use drift_simulation_types, only: t_FieldGrid, t_LaunchTable
  implicit none
  private
  public :: resolve_parallel_runtime, effective_output_directory, &
    configure_launch_table_spatial

contains

  subroutine resolve_parallel_runtime(config, rank, world_size)
    type(t_DriftConfig), intent(in) :: config
    integer, intent(out) :: rank
    integer, intent(out) :: world_size
    logical :: mpi_active
    logical :: mpi_requested
    integer :: node_product

    rank = 0
    world_size = 1
    node_product = product(config%parallel_nodes)
    mpi_requested = node_product > 1
    call start_mpi_runtime(mpi_requested, rank, world_size, mpi_active)

    if (mpi_requested .and. .not. mpi_active) then
      error stop "spatial_ohhelp with world_size > 1 requires MPI runtime support"
    end if
    if (mpi_active .and. node_product /= world_size) then
      error stop "parallel.nodes product must match MPI world size for spatial_ohhelp"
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
    integer :: read_slot
    integer :: write_slot
    integer :: owner

    if (.not. table%enabled) return
    table%cursor = 1
    table%stride = 1
    if (.not. field_grid%enabled) return
    if (any(field_grid%shape <= 0) .or. any(field_grid%spacing <= 0.0_dp)) return
    if (any(nodes <= 0)) error stop "parallel.nodes entries must be positive for spatial launch ownership"

    write_slot = 0
    do read_slot = 1, table%count
      owner = ohhelp_owner_rank_for_position(field_grid, table%position(:, read_slot), nodes)
      if (owner /= rank) cycle
      write_slot = write_slot + 1
      if (write_slot /= read_slot) call copy_launch_row(table, read_slot, write_slot)
    end do
    table%count = write_slot
    if (table%count <= 0) then
      table%enabled = .false.
      table%cursor = 1
    end if
  end subroutine configure_launch_table_spatial

  subroutine copy_launch_row(table, source, target)
    type(t_LaunchTable), intent(inout) :: table
    integer, intent(in) :: source
    integer, intent(in) :: target

    table%position(:, target) = table%position(:, source)
    table%velocity(:, target) = table%velocity(:, source)
    table%radius(target) = table%radius(source)
    table%mass(target) = table%mass(source)
    table%charge(target) = table%charge(source)
    table%weight_rate(target) = table%weight_rate(source)
    table%source_face(target) = table%source_face(source)
    table%size_bin(target) = table%size_bin(source)
  end subroutine copy_launch_row
end module drift_parallel_runtime
