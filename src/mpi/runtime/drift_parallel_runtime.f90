module drift_parallel_runtime
  use drift_config, only: t_DriftConfig
  use drift_kinds, only: dp
  use drift_mpi_runtime, only: start_mpi_runtime
  use drift_ohhelp_spatial, only: ohhelp_owner_rank_for_position
  use drift_simulation_types, only: t_FieldGrid, t_LaunchTable
  implicit none
  private
  public :: resolve_parallel_runtime, effective_output_directory, &
    configure_launch_table_spatial, is_spatial_source_owner

contains

  subroutine resolve_parallel_runtime(config, rank, world_size)
    type(t_DriftConfig), intent(in) :: config
    integer, intent(out) :: rank
    integer, intent(out) :: world_size
    logical :: mpi_active
    logical :: mpi_requested
    logical :: launcher_size_found
    integer :: node_product
    integer :: launcher_world_size

    rank = 0
    world_size = 1
    node_product = product(config%parallel_nodes)
    mpi_requested = node_product > 1
    if (.not. mpi_requested) then
      launcher_world_size = 1
      call read_first_env_integer(launcher_world_size, [ &
        character(len=32) :: "OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "SLURM_NTASKS", "MV2_COMM_WORLD_SIZE" &
      ], launcher_size_found)
      if (launcher_size_found .and. launcher_world_size > 1) then
        error stop "MPI launcher size > 1 requires parallel.nodes product > 1"
      end if
    end if
    call start_mpi_runtime(mpi_requested, rank, world_size, mpi_active)

    if (mpi_requested .and. .not. mpi_active) then
      error stop "spatial_ohhelp with world_size > 1 requires MPI runtime support"
    end if
    if (mpi_active .and. node_product /= world_size) then
      error stop "parallel.nodes product must match MPI world size for spatial_ohhelp"
    end if
  end subroutine resolve_parallel_runtime

  subroutine read_first_env_integer(value, names, found_any)
    integer, intent(inout) :: value
    character(len=*), intent(in) :: names(:)
    logical, intent(out) :: found_any
    integer :: i
    logical :: found

    found_any = .false.
    do i = 1, size(names)
      call read_env_integer(trim(names(i)), value, found)
      if (found) then
        found_any = .true.
        return
      end if
    end do
  end subroutine read_first_env_integer

  subroutine read_env_integer(name, value, found)
    character(len=*), intent(in) :: name
    integer, intent(inout) :: value
    logical, intent(out) :: found
    character(len=64) :: text
    integer :: status
    integer :: ios
    integer :: parsed_value

    found = .false.
    call get_environment_variable(trim(name), text, status=status)
    if (status /= 0 .or. len_trim(text) == 0) return
    read (text, *, iostat=ios) parsed_value
    if (ios == 0) then
      value = parsed_value
      found = .true.
    end if
  end subroutine read_env_integer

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
      table%cursor = 1
    end if
  end subroutine configure_launch_table_spatial

  logical function is_spatial_source_owner(source_position, field_grid, rank, nodes) result(is_owner)
    real(dp), intent(in) :: source_position(3)
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: rank
    integer, intent(in) :: nodes(3)
    integer :: owner

    if (.not. field_grid%enabled) then
      is_owner = .true.
      return
    end if
    if (any(field_grid%shape <= 0) .or. any(field_grid%spacing <= 0.0_dp)) then
      is_owner = .true.
      return
    end if
    if (any(nodes <= 0)) error stop "parallel.nodes entries must be positive for spatial source ownership"
    owner = ohhelp_owner_rank_for_position(field_grid, source_position, nodes)
    is_owner = owner == rank
  end function is_spatial_source_owner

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
    table%source_area(target) = table%source_area(source)
    table%source_face(target) = table%source_face(source)
    table%size_bin(target) = table%size_bin(source)
  end subroutine copy_launch_row
end module drift_parallel_runtime
