module drift_parallel_runtime
  use drift_config, only: t_DriftConfig
  use drift_simulation_types, only: t_LaunchTable
  implicit none
  private
  public :: resolve_parallel_runtime, local_macro_count, effective_output_directory, &
    configure_launch_table_parallel

contains

  subroutine resolve_parallel_runtime(config, rank, world_size, split_enabled)
    type(t_DriftConfig), intent(in) :: config
    integer, intent(out) :: rank
    integer, intent(out) :: world_size
    logical, intent(out) :: split_enabled

    rank = config%parallel_rank
    if (rank < 0) then
      call read_first_env_integer(rank, [ &
        character(len=32) :: "OMPI_COMM_WORLD_RANK", "PMI_RANK", "SLURM_PROCID", "MV2_COMM_WORLD_RANK" &
      ])
    end if
    world_size = config%parallel_world_size
    if (world_size <= 0) then
      call read_first_env_integer(world_size, [ &
        character(len=32) :: "OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "SLURM_NTASKS", "MV2_COMM_WORLD_SIZE" &
      ])
    end if
    if (rank < 0) rank = 0
    if (world_size <= 0) world_size = 1
    if (rank >= world_size) rank = modulo(rank, world_size)
    split_enabled = config%mpi_particle_split .and. world_size > 1
  end subroutine resolve_parallel_runtime

  subroutine read_first_env_integer(value, names)
    integer, intent(inout) :: value
    character(len=*), intent(in) :: names(:)
    integer :: i
    logical :: found

    do i = 1, size(names)
      call read_env_integer(trim(names(i)), value, found)
      if (found) return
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

  integer function local_macro_count(global_count, rank, world_size, split_enabled) result(count)
    integer, intent(in) :: global_count
    integer, intent(in) :: rank
    integer, intent(in) :: world_size
    logical, intent(in) :: split_enabled

    if (.not. split_enabled .or. world_size <= 1) then
      count = global_count
    else
      count = global_count / world_size
      if (rank < mod(global_count, world_size)) count = count + 1
    end if
  end function local_macro_count

  subroutine effective_output_directory(base_directory, rank, world_size, split_enabled, output_directory)
    character(len=*), intent(in) :: base_directory
    integer, intent(in) :: rank
    integer, intent(in) :: world_size
    logical, intent(in) :: split_enabled
    character(len=*), intent(out) :: output_directory
    character(len=32) :: rank_name

    if (split_enabled .and. world_size > 1) then
      write (rank_name, '("rank_", I6.6)') rank
      output_directory = trim(base_directory)//"/"//trim(rank_name)
    else
      output_directory = trim(base_directory)
    end if
  end subroutine effective_output_directory

  subroutine configure_launch_table_parallel(table, rank, world_size, split_enabled)
    type(t_LaunchTable), intent(inout) :: table
    integer, intent(in) :: rank
    integer, intent(in) :: world_size
    logical, intent(in) :: split_enabled

    table%cursor = 1
    table%stride = 1
    if (.not. table%enabled) return
    if (split_enabled .and. world_size > 1) then
      table%cursor = rank + 1
      table%stride = world_size
    end if
  end subroutine configure_launch_table_parallel
end module drift_parallel_runtime
