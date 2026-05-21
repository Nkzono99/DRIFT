module drift_parallel_runtime
  use drift_config, only: t_DriftConfig
  use drift_domain_decomposition, only: owner_rank_from_cell
  use drift_kinds, only: dp
  use drift_mpi_runtime, only: mpi_runtime_is_active, mpi_runtime_is_enabled, start_mpi_runtime
  use drift_particle, only: t_DustParticle
  use drift_particle_migration, only: append_migrated_particles, build_particle_send_plan, &
    exchange_particle_payload_mpi, unpack_particle_payload
  use drift_simulation_types, only: t_FieldGrid, t_LaunchTable
  implicit none
  private
  public :: resolve_parallel_runtime, local_macro_count, effective_output_directory, &
    configure_launch_table_parallel, configure_launch_table_spatial, parallel_hdf5_is_active, &
    migrate_particles_spatial, particle_owner_rank_spatial, partition_particles_spatial

contains

  subroutine resolve_parallel_runtime(config, rank, world_size, split_enabled, mpi_io_enabled)
    type(t_DriftConfig), intent(in) :: config
    integer, intent(out) :: rank
    integer, intent(out) :: world_size
    logical, intent(out) :: split_enabled
    logical, intent(out), optional :: mpi_io_enabled
    logical :: mpi_active
    logical :: mpi_requested
    logical :: rank_from_env
    logical :: size_from_env
    logical :: spatial_requested
    integer :: node_product

    rank = config%parallel_rank
    rank_from_env = .false.
    if (rank < 0) then
      call read_first_env_integer(rank, [ &
        character(len=32) :: "OMPI_COMM_WORLD_RANK", "PMI_RANK", "SLURM_PROCID", "MV2_COMM_WORLD_RANK" &
      ], rank_from_env)
    end if
    world_size = config%parallel_world_size
    size_from_env = .false.
    if (world_size <= 0) then
      call read_first_env_integer(world_size, [ &
        character(len=32) :: "OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "SLURM_NTASKS", "MV2_COMM_WORLD_SIZE" &
      ], size_from_env)
    end if
    spatial_requested = trim(config%parallel_decomposition) == "spatial_ohhelp" .or. &
      trim(config%parallel_decomposition) == "spatial"
    node_product = product(config%parallel_nodes)
    mpi_requested = (config%mpi_particle_split .or. spatial_requested) .and. mpi_runtime_is_enabled() .and. &
      (rank_from_env .or. size_from_env .or. config%parallel_world_size > 1)
    call start_mpi_runtime(mpi_requested, rank, world_size, mpi_active)
    if (rank < 0) rank = 0
    if (world_size <= 0) world_size = 1
    if (rank >= world_size) rank = modulo(rank, world_size)
    if (spatial_requested .and. node_product /= world_size) then
      error stop "parallel.nodes product must match MPI world size for spatial_ohhelp"
    end if
    if (spatial_requested .and. world_size > 1 .and. .not. mpi_active) then
      error stop "parallel.decomposition=spatial_ohhelp with world_size > 1 requires MPI runtime support"
    end if
    split_enabled = config%mpi_particle_split .and. .not. spatial_requested .and. world_size > 1
    if (present(mpi_io_enabled)) mpi_io_enabled = split_enabled .and. mpi_active
  end subroutine resolve_parallel_runtime

  logical function parallel_hdf5_is_active() result(active)
    active = mpi_runtime_is_active()
  end function parallel_hdf5_is_active

  subroutine read_first_env_integer(value, names, found_any)
    integer, intent(inout) :: value
    character(len=*), intent(in) :: names(:)
    logical, intent(out), optional :: found_any
    integer :: i
    logical :: found

    if (present(found_any)) found_any = .false.
    do i = 1, size(names)
      call read_env_integer(trim(names(i)), value, found)
      if (found) then
        if (present(found_any)) found_any = .true.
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

  subroutine configure_launch_table_spatial(table, field_grid, rank, nodes)
    type(t_LaunchTable), intent(inout) :: table
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: rank
    integer, intent(in) :: nodes(3)
    integer :: read_slot
    integer :: write_slot
    integer :: owner
    integer :: cell(3)

    if (.not. table%enabled) return
    table%cursor = 1
    table%stride = 1
    if (.not. field_grid%enabled) return
    if (any(field_grid%shape <= 0) .or. any(field_grid%spacing <= 0.0_dp)) return
    if (any(nodes <= 0)) error stop "parallel.nodes entries must be positive for spatial launch ownership"

    write_slot = 0
    do read_slot = 1, table%count
      cell = grid_cell_for_position(field_grid, table%position(:, read_slot))
      owner = owner_rank_from_cell(cell, field_grid%shape, nodes)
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

  integer function particle_owner_rank_spatial(particle, field_grid, nodes) result(owner)
    type(t_DustParticle), intent(in) :: particle
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: nodes(3)
    integer :: cell(3)

    owner = 0
    if (.not. field_grid%enabled) return
    if (any(field_grid%shape <= 0) .or. any(field_grid%spacing <= 0.0_dp)) return
    if (any(nodes <= 0)) error stop "parallel.nodes entries must be positive for particle ownership"
    cell = grid_cell_for_position(field_grid, particle%position)
    owner = owner_rank_from_cell(cell, field_grid%shape, nodes)
  end function particle_owner_rank_spatial

  subroutine partition_particles_spatial(particles, particle_count, field_grid, rank, nodes, outbound, outbound_owner)
    type(t_DustParticle), intent(inout) :: particles(:)
    integer, intent(inout) :: particle_count
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: rank
    integer, intent(in) :: nodes(3)
    type(t_DustParticle), allocatable, intent(out) :: outbound(:)
    integer, allocatable, intent(out) :: outbound_owner(:)
    integer :: read_slot
    integer :: write_slot
    integer :: outbound_slot
    integer :: owner
    integer :: outbound_count

    outbound_count = 0
    if (particle_count <= 0 .or. .not. field_grid%enabled) then
      allocate (outbound(0), outbound_owner(0))
      return
    end if
    if (any(field_grid%shape <= 0) .or. any(field_grid%spacing <= 0.0_dp)) then
      allocate (outbound(0), outbound_owner(0))
      return
    end if
    if (any(nodes <= 0)) error stop "parallel.nodes entries must be positive for particle partition"

    do read_slot = 1, particle_count
      if (particles(read_slot)%status /= 0) cycle
      owner = particle_owner_rank_spatial(particles(read_slot), field_grid, nodes)
      if (owner /= rank) outbound_count = outbound_count + 1
    end do

    allocate (outbound(outbound_count), outbound_owner(outbound_count))
    write_slot = 0
    outbound_slot = 0
    do read_slot = 1, particle_count
      owner = rank
      if (particles(read_slot)%status == 0) owner = particle_owner_rank_spatial(particles(read_slot), field_grid, nodes)
      if (particles(read_slot)%status == 0 .and. owner /= rank) then
        outbound_slot = outbound_slot + 1
        outbound(outbound_slot) = particles(read_slot)
        outbound_owner(outbound_slot) = owner
      else
        write_slot = write_slot + 1
        if (write_slot /= read_slot) particles(write_slot) = particles(read_slot)
      end if
    end do
    particle_count = write_slot
  end subroutine partition_particles_spatial

  subroutine migrate_particles_spatial(particles, particle_count, field_grid, rank, world_size, nodes)
    type(t_DustParticle), intent(inout) :: particles(:)
    integer, intent(inout) :: particle_count
    type(t_FieldGrid), intent(in) :: field_grid
    integer, intent(in) :: rank
    integer, intent(in) :: world_size
    integer, intent(in) :: nodes(3)
    type(t_DustParticle), allocatable :: outbound(:)
    type(t_DustParticle), allocatable :: incoming(:)
    integer, allocatable :: outbound_owner(:)
    real(dp), allocatable :: real_send(:, :)
    real(dp), allocatable :: real_recv(:, :)
    integer, allocatable :: int_send(:, :)
    integer, allocatable :: int_recv(:, :)
    integer, allocatable :: send_counts(:)
    integer, allocatable :: send_displs(:)

    if (world_size <= 1) return
    call partition_particles_spatial(particles, particle_count, field_grid, rank, nodes, outbound, outbound_owner)
    call build_particle_send_plan(outbound, outbound_owner, world_size, real_send, int_send, send_counts, send_displs)
    call exchange_particle_payload_mpi(real_send, int_send, send_counts, send_displs, real_recv, int_recv)
    call unpack_particle_payload(real_recv, int_recv, incoming)
    call append_migrated_particles(particles, particle_count, incoming)
  end subroutine migrate_particles_spatial

  pure function grid_cell_for_position(field_grid, position) result(cell)
    type(t_FieldGrid), intent(in) :: field_grid
    real(dp), intent(in) :: position(3)
    integer :: cell(3)
    integer :: axis
    real(dp) :: coord

    do axis = 1, 3
      if (field_grid%shape(axis) <= 1 .or. field_grid%spacing(axis) <= 0.0_dp) then
        cell(axis) = 1
      else
        coord = (position(axis) - field_grid%lower(axis)) / field_grid%spacing(axis)
        cell(axis) = int(floor(coord)) + 1
        cell(axis) = max(1, min(field_grid%shape(axis), cell(axis)))
      end if
    end do
  end function grid_cell_for_position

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
