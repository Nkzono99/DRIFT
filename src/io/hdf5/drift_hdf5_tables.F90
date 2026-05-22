module drift_hdf5_tables
  use drift_domain_decomposition, only: t_SpatialDecomposition
  use drift_hdf5_common, only: link_exists, read_int32_1d_dataset, read_node_size_dataset, &
    read_node_size_row_blocks_dataset, read_real64_1d_dataset, read_real64_2d_dataset, &
    read_real64_2d_row_blocks_dataset, require_ok
  use drift_kinds, only: dp
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_LaunchTable
  implicit none
  private

  public :: read_charging_lut_table_hdf5
  public :: read_charging_lut_table_hdf5_spatial
  public :: read_release_kernel_sampler_hdf5

contains

  subroutine reset_launch_table(table)
    type(t_LaunchTable), intent(inout) :: table

    table%enabled = .false.
    table%count = 0
    table%nsize = 0
    table%nrep = 0
    table%nassign = 0
    table%total_rate = 0.0_dp
    if (allocated(table%source_position)) deallocate (table%source_position)
    if (allocated(table%source_normal)) deallocate (table%source_normal)
    if (allocated(table%launch_height)) deallocate (table%launch_height)
    if (allocated(table%radius)) deallocate (table%radius)
    if (allocated(table%source_area)) deallocate (table%source_area)
    if (allocated(table%face_size_rate)) deallocate (table%face_size_rate)
    if (allocated(table%face_size_cdf)) deallocate (table%face_size_cdf)
    if (allocated(table%representative_velocity)) deallocate (table%representative_velocity)
    if (allocated(table%representative_charge)) deallocate (table%representative_charge)
    if (allocated(table%assignment_cdf)) deallocate (table%assignment_cdf)
    if (allocated(table%source_face)) deallocate (table%source_face)
    if (allocated(table%size_bin)) deallocate (table%size_bin)
    if (allocated(table%representative_id)) deallocate (table%representative_id)
    if (allocated(table%assignment_start)) deallocate (table%assignment_start)
    if (allocated(table%assignment_end)) deallocate (table%assignment_end)
    if (allocated(table%assignment_rep_slot)) deallocate (table%assignment_rep_slot)
  end subroutine reset_launch_table

  subroutine reset_charging_table(table)
    type(t_ChargingTable), intent(inout) :: table

    table%enabled = .false.
    table%shape = [0, 0, 0]
    table%nsize = 0
    table%lower = 0.0_dp
    table%spacing = 1.0_dp
    table%ohhelp_layout = .false.
    table%ohhelp_lower = [0, 0, 0]
    table%ohhelp_upper = [-1, -1, -1]
    table%ohhelp_nspec = 0
    if (allocated(table%psi_eq)) deallocate (table%psi_eq)
    if (allocated(table%tau_q)) deallocate (table%tau_q)
    if (allocated(table%charging_ohhelp)) deallocate (table%charging_ohhelp)
  end subroutine reset_charging_table

  subroutine read_release_kernel_sampler_hdf5( &
    release_path, source_scale, table &
  )
    use HDF5
    character(len=*), intent(in) :: release_path
    real(dp), intent(in) :: source_scale
    type(t_LaunchTable), intent(inout) :: table
    integer(HID_T) :: release_file
    integer :: hdferr
    integer, allocatable :: face_id(:)
    integer, allocatable :: size_bin(:)
    integer, allocatable :: representative_id(:)
    integer, allocatable :: representative_face_id(:)
    integer, allocatable :: assignment_face_id(:)
    integer, allocatable :: assignment_representative_id(:)
    integer, allocatable :: assignment_rank(:)
    real(dp), allocatable :: source_position(:, :)
    real(dp), allocatable :: source_normal(:, :)
    real(dp), allocatable :: source_area(:)
    real(dp), allocatable :: j_emit(:, :)
    real(dp), allocatable :: source_weight(:, :)
    real(dp), allocatable :: launch_height(:, :)
    real(dp), allocatable :: radius(:)
    real(dp), allocatable :: representative_velocity(:, :)
    real(dp), allocatable :: representative_charge(:, :)
    real(dp), allocatable :: assignment_weight(:)
    real(dp), allocatable :: assignment_distance(:)
    integer :: face_slot
    integer :: size_slot
    integer :: flat
    integer :: nface
    integer :: nsize
    integer :: nrep
    integer :: nassign

    call reset_launch_table(table)
    if (len_trim(release_path) == 0) return

    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5fopen_f(trim(release_path), H5F_ACC_RDONLY_F, release_file, hdferr)
    call require_ok(hdferr, "h5fopen_f("//trim(release_path)//")")

    call read_int32_1d_dataset(release_file, "/release/face_id", face_id)
    call read_real64_2d_dataset(release_file, "/release/source_position", source_position)
    call read_real64_2d_dataset(release_file, "/release/source_normal", source_normal)
    call read_real64_1d_dataset(release_file, "/release/source_area", source_area)
    call read_int32_1d_dataset(release_file, "/release/size_bin", size_bin)
    call read_real64_2d_dataset(release_file, "/release/J_emit", j_emit)
    call read_real64_2d_dataset(release_file, "/release/source_weight", source_weight)
    call read_real64_2d_dataset(release_file, "/release/launch_height", launch_height)
    call read_real64_1d_dataset(release_file, "/release/radius", radius)
    call read_int32_1d_dataset(release_file, "/representatives/representative_id", representative_id)
    call read_int32_1d_dataset(release_file, "/representatives/face_id", representative_face_id)
    call read_real64_2d_dataset(release_file, "/representatives/velocity/value", representative_velocity)
    call read_real64_2d_dataset(release_file, "/representatives/charge/value", representative_charge)
    call read_int32_1d_dataset(release_file, "/assignment/face_id", assignment_face_id)
    call read_int32_1d_dataset(release_file, "/assignment/representative_id", assignment_representative_id)
    call read_int32_1d_dataset(release_file, "/assignment/rank", assignment_rank)
    call read_real64_1d_dataset(release_file, "/assignment/weight", assignment_weight)
    call read_real64_1d_dataset(release_file, "/assignment/distance", assignment_distance)

    call h5fclose_f(release_file, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")

    nface = size(face_id)
    nsize = size(size_bin)
    nrep = size(representative_id)
    nassign = size(assignment_face_id)
    call validate_release_kernel_shapes( &
      nface, nsize, nrep, nassign, source_position, source_normal, source_area, radius, representative_face_id, &
      representative_velocity, representative_charge, j_emit, assignment_representative_id, assignment_rank, &
      assignment_weight, assignment_distance &
    )
    table%enabled = .true.
    table%count = nface
    table%nsize = nsize
    table%nrep = nrep
    table%nassign = 0
    allocate ( &
      table%source_position(nface, 3), table%source_normal(nface, 3), table%launch_height(nface, nsize), &
      table%radius(nsize), table%source_area(nface), table%face_size_rate(nface * nsize), &
      table%face_size_cdf(nface * nsize), table%representative_velocity(nrep, nsize), &
      table%representative_charge(nrep, nsize), table%source_face(nface), table%size_bin(nsize), &
      table%representative_id(nrep), table%assignment_start(nface), table%assignment_end(nface) &
    )
    table%source_position = source_position
    table%source_normal = source_normal
    table%source_area = source_area
    table%launch_height = launch_height
    table%radius = radius
    table%representative_velocity = representative_velocity
    table%representative_charge = representative_charge
    table%source_face = face_id
    table%size_bin = size_bin
    table%representative_id = representative_id
    table%assignment_start = 0
    table%assignment_end = 0

    flat = 0
    table%total_rate = 0.0_dp
    do face_slot = 1, nface
      do size_slot = 1, nsize
        flat = flat + 1
        table%face_size_rate(flat) = max(0.0_dp, j_emit(face_slot, size_slot) * source_weight(face_slot, size_slot) * &
          source_area(face_slot) * max(source_scale, 0.0_dp))
        table%total_rate = table%total_rate + table%face_size_rate(flat)
        table%face_size_cdf(flat) = table%total_rate
      end do
    end do

    call build_release_assignment_index( &
      table, face_id, representative_id, assignment_face_id, assignment_representative_id, assignment_weight &
    )
  end subroutine read_release_kernel_sampler_hdf5

  subroutine build_release_assignment_index( &
    table, face_id, representative_id, assignment_face_id, assignment_representative_id, assignment_weight &
  )
    type(t_LaunchTable), intent(inout) :: table
    integer, intent(in) :: face_id(:)
    integer, intent(in) :: representative_id(:)
    integer, intent(in) :: assignment_face_id(:)
    integer, intent(in) :: assignment_representative_id(:)
    real(dp), intent(in) :: assignment_weight(:)
    integer, allocatable :: assignment_count(:)
    integer, allocatable :: assignment_next(:)
    integer :: face_slot
    integer :: rep_slot
    integer :: assignment_row
    integer :: assignment_slot
    integer :: nvalid_assign
    real(dp) :: cumulative

    allocate (assignment_count(size(face_id)), assignment_next(size(face_id)))
    assignment_count = 0
    do assignment_row = 1, size(assignment_face_id)
      face_slot = find_integer_slot(face_id, assignment_face_id(assignment_row))
      if (face_slot <= 0) cycle
      rep_slot = find_integer_slot(representative_id, assignment_representative_id(assignment_row))
      if (rep_slot <= 0) cycle
      if (assignment_weight(assignment_row) <= 0.0_dp) cycle
      assignment_count(face_slot) = assignment_count(face_slot) + 1
    end do

    nvalid_assign = sum(assignment_count)
    table%nassign = nvalid_assign
    allocate (table%assignment_rep_slot(nvalid_assign), table%assignment_cdf(nvalid_assign))
    assignment_slot = 1
    do face_slot = 1, size(face_id)
      if (assignment_count(face_slot) <= 0) cycle
      table%assignment_start(face_slot) = assignment_slot
      table%assignment_end(face_slot) = assignment_slot + assignment_count(face_slot) - 1
      assignment_slot = table%assignment_end(face_slot) + 1
    end do
    assignment_next = table%assignment_start
    do assignment_row = 1, size(assignment_face_id)
      face_slot = find_integer_slot(face_id, assignment_face_id(assignment_row))
      if (face_slot <= 0) cycle
      rep_slot = find_integer_slot(representative_id, assignment_representative_id(assignment_row))
      if (rep_slot <= 0) cycle
      if (assignment_weight(assignment_row) <= 0.0_dp) cycle
      assignment_slot = assignment_next(face_slot)
      table%assignment_rep_slot(assignment_slot) = rep_slot
      if (assignment_slot == table%assignment_start(face_slot)) then
        cumulative = assignment_weight(assignment_row)
      else
        cumulative = table%assignment_cdf(assignment_slot - 1) + assignment_weight(assignment_row)
      end if
      table%assignment_cdf(assignment_slot) = cumulative
      assignment_next(face_slot) = assignment_slot + 1
    end do
  end subroutine build_release_assignment_index

  subroutine validate_release_kernel_shapes( &
    nface, nsize, nrep, nassign, source_position, source_normal, source_area, radius, representative_face_id, &
    representative_velocity, representative_charge, j_emit, assignment_representative_id, assignment_rank, &
    assignment_weight, assignment_distance &
  )
    integer, intent(in) :: nface
    integer, intent(in) :: nsize
    integer, intent(in) :: nrep
    integer, intent(in) :: nassign
    real(dp), intent(in) :: source_position(:, :)
    real(dp), intent(in) :: source_normal(:, :)
    real(dp), intent(in) :: source_area(:)
    real(dp), intent(in) :: radius(:)
    integer, intent(in) :: representative_face_id(:)
    real(dp), intent(in) :: representative_velocity(:, :)
    real(dp), intent(in) :: representative_charge(:, :)
    real(dp), intent(in) :: j_emit(:, :)
    integer, intent(in) :: assignment_representative_id(:)
    integer, intent(in) :: assignment_rank(:)
    real(dp), intent(in) :: assignment_weight(:)
    real(dp), intent(in) :: assignment_distance(:)

    if (any(shape(j_emit) /= [nface, nsize])) error stop "release_kernels J_emit shape mismatch"
    if (any(shape(source_position) /= [nface, 3])) error stop "release_kernels source_position shape mismatch"
    if (any(shape(source_normal) /= [nface, 3])) error stop "release_kernels source_normal shape mismatch"
    if (size(source_area) /= nface) error stop "release_kernels source_area shape mismatch"
    if (size(radius) /= nsize) error stop "release_kernels radius shape mismatch"
    if (size(representative_face_id) /= nrep) error stop "release_kernels representative shape mismatch"
    if (any(shape(representative_velocity) /= [nrep, nsize])) error stop "release_kernels velocity shape mismatch"
    if (any(shape(representative_charge) /= [nrep, nsize])) error stop "release_kernels charge shape mismatch"
    if (size(assignment_representative_id) /= nassign .or. size(assignment_rank) /= nassign .or. &
      size(assignment_weight) /= nassign .or. size(assignment_distance) /= nassign) &
      error stop "release_kernels assignment shape mismatch"
  end subroutine validate_release_kernel_shapes

  integer function find_integer_slot(values, target) result(slot)
    integer, intent(in) :: values(:)
    integer, intent(in) :: target
    integer :: index

    slot = 0
    do index = 1, size(values)
      if (values(index) == target) then
        slot = index
        return
      end if
    end do
  end function find_integer_slot

  subroutine read_charging_lut_table_hdf5(lut_path, release_path, field_grid, table)
    use HDF5
    character(len=*), intent(in) :: lut_path
    character(len=*), intent(in) :: release_path
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_ChargingTable), intent(inout) :: table
    integer(HID_T) :: lut_file
    integer(HID_T) :: release_file
    integer :: hdferr
    real(dp), allocatable :: psi_grid(:)
    real(dp), allocatable :: j_e(:, :)
    real(dp), allocatable :: j_i(:, :)
    real(dp), allocatable :: j_photo(:, :)
    real(dp), allocatable :: j_total(:, :)
    real(dp), allocatable :: net_current_density(:, :)
    real(dp), allocatable :: psi_eq(:, :)
    real(dp), allocatable :: tau_q(:, :)
    real(dp), allocatable :: radius(:)
    integer :: nnode
    integer :: nsize

    call reset_charging_table(table)
    if (.not. field_grid%enabled) return
    if (len_trim(lut_path) == 0 .or. len_trim(release_path) == 0) return

    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5fopen_f(trim(lut_path), H5F_ACC_RDONLY_F, lut_file, hdferr)
    call require_ok(hdferr, "h5fopen_f("//trim(lut_path)//")")
    call h5fopen_f(trim(release_path), H5F_ACC_RDONLY_F, release_file, hdferr)
    call require_ok(hdferr, "h5fopen_f("//trim(release_path)//")")
    call read_real64_1d_dataset(lut_file, "/charging_lut/psi_grid", psi_grid)
    call read_real64_2d_dataset(lut_file, "/charging_lut/j_e", j_e)
    call read_real64_2d_dataset(lut_file, "/charging_lut/j_i", j_i)
    if (link_exists(lut_file, "/charging_lut/j_photo")) then
      call read_real64_2d_dataset(lut_file, "/charging_lut/j_photo", j_photo)
    else
      allocate (j_photo(0, 0))
    end if
    if (link_exists(lut_file, "/charging_lut/j_total")) then
      call read_real64_2d_dataset(lut_file, "/charging_lut/j_total", j_total)
    else
      allocate (j_total(0, 0))
    end if
    if (link_exists(lut_file, "/charging_lut/psi_eq")) then
      call read_node_size_dataset(lut_file, "/charging_lut/psi_eq", psi_eq)
    else
      allocate (psi_eq(0, 0))
    end if
    if (link_exists(lut_file, "/charging_lut/tau_Q")) then
      call read_node_size_dataset(lut_file, "/charging_lut/tau_Q", tau_q)
    else
      allocate (tau_q(0, 0))
    end if
    call read_real64_1d_dataset(release_file, "/release/radius", radius)
    call h5fclose_f(release_file, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5fclose_f(lut_file, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")

    nnode = product(field_grid%shape)
    nsize = size(radius)
    if (size(j_e, 1) < nnode .or. size(j_i, 1) < nnode) error stop "charging_lut node count is smaller than field grid"
    allocate (net_current_density(nnode, size(psi_grid)))
    if (size(j_total, 1) >= nnode) then
      net_current_density = j_total(1:nnode, :)
    else
      net_current_density = j_e(1:nnode, :) + j_i(1:nnode, :)
      if (size(j_photo, 1) >= nnode) net_current_density = net_current_density + j_photo(1:nnode, :)
    end if
    call assign_charging_table( &
      psi_grid, net_current_density, psi_eq, tau_q, field_grid%shape, field_grid%lower, field_grid%spacing, nsize, &
      table &
    )
  end subroutine read_charging_lut_table_hdf5

  subroutine read_charging_lut_table_hdf5_spatial(lut_path, release_path, field_grid, decomp, table, include_ghost)
    use HDF5
    character(len=*), intent(in) :: lut_path
    character(len=*), intent(in) :: release_path
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_SpatialDecomposition), intent(in) :: decomp
    type(t_ChargingTable), intent(inout) :: table
    logical, intent(in), optional :: include_ghost
    integer(HID_T) :: lut_file
    integer(HID_T) :: release_file
    integer :: hdferr
    real(dp), allocatable :: psi_grid(:)
    real(dp), allocatable :: j_e(:, :)
    real(dp), allocatable :: j_i(:, :)
    real(dp), allocatable :: j_photo(:, :)
    real(dp), allocatable :: j_total(:, :)
    real(dp), allocatable :: net_current_density(:, :)
    real(dp), allocatable :: psi_eq(:, :)
    real(dp), allocatable :: tau_q(:, :)
    real(dp), allocatable :: radius(:)
    integer :: lower(3)
    integer :: upper(3)
    integer :: extent(3)
    integer :: nnode
    integer :: nsize
    real(dp) :: local_lower(3)
    logical :: with_ghost

    call reset_charging_table(table)
    if (.not. field_grid%enabled) return
    if (len_trim(lut_path) == 0 .or. len_trim(release_path) == 0) return
    if (any(decomp%global_shape /= field_grid%shape)) error stop "charging_lut spatial decomposition shape mismatch"

    with_ghost = .false.
    if (present(include_ghost)) with_ghost = include_ghost
    if (with_ghost) then
      lower = decomp%ghost_lower
      upper = decomp%ghost_upper
    else
      lower = decomp%lower
      upper = decomp%upper
    end if
    extent = max(0, upper - lower + 1)
    if (any(extent <= 0)) return

    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5fopen_f(trim(lut_path), H5F_ACC_RDONLY_F, lut_file, hdferr)
    call require_ok(hdferr, "h5fopen_f("//trim(lut_path)//")")
    call h5fopen_f(trim(release_path), H5F_ACC_RDONLY_F, release_file, hdferr)
    call require_ok(hdferr, "h5fopen_f("//trim(release_path)//")")
    call read_real64_1d_dataset(lut_file, "/charging_lut/psi_grid", psi_grid)
    call read_spatial_node_psi_dataset(lut_file, "/charging_lut/j_e", decomp, with_ghost, j_e)
    call read_spatial_node_psi_dataset(lut_file, "/charging_lut/j_i", decomp, with_ghost, j_i)
    if (link_exists(lut_file, "/charging_lut/j_photo")) then
      call read_spatial_node_psi_dataset(lut_file, "/charging_lut/j_photo", decomp, with_ghost, j_photo)
    else
      allocate (j_photo(0, 0))
    end if
    if (link_exists(lut_file, "/charging_lut/j_total")) then
      call read_spatial_node_psi_dataset(lut_file, "/charging_lut/j_total", decomp, with_ghost, j_total)
    else
      allocate (j_total(0, 0))
    end if
    if (link_exists(lut_file, "/charging_lut/psi_eq")) then
      call read_spatial_node_size_dataset(lut_file, "/charging_lut/psi_eq", decomp, with_ghost, psi_eq)
    else
      allocate (psi_eq(0, 0))
    end if
    if (link_exists(lut_file, "/charging_lut/tau_Q")) then
      call read_spatial_node_size_dataset(lut_file, "/charging_lut/tau_Q", decomp, with_ghost, tau_q)
    else
      allocate (tau_q(0, 0))
    end if
    call read_real64_1d_dataset(release_file, "/release/radius", radius)
    call h5fclose_f(release_file, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5fclose_f(lut_file, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")

    nnode = product(extent)
    nsize = size(radius)
    if (size(j_e, 1) /= nnode .or. size(j_i, 1) /= nnode) error stop "charging_lut spatial node count mismatch"
    allocate (net_current_density(nnode, size(psi_grid)))
    if (size(j_total, 1) == nnode) then
      net_current_density = j_total
    else
      net_current_density = j_e + j_i
      if (size(j_photo, 1) == nnode) net_current_density = net_current_density + j_photo
    end if
    local_lower = field_grid%lower + field_grid%spacing * real(lower - 1, dp)
    call assign_charging_table( &
      psi_grid, net_current_density, psi_eq, tau_q, extent, local_lower, field_grid%spacing, nsize, table &
    )
  end subroutine read_charging_lut_table_hdf5_spatial

  subroutine read_spatial_node_psi_dataset(file_id, dataset, decomp, include_ghost, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    type(t_SpatialDecomposition), intent(in) :: decomp
    logical, intent(in) :: include_ghost
    real(dp), allocatable, intent(out) :: data(:, :)

    call read_spatial_node_table_dataset(file_id, dataset, decomp, include_ghost, .false., data)
  end subroutine read_spatial_node_psi_dataset

  subroutine read_spatial_node_size_dataset(file_id, dataset, decomp, include_ghost, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    type(t_SpatialDecomposition), intent(in) :: decomp
    logical, intent(in) :: include_ghost
    real(dp), allocatable, intent(out) :: data(:, :)

    call read_spatial_node_table_dataset(file_id, dataset, decomp, include_ghost, .true., data)
  end subroutine read_spatial_node_size_dataset

  subroutine read_spatial_node_table_dataset(file_id, dataset, decomp, include_ghost, node_size, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    type(t_SpatialDecomposition), intent(in) :: decomp
    logical, intent(in) :: include_ghost
    logical, intent(in) :: node_size
    real(dp), allocatable, intent(out) :: data(:, :)
    real(dp), allocatable :: block(:, :)
    integer :: lower(3)
    integer :: upper(3)
    integer :: extent(3)
    integer :: k
    integer :: global_first
    integer :: local_first
    integer :: local_nnode
    integer :: ncol

    if (include_ghost) then
      lower = decomp%ghost_lower
      upper = decomp%ghost_upper
    else
      lower = decomp%lower
      upper = decomp%upper
    end if
    extent = max(0, upper - lower + 1)
    local_nnode = product(extent)
    if (local_nnode <= 0) then
      allocate (data(0, 0))
      return
    end if

    ncol = 0
    do k = lower(3), upper(3)
      global_first = lower(1) + (lower(2) - 1) * decomp%global_shape(1) + &
        (k - 1) * decomp%global_shape(1) * decomp%global_shape(2)
      if (node_size) then
        call read_node_size_row_blocks_dataset( &
          file_id, dataset, global_first, extent(1), extent(2), decomp%global_shape(1), block &
        )
      else
        call read_real64_2d_row_blocks_dataset( &
          file_id, dataset, global_first, extent(1), extent(2), decomp%global_shape(1), block &
        )
      end if
      if (.not. allocated(data)) then
        ncol = size(block, 2)
        allocate (data(local_nnode, ncol))
      else if (size(block, 2) /= ncol) then
        error stop "HDF5 spatial node table column count changed"
      end if
      local_first = 1 + (k - lower(3)) * extent(1) * extent(2)
      data(local_first:local_first + extent(1) * extent(2) - 1, :) = block
    end do
  end subroutine read_spatial_node_table_dataset

  subroutine assign_charging_table(psi_grid, net_current_density, psi_eq, tau_q, shape, lower, spacing, nsize, table)
    real(dp), intent(in) :: psi_grid(:)
    real(dp), intent(in) :: net_current_density(:, :)
    real(dp), intent(in) :: psi_eq(:, :)
    real(dp), intent(in) :: tau_q(:, :)
    integer, intent(in) :: shape(3)
    real(dp), intent(in) :: lower(3)
    real(dp), intent(in) :: spacing(3)
    integer, intent(in) :: nsize
    type(t_ChargingTable), intent(inout) :: table
    integer :: node
    integer :: size_slot
    integer :: slot
    integer :: nnode
    real(dp) :: psi

    nnode = product(shape)
    if (size(net_current_density, 1) < nnode) error stop "charging_lut node count is smaller than field grid"
    if (size(net_current_density, 2) /= size(psi_grid)) error stop "charging_lut psi axis mismatch"
    allocate (table%psi_eq(nnode * nsize), table%tau_q(nnode * nsize))
    table%shape = shape
    table%nsize = nsize
    table%lower = lower
    table%spacing = spacing
    do size_slot = 1, nsize
      do node = 1, nnode
        slot = node + (size_slot - 1) * nnode
        if (size(psi_eq, 1) >= node) then
          psi = psi_eq(node, min(size_slot, max(1, size(psi_eq, 2))))
        else
          psi = equilibrium_psi_from_current_density(psi_grid, net_current_density(node, :))
        end if
        table%psi_eq(slot) = psi
        if (size(tau_q, 1) >= node) then
          table%tau_q(slot) = tau_q(node, min(size_slot, max(1, size(tau_q, 2))))
        else
          table%tau_q(slot) = 0.0_dp
        end if
      end do
    end do
    table%enabled = .true.
  end subroutine assign_charging_table

  real(dp) function equilibrium_psi_from_current_density(psi_grid, current_density) result(psi)
    real(dp), intent(in) :: psi_grid(:)
    real(dp), intent(in) :: current_density(:)
    real(dp) :: current0
    real(dp) :: current1
    integer :: i
    integer :: best

    best = 1
    do i = 1, size(psi_grid)
      if (abs(current_density(i)) < abs(current_density(best))) best = i
    end do
    psi = psi_grid(best)
    do i = 1, size(psi_grid) - 1
      current0 = current_density(i)
      current1 = current_density(i + 1)
      if (current0 == 0.0_dp) then
        psi = psi_grid(i)
        return
      end if
      if (current0 * current1 < 0.0_dp) then
        psi = psi_grid(i) - current0 * (psi_grid(i + 1) - psi_grid(i)) / (current1 - current0)
        return
      end if
    end do
  end function equilibrium_psi_from_current_density

end module drift_hdf5_tables
