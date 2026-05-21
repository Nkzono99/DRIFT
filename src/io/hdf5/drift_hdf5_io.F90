module drift_hdf5_io
  use drift_finbound_collision, only: configure_finbound_geometry, destroy_finbound_geometry, t_FinboundCollisionGeometry
  use drift_kinds, only: dp
  use drift_particle, only: particle_potential, t_DustParticle
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator, &
    t_LaunchTable, t_SurfaceMesh, t_TrajectoryHistory
  implicit none
  private
  public :: hdf5_parallel_is_enabled
  public :: read_field_snapshot_hdf5
  public :: read_finbound_primitives_hdf5
  public :: read_charging_lut_table_hdf5
  public :: read_release_kernel_launch_table_hdf5
  public :: read_surface_mesh_hdf5
  public :: read_real64_vector_hdf5
  public :: flush_dust_record_hdf5
  public :: flush_dust_record_hdf5_mpi
  public :: flush_dust_record_hdf5_spatial_mpi
  public :: write_dust_output_hdf5
  public :: write_dust_output_hdf5_mpi
  public :: write_real64_vector_hdf5

contains

  logical function hdf5_parallel_is_enabled() result(enabled)
#ifdef DRIFT_ENABLE_MPI_HDF5
    enabled = .true.
#else
    enabled = .false.
#endif
  end function hdf5_parallel_is_enabled

  subroutine reset_field_grid(field_grid)
    type(t_FieldGrid), intent(inout) :: field_grid

    field_grid%enabled = .false.
    field_grid%shape = [0, 0, 0]
    field_grid%lower = 0.0_dp
    field_grid%spacing = 1.0_dp
    field_grid%electric_x_offset = 0.0_dp
    field_grid%electric_y_offset = 0.0_dp
    field_grid%electric_z_offset = 0.0_dp
    if (allocated(field_grid%electric_x)) deallocate (field_grid%electric_x)
    if (allocated(field_grid%electric_y)) deallocate (field_grid%electric_y)
    if (allocated(field_grid%electric_z)) deallocate (field_grid%electric_z)
  end subroutine reset_field_grid

  subroutine reset_launch_table(table)
    type(t_LaunchTable), intent(inout) :: table

    table%enabled = .false.
    table%count = 0
    table%cursor = 1
    table%stride = 1
    if (allocated(table%position)) deallocate (table%position)
    if (allocated(table%velocity)) deallocate (table%velocity)
    if (allocated(table%radius)) deallocate (table%radius)
    if (allocated(table%mass)) deallocate (table%mass)
    if (allocated(table%charge)) deallocate (table%charge)
    if (allocated(table%weight_rate)) deallocate (table%weight_rate)
    if (allocated(table%source_face)) deallocate (table%source_face)
    if (allocated(table%size_bin)) deallocate (table%size_bin)
  end subroutine reset_launch_table

  subroutine reset_charging_table(table)
    type(t_ChargingTable), intent(inout) :: table

    table%enabled = .false.
    table%shape = [0, 0, 0]
    table%nsize = 0
    table%lower = 0.0_dp
    table%spacing = 1.0_dp
    if (allocated(table%psi_eq)) deallocate (table%psi_eq)
    if (allocated(table%tau_q)) deallocate (table%tau_q)
  end subroutine reset_charging_table

  subroutine reset_surface_mesh(surface, nsize)
    type(t_SurfaceMesh), intent(inout) :: surface
    integer, intent(in) :: nsize

    surface%enabled = .false.
    surface%nfaces = 0
    surface%nsize = max(1, nsize)
    if (allocated(surface%face_id)) deallocate (surface%face_id)
    if (allocated(surface%triangle)) deallocate (surface%triangle)
    if (allocated(surface%face_area)) deallocate (surface%face_area)
    if (allocated(surface%face_normal)) deallocate (surface%face_normal)
    if (allocated(surface%surface_charge_density)) deallocate (surface%surface_charge_density)
    if (allocated(surface%illumination_flag)) deallocate (surface%illumination_flag)
    if (allocated(surface%solar_incidence_angle)) deallocate (surface%solar_incidence_angle)
  end subroutine reset_surface_mesh

  subroutine flush_dust_record_hdf5(path, flux, step, record_index)
    use HDF5
    character(len=*), intent(in) :: path
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: step
    integer, intent(in) :: record_index
    integer(HID_T) :: file_id
    integer(HID_T) :: records_id
    integer :: hdferr
    logical :: exists
    character(len=64) :: record_name

    if (.not. flux%enabled) return
    inquire (file=trim(path), exist=exists)
    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    if (exists) then
      call h5fopen_f(trim(path), H5F_ACC_RDWR_F, file_id, hdferr)
      call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
    else
      call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr)
      call require_ok(hdferr, "h5fcreate_f("//trim(path)//")")
      call write_product_metadata(file_id)
      call write_output_grid_group(file_id, flux)
    end if

    if (.not. link_exists(file_id, "/records")) then
      call h5gcreate_f(file_id, "/records", records_id, hdferr)
      call require_ok(hdferr, "h5gcreate_f(/records)")
    else
      call h5gopen_f(file_id, "/records", records_id, hdferr)
      call require_ok(hdferr, "h5gopen_f(/records)")
    end if
    write (record_name, '("record_", I6.6)') max(0, record_index)
    if (.not. link_exists(records_id, trim(record_name))) then
      call write_streamed_record_group(records_id, trim(record_name), flux, step)
    end if
    call h5gclose_f(records_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/records)")
    call h5fflush_f(file_id, H5F_SCOPE_GLOBAL_F, hdferr)
    call require_ok(hdferr, "h5fflush_f")
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")
  end subroutine flush_dust_record_hdf5

  subroutine write_streamed_record_group(records_id, record_name, flux, step)
    use HDF5
    integer(HID_T), intent(in) :: records_id
    character(len=*), intent(in) :: record_name
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: step
    integer(HID_T) :: record_id
    integer(HID_T) :: group_id
    integer :: hdferr
    integer :: step_array(1)

    call h5gcreate_f(records_id, trim(record_name), record_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(record)")
    step_array = [step]
    call write_int32_1d_dataset(record_id, "step", step_array)

    call h5gcreate_f(record_id, "dust_density", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(record/dust_density)")
    call write_flux_density_group(group_id, flux)
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(record/dust_density)")
    call h5gcreate_f(record_id, "dust_flux", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(record/dust_flux)")
    call write_flux_vector_group(group_id, flux, "Gamma_x", "Gamma_y", "Gamma_z")
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(record/dust_flux)")
    call h5gcreate_f(record_id, "dust_charge_flux", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(record/dust_charge_flux)")
    call write_flux_vector_group(group_id, flux, "Jx", "Jy", "Jz")
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(record/dust_charge_flux)")
    call h5gcreate_f(record_id, "dust_volume_flux", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(record/dust_volume_flux)")
    call write_flux_vector_group(group_id, flux, "Vx", "Vy", "Vz")
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(record/dust_volume_flux)")
    call h5gcreate_f(record_id, "grid_accumulation", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(record/grid_accumulation)")
    call write_grid_accumulation_group(group_id, flux)
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(record/grid_accumulation)")

    call h5gclose_f(record_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(record)")
  end subroutine write_streamed_record_group

  subroutine read_field_snapshot_hdf5(path, field_grid)
    use HDF5
    character(len=*), intent(in) :: path
    type(t_FieldGrid), intent(inout) :: field_grid
    integer(HID_T) :: file_id
    integer :: hdferr
    real(dp), allocatable :: x(:)
    real(dp), allocatable :: y(:)
    real(dp), allocatable :: z(:)
    real(dp), allocatable :: ex(:, :, :)
    real(dp), allocatable :: ey(:, :, :)
    real(dp), allocatable :: ez(:, :, :)
    real(dp) :: ex_offset(3)
    real(dp) :: ey_offset(3)
    real(dp) :: ez_offset(3)
    integer(HID_T) :: grid_id

    call reset_field_grid(field_grid)
    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5fopen_f(trim(path), H5F_ACC_RDONLY_F, file_id, hdferr)
    call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
    call read_real64_1d_dataset(file_id, "/grid/x", x)
    call read_real64_1d_dataset(file_id, "/grid/y", y)
    call read_real64_1d_dataset(file_id, "/grid/z", z)
    call read_real64_3d_dataset(file_id, "/grid/Ex", ex)
    call read_real64_3d_dataset(file_id, "/grid/Ey", ey)
    call read_real64_3d_dataset(file_id, "/grid/Ez", ez)
    call h5gopen_f(file_id, "/grid", grid_id, hdferr)
    call require_ok(hdferr, "h5gopen_f(/grid)")
    call read_optional_real64_attribute(grid_id, "Ex_offset", [0.0_dp, 0.0_dp, 0.0_dp], ex_offset)
    call read_optional_real64_attribute(grid_id, "Ey_offset", [0.0_dp, 0.0_dp, 0.0_dp], ey_offset)
    call read_optional_real64_attribute(grid_id, "Ez_offset", [0.0_dp, 0.0_dp, 0.0_dp], ez_offset)
    call h5gclose_f(grid_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/grid)")
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")

    call assign_field_grid(x, y, z, ex, ey, ez, ex_offset, ey_offset, ez_offset, field_grid)
  end subroutine read_field_snapshot_hdf5

  subroutine read_surface_mesh_hdf5(path, surface, nsize)
    use HDF5
    character(len=*), intent(in) :: path
    type(t_SurfaceMesh), intent(inout) :: surface
    integer, intent(in) :: nsize
    integer(HID_T) :: file_id
    integer :: hdferr
    real(dp), allocatable :: vertices(:, :)
    integer, allocatable :: faces(:, :)
    real(dp), allocatable :: face_area(:)
    real(dp), allocatable :: face_normal(:, :)
    real(dp), allocatable :: surface_charge_density(:)
    real(dp), allocatable :: solar_incidence_angle(:)
    integer, allocatable :: illumination_flag(:)
    integer :: face
    integer :: vertex
    integer :: vertex_id

    call reset_surface_mesh(surface, nsize)
    if (len_trim(path) == 0) return

    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5fopen_f(trim(path), H5F_ACC_RDONLY_F, file_id, hdferr)
    call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
    if (.not. link_exists(file_id, "/surface/vertices") .or. .not. link_exists(file_id, "/surface/faces")) then
      call h5fclose_f(file_id, hdferr)
      call require_ok(hdferr, "h5fclose_f")
      call h5close_f(hdferr)
      call require_ok(hdferr, "h5close_f")
      return
    end if
    call read_real64_2d_dataset(file_id, "/surface/vertices", vertices)
    call read_int32_2d_dataset(file_id, "/surface/faces", faces)
    call read_real64_1d_dataset(file_id, "/surface/face_area", face_area)
    call read_real64_2d_dataset(file_id, "/surface/face_normal", face_normal)
    call read_real64_1d_dataset(file_id, "/surface/surface_charge_density", surface_charge_density)
    call read_int32_1d_dataset(file_id, "/surface/illumination_flag", illumination_flag)
    call read_real64_1d_dataset(file_id, "/surface/solar_incidence_angle", solar_incidence_angle)
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")

    if (size(faces, 2) /= 3 .or. size(vertices, 2) /= 3) error stop "field_snapshot surface shape mismatch"
    surface%nfaces = size(faces, 1)
    surface%nsize = max(1, nsize)
    allocate ( &
      surface%face_id(surface%nfaces), surface%triangle(3, 3, surface%nfaces), surface%face_area(surface%nfaces), &
      surface%face_normal(3, surface%nfaces), surface%surface_charge_density(surface%nfaces), &
      surface%illumination_flag(surface%nfaces), surface%solar_incidence_angle(surface%nfaces) &
    )
    do face = 1, surface%nfaces
      surface%face_id(face) = face - 1
      do vertex = 1, 3
        vertex_id = faces(face, vertex) + 1
        if (vertex_id < 1 .or. vertex_id > size(vertices, 1)) error stop "field_snapshot surface face index out of range"
        surface%triangle(:, vertex, face) = vertices(vertex_id, :)
      end do
      surface%face_area(face) = face_area(face)
      surface%face_normal(:, face) = face_normal(face, :)
      surface%surface_charge_density(face) = surface_charge_density(face)
      surface%illumination_flag(face) = illumination_flag(face)
      surface%solar_incidence_angle(face) = solar_incidence_angle(face)
    end do
    surface%enabled = surface%nfaces > 0
  end subroutine read_surface_mesh_hdf5

  subroutine read_finbound_primitives_hdf5(path, geometry)
    use HDF5
    character(len=*), intent(in) :: path
    type(t_FinboundCollisionGeometry), intent(inout) :: geometry
    integer(HID_T) :: file_id
    integer :: hdferr
    logical :: exists
    integer, allocatable :: kind_code(:)
    integer, allocatable :: tag(:)
    real(dp), allocatable :: params(:, :)

    if (geometry%enabled) call destroy_finbound_geometry(geometry)
    if (len_trim(path) == 0) return
    inquire (file=trim(path), exist=exists)
    if (.not. exists) return

    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5fopen_f(trim(path), H5F_ACC_RDONLY_F, file_id, hdferr)
    call require_ok(hdferr, "h5fopen_f(field_snapshot finbound)")
    if (link_exists(file_id, "/geometry/finbound/kind") .and. &
        link_exists(file_id, "/geometry/finbound/tag") .and. &
        link_exists(file_id, "/geometry/finbound/params")) then
      call read_int32_1d_dataset(file_id, "/geometry/finbound/kind", kind_code)
      call read_int32_1d_dataset(file_id, "/geometry/finbound/tag", tag)
      call read_real64_2d_dataset(file_id, "/geometry/finbound/params", params)
      call configure_finbound_geometry(geometry, kind_code, tag, params)
    end if
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f(field_snapshot finbound)")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")
  end subroutine read_finbound_primitives_hdf5

  subroutine read_release_kernel_launch_table_hdf5( &
    release_path, dust_density, fallback_mass, n_launches, source_scale, table &
  )
    use HDF5
    character(len=*), intent(in) :: release_path
    real(dp), intent(in) :: dust_density
    real(dp), intent(in) :: fallback_mass
    integer, intent(in) :: n_launches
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
    real(dp), allocatable :: weights(:)
    real(dp) :: total_rate
    real(dp) :: threshold
    real(dp) :: running
    real(dp) :: assignment_total
    integer :: launch
    integer :: face_slot
    integer :: size_slot
    integer :: rep_slot
    integer :: selected_rep
    integer :: assignment_row
    integer :: selected_assignment_row
    integer :: flat
    integer :: nflat
    integer :: nface
    integer :: nsize
    integer :: nrep
    integer :: nassign

    call reset_launch_table(table)
    if (len_trim(release_path) == 0) return
    if (n_launches <= 0) return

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
    if (any(shape(j_emit) /= [nface, nsize])) error stop "release_kernels J_emit shape mismatch"
    if (any(shape(source_position) /= [nface, 3])) error stop "release_kernels source_position shape mismatch"
    if (any(shape(source_normal) /= [nface, 3])) error stop "release_kernels source_normal shape mismatch"
    if (size(source_area) /= nface) error stop "release_kernels source_area shape mismatch"
    if (size(radius) /= nsize) error stop "release_kernels radius shape mismatch"
    if (size(representative_face_id) /= nrep) error stop "release_kernels representative shape mismatch"
    if (any(shape(representative_velocity) /= [nrep, nsize])) error stop "release_kernels velocity shape mismatch"
    if (any(shape(representative_charge) /= [nrep, nsize])) error stop "release_kernels charge shape mismatch"
    if (size(assignment_representative_id) /= nassign .or. size(assignment_weight) /= nassign) &
      error stop "release_kernels assignment shape mismatch"
    nflat = nface * nsize
    allocate (weights(nflat))
    flat = 0
    total_rate = 0.0_dp
    do face_slot = 1, nface
      do size_slot = 1, nsize
        flat = flat + 1
        weights(flat) = max(0.0_dp, j_emit(face_slot, size_slot) * source_weight(face_slot, size_slot) * &
          source_area(face_slot) * max(source_scale, 0.0_dp))
        total_rate = total_rate + weights(flat)
      end do
    end do
    if (total_rate <= 0.0_dp) return

    allocate ( &
      table%position(3, n_launches), table%velocity(3, n_launches), table%radius(n_launches), &
      table%mass(n_launches), table%charge(n_launches), table%weight_rate(n_launches), &
      table%source_face(n_launches), table%size_bin(n_launches) &
    )
    do launch = 1, n_launches
      call random_number(threshold)
      threshold = threshold * total_rate
      running = 0.0_dp
      flat = 0
      do face_slot = 1, nface
        do size_slot = 1, nsize
          flat = flat + 1
          running = running + weights(flat)
          if (threshold <= running .or. flat == nflat) exit
        end do
        if (threshold <= running .or. flat == nflat) exit
      end do
      table%source_face(launch) = face_id(face_slot)
      table%size_bin(launch) = size_bin(size_slot)
      table%radius(launch) = radius(size_slot)
      table%mass(launch) = mass_for_radius(dust_density, fallback_mass, table%radius(launch))
      assignment_total = 0.0_dp
      do assignment_row = 1, nassign
        if (assignment_face_id(assignment_row) == face_id(face_slot)) then
          assignment_total = assignment_total + max(0.0_dp, assignment_weight(assignment_row))
        end if
      end do
      selected_rep = representative_id(1)
      if (assignment_total > 0.0_dp) then
        call random_number(threshold)
        threshold = threshold * assignment_total
        running = 0.0_dp
        selected_assignment_row = 1
        do assignment_row = 1, nassign
          if (assignment_face_id(assignment_row) /= face_id(face_slot)) cycle
          running = running + max(0.0_dp, assignment_weight(assignment_row))
          selected_assignment_row = assignment_row
          if (threshold <= running) exit
        end do
        selected_rep = assignment_representative_id(selected_assignment_row)
      end if
      rep_slot = 1
      do assignment_row = 1, nrep
        if (representative_id(assignment_row) == selected_rep) then
          rep_slot = assignment_row
          exit
        end if
      end do
      table%charge(launch) = representative_charge(rep_slot, size_slot)
      table%position(:, launch) = source_position(face_slot, :) + &
        launch_height(face_slot, size_slot) * source_normal(face_slot, :)
      table%velocity(:, launch) = representative_velocity(rep_slot, size_slot) * source_normal(face_slot, :)
      table%weight_rate(launch) = total_rate / real(n_launches, dp)
    end do
    table%enabled = .true.
    table%count = n_launches
    table%cursor = 1
    table%stride = 1
  end subroutine read_release_kernel_launch_table_hdf5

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
    real(dp), allocatable :: psi_eq(:, :)
    real(dp), allocatable :: tau_q(:, :)
    real(dp), allocatable :: radius(:)
    integer, allocatable :: size_bin(:)
    integer :: node
    integer :: size_slot
    integer :: slot
    integer :: nnode
    integer :: nsize
    real(dp) :: psi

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
    call read_int32_1d_dataset(release_file, "/release/size_bin", size_bin)
    call h5fclose_f(release_file, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5fclose_f(lut_file, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")

    nnode = product(field_grid%shape)
    nsize = size(radius)
    if (size(j_e, 1) < nnode .or. size(j_i, 1) < nnode) error stop "charging_lut node count is smaller than field grid"
    allocate (table%psi_eq(nnode * nsize), table%tau_q(nnode * nsize))
    table%shape = field_grid%shape
    table%nsize = nsize
    table%lower = field_grid%lower
    table%spacing = field_grid%spacing
    do size_slot = 1, nsize
      do node = 1, nnode
        slot = node + (size_slot - 1) * nnode
        if (size(psi_eq, 1) >= node) then
          psi = psi_eq(node, min(size_slot, max(1, size(psi_eq, 2))))
        else
          psi = equilibrium_psi_from_currents(psi_grid, j_e(node, :), j_i(node, :), radius(size_slot))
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
  end subroutine read_charging_lut_table_hdf5

  subroutine read_real64_vector_hdf5(path, dataset, data)
    use HDF5
    character(len=*), intent(in) :: path
    character(len=*), intent(in) :: dataset
    real(dp), allocatable, intent(out) :: data(:)
    integer(HID_T) :: file_id
    integer :: hdferr

    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5fopen_f(trim(path), H5F_ACC_RDONLY_F, file_id, hdferr)
    call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
    call read_real64_1d_dataset(file_id, trim(dataset), data)
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")
  end subroutine read_real64_vector_hdf5

  subroutine write_real64_vector_hdf5(path, dataset, data)
    use HDF5
    character(len=*), intent(in) :: path
    character(len=*), intent(in) :: dataset
    real(dp), intent(in) :: data(:)
    integer(HID_T) :: file_id
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr

    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr)
    call require_ok(hdferr, "h5fcreate_f("//trim(path)//")")
    dims = [int(size(data), HSIZE_T)]
    call h5screate_simple_f(1, dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f")
    call h5dcreate_f(file_id, trim(dataset), H5T_NATIVE_DOUBLE, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(dataset)//")")
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, data, dims, hdferr)
    call require_ok(hdferr, "h5dwrite_f("//trim(dataset)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")
  end subroutine write_real64_vector_hdf5

  subroutine write_dust_output_hdf5( &
    path, particles, particle_count, history, flux, &
    total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
    conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
    escape_boundary_count, escape_boundary_charge &
  )
    use HDF5
    character(len=*), intent(in) :: path
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    type(t_TrajectoryHistory), intent(in) :: history
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), intent(in) :: total_generated_weight
    real(dp), intent(in) :: total_impact_weight
    real(dp), intent(in) :: total_escape_weight
    real(dp), intent(in) :: total_active_weight
    real(dp), intent(in) :: conservation_error
    real(dp), intent(in) :: mean_flight_time
    real(dp), intent(in) :: mean_flight_distance
    real(dp), intent(in) :: mean_charge
    real(dp), intent(in) :: mean_velocity
    real(dp), intent(in) :: escape_boundary_count(6)
    real(dp), intent(in) :: escape_boundary_charge(6)
    integer(HID_T) :: file_id
    integer(HID_T) :: group_id
    integer :: hdferr
    integer :: output_particle_count
    logical :: exists

    output_particle_count = 0
    if (allocated(history%record_count)) output_particle_count = particle_count

    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    inquire (file=trim(path), exist=exists)
    if (exists) then
      call h5fopen_f(trim(path), H5F_ACC_RDWR_F, file_id, hdferr)
      call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
      if (link_exists(file_id, "/particles")) then
        call h5fclose_f(file_id, hdferr)
        call require_ok(hdferr, "h5fclose_f")
        call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr)
        call require_ok(hdferr, "h5fcreate_f("//trim(path)//")")
        call write_product_metadata(file_id)
      end if
    else
      call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr)
      call require_ok(hdferr, "h5fcreate_f("//trim(path)//")")
      call write_product_metadata(file_id)
    end if
    call write_output_grid_group(file_id, flux)

    call h5gcreate_f(file_id, "/particles", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/particles)")
    call write_particles_group(group_id, particles, output_particle_count)
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/particles)")

    call h5gcreate_f(file_id, "/trajectory", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/trajectory)")
    call write_trajectory_group(group_id, particles, output_particle_count, history, flux)
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/trajectory)")

    call h5gcreate_f(file_id, "/dust_density", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/dust_density)")
    call write_flux_density_group(group_id, flux)
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/dust_density)")

    call h5gcreate_f(file_id, "/dust_flux", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/dust_flux)")
    call write_flux_vector_group(group_id, flux, "Gamma_x", "Gamma_y", "Gamma_z")
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/dust_flux)")

    call h5gcreate_f(file_id, "/dust_charge_flux", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/dust_charge_flux)")
    call write_flux_vector_group(group_id, flux, "Jx", "Jy", "Jz")
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/dust_charge_flux)")

    call h5gcreate_f(file_id, "/dust_volume_flux", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/dust_volume_flux)")
    call write_flux_vector_group(group_id, flux, "Vx", "Vy", "Vz")
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/dust_volume_flux)")

    call h5gcreate_f(file_id, "/grid_accumulation", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/grid_accumulation)")
    call write_grid_accumulation_group(group_id, flux)
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/grid_accumulation)")

    call h5gcreate_f(file_id, "/diagnostics", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/diagnostics)")
    call write_diagnostics_group( &
      group_id, total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
      conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
      escape_boundary_count, escape_boundary_charge &
    )
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/diagnostics)")

    call h5fflush_f(file_id, H5F_SCOPE_LOCAL_F, hdferr)
    call require_ok(hdferr, "h5fflush_f")
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")
  end subroutine write_dust_output_hdf5

#ifdef DRIFT_ENABLE_MPI_HDF5
  subroutine flush_dust_record_hdf5_spatial_mpi(path, flux, global_shape, global_lower, global_spacing, step, record_index)
    use HDF5
    use mpi
    character(len=*), intent(in) :: path
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: global_shape(3)
    real(dp), intent(in) :: global_lower(3)
    real(dp), intent(in) :: global_spacing(3)
    integer, intent(in) :: step
    integer, intent(in) :: record_index
    type(t_FluxAccumulator) :: global_flux
    integer(HID_T) :: file_id
    integer(HID_T) :: fapl_id
    integer(HID_T) :: records_id
    integer(HID_T) :: record_id
    integer(HID_T) :: group_id
    integer :: hdferr
    integer :: ierr
    integer :: mpi_rank
    integer, allocatable :: step_data(:)
    logical :: exists
    logical :: records_exists
    logical :: record_exists
    character(len=64) :: record_name

    if (.not. flux%enabled) return
    if (any(global_shape <= 0) .or. any(global_spacing <= 0.0_dp)) then
      error stop "spatial MPI record flush requires positive global grid geometry"
    end if

    call MPI_Comm_rank(MPI_COMM_WORLD, mpi_rank, ierr)
    call require_mpi_ok(ierr, "MPI_Comm_rank(spatial record flush)")
    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5pcreate_f(H5P_FILE_ACCESS_F, fapl_id, hdferr)
    call require_ok(hdferr, "h5pcreate_f(spatial record file access)")
    call h5pset_fapl_mpio_f(fapl_id, MPI_COMM_WORLD, MPI_INFO_NULL, hdferr)
    call require_ok(hdferr, "h5pset_fapl_mpio_f(spatial record)")

    inquire (file=trim(path), exist=exists)
    if (exists) then
      call h5fopen_f(trim(path), H5F_ACC_RDWR_F, file_id, hdferr, access_prp=fapl_id)
      call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
    else
      call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr, access_prp=fapl_id)
      call require_ok(hdferr, "h5fcreate_f("//trim(path)//")")
      call write_product_metadata(file_id)
      call initialize_global_flux_metadata(global_flux, flux, global_shape, global_lower, global_spacing)
      call write_output_grid_group(file_id, global_flux)
    end if
    call h5pclose_f(fapl_id, hdferr)
    call require_ok(hdferr, "h5pclose_f(spatial record file access)")

    records_exists = link_exists(file_id, "/records")
    if (records_exists) then
      call h5gopen_f(file_id, "/records", records_id, hdferr)
      call require_ok(hdferr, "h5gopen_f(/records)")
    else
      call h5gcreate_f(file_id, "/records", records_id, hdferr)
      call require_ok(hdferr, "h5gcreate_f(/records)")
    end if

    write (record_name, '("record_", I6.6)') max(0, record_index)
    record_exists = link_exists(records_id, trim(record_name))
    if (.not. record_exists) then
      call h5gcreate_f(records_id, trim(record_name), record_id, hdferr)
      call require_ok(hdferr, "h5gcreate_f(spatial record)")
      if (mpi_rank == 0) then
        allocate (step_data(1))
        step_data = step
      else
        allocate (step_data(0))
      end if
      call write_int32_1d_dataset_mpi(record_id, "step", step_data, 1, 0)

      call h5gcreate_f(record_id, "dust_density", group_id, hdferr)
      call require_ok(hdferr, "h5gcreate_f(spatial record/dust_density)")
      call write_flux_density_group_spatial_mpi(group_id, flux, global_shape, global_lower, global_spacing)
      call h5gclose_f(group_id, hdferr)
      call require_ok(hdferr, "h5gclose_f(spatial record/dust_density)")

      call h5gcreate_f(record_id, "dust_flux", group_id, hdferr)
      call require_ok(hdferr, "h5gcreate_f(spatial record/dust_flux)")
      call write_flux_vector_group_spatial_mpi(group_id, flux, global_shape, global_lower, global_spacing, "Gamma_x", "Gamma_y", "Gamma_z")
      call h5gclose_f(group_id, hdferr)
      call require_ok(hdferr, "h5gclose_f(spatial record/dust_flux)")

      call h5gcreate_f(record_id, "dust_charge_flux", group_id, hdferr)
      call require_ok(hdferr, "h5gcreate_f(spatial record/dust_charge_flux)")
      call write_flux_vector_group_spatial_mpi(group_id, flux, global_shape, global_lower, global_spacing, "Jx", "Jy", "Jz")
      call h5gclose_f(group_id, hdferr)
      call require_ok(hdferr, "h5gclose_f(spatial record/dust_charge_flux)")

      call h5gcreate_f(record_id, "dust_volume_flux", group_id, hdferr)
      call require_ok(hdferr, "h5gcreate_f(spatial record/dust_volume_flux)")
      call write_flux_vector_group_spatial_mpi(group_id, flux, global_shape, global_lower, global_spacing, "Vx", "Vy", "Vz")
      call h5gclose_f(group_id, hdferr)
      call require_ok(hdferr, "h5gclose_f(spatial record/dust_volume_flux)")

      call h5gcreate_f(record_id, "grid_accumulation", group_id, hdferr)
      call require_ok(hdferr, "h5gcreate_f(spatial record/grid_accumulation)")
      call write_grid_accumulation_group_spatial_mpi(group_id, flux, global_shape, global_lower, global_spacing)
      call h5gclose_f(group_id, hdferr)
      call require_ok(hdferr, "h5gclose_f(spatial record/grid_accumulation)")

      call h5gclose_f(record_id, hdferr)
      call require_ok(hdferr, "h5gclose_f(spatial record)")
    end if
    call h5gclose_f(records_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/records)")
    call h5fflush_f(file_id, H5F_SCOPE_GLOBAL_F, hdferr)
    call require_ok(hdferr, "h5fflush_f(spatial record)")
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f(spatial record)")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f(spatial record)")
  end subroutine flush_dust_record_hdf5_spatial_mpi

  subroutine write_dust_output_hdf5_mpi( &
    path, particles, particle_count, history, flux, &
    total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
    conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
    escape_boundary_count, escape_boundary_charge &
  )
    use HDF5
    use mpi
    character(len=*), intent(in) :: path
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    type(t_TrajectoryHistory), intent(in) :: history
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), intent(in) :: total_generated_weight
    real(dp), intent(in) :: total_impact_weight
    real(dp), intent(in) :: total_escape_weight
    real(dp), intent(in) :: total_active_weight
    real(dp), intent(in) :: conservation_error
    real(dp), intent(in) :: mean_flight_time
    real(dp), intent(in) :: mean_flight_distance
    real(dp), intent(in) :: mean_charge
    real(dp), intent(in) :: mean_velocity
    real(dp), intent(in) :: escape_boundary_count(6)
    real(dp), intent(in) :: escape_boundary_charge(6)
    integer(HID_T) :: file_id
    integer(HID_T) :: group_id
    integer(HID_T) :: fapl_id
    integer :: hdferr
    integer :: ierr
    integer :: mpi_rank
    integer :: mpi_world_size
    integer, allocatable :: counts(:)
    integer, allocatable :: offsets(:)
    integer :: total_particles
    integer :: local_offset
    integer :: local_max_records
    integer :: global_max_records
    integer :: output_particle_count
    real(dp) :: diagnostics(10)
    real(dp) :: reduced_diagnostics(10)
    real(dp) :: reduced_escape_count(6)
    real(dp) :: reduced_escape_charge(6)
    type(t_FluxAccumulator) :: reduced_flux
    logical :: exists

    call MPI_Comm_rank(MPI_COMM_WORLD, mpi_rank, ierr)
    call require_mpi_ok(ierr, "MPI_Comm_rank")
    call MPI_Comm_size(MPI_COMM_WORLD, mpi_world_size, ierr)
    call require_mpi_ok(ierr, "MPI_Comm_size")
    output_particle_count = 0
    if (allocated(history%record_count)) output_particle_count = particle_count
    call mpi_particle_layout(output_particle_count, mpi_world_size, counts, offsets, total_particles, local_offset)
    local_max_records = local_history_max_records(history, output_particle_count)
    call MPI_Allreduce(local_max_records, global_max_records, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
    call require_mpi_ok(ierr, "MPI_Allreduce(max_records)")
    global_max_records = max(1, global_max_records)

    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5pcreate_f(H5P_FILE_ACCESS_F, fapl_id, hdferr)
    call require_ok(hdferr, "h5pcreate_f(file access)")
    call h5pset_fapl_mpio_f(fapl_id, MPI_COMM_WORLD, MPI_INFO_NULL, hdferr)
    call require_ok(hdferr, "h5pset_fapl_mpio_f")
    inquire (file=trim(path), exist=exists)
    if (exists) then
      call h5fopen_f(trim(path), H5F_ACC_RDWR_F, file_id, hdferr, access_prp=fapl_id)
      call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
      if (link_exists(file_id, "/particles")) then
        call h5fclose_f(file_id, hdferr)
        call require_ok(hdferr, "h5fclose_f")
        call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr, access_prp=fapl_id)
        call require_ok(hdferr, "h5fcreate_f("//trim(path)//")")
        call write_product_metadata(file_id)
      end if
    else
      call h5fcreate_f(trim(path), H5F_ACC_TRUNC_F, file_id, hdferr, access_prp=fapl_id)
      call require_ok(hdferr, "h5fcreate_f("//trim(path)//")")
      call write_product_metadata(file_id)
    end if
    call h5pclose_f(fapl_id, hdferr)
    call require_ok(hdferr, "h5pclose_f(file access)")

    call h5gcreate_f(file_id, "/particles", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/particles)")
    call write_particles_group_mpi(group_id, particles, output_particle_count, total_particles, local_offset)
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/particles)")

    call h5gcreate_f(file_id, "/trajectory", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/trajectory)")
    call write_trajectory_group_mpi( &
      group_id, particles, output_particle_count, history, flux, total_particles, local_offset, global_max_records &
    )
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/trajectory)")

    call h5fflush_f(file_id, H5F_SCOPE_LOCAL_F, hdferr)
    call require_ok(hdferr, "h5fflush_f")
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")

    call reduce_flux_all(flux, reduced_flux)
    diagnostics = [ &
      total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, conservation_error, &
      mean_flight_time * total_generated_weight, mean_flight_distance * total_generated_weight, &
      mean_charge * total_generated_weight, mean_velocity * total_generated_weight, total_generated_weight &
    ]
    call MPI_Reduce(diagnostics, reduced_diagnostics, size(diagnostics), MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    call require_mpi_ok(ierr, "MPI_Reduce(diagnostics)")
    call MPI_Reduce(escape_boundary_count, reduced_escape_count, 6, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    call require_mpi_ok(ierr, "MPI_Reduce(escape_boundary_count)")
    call MPI_Reduce(escape_boundary_charge, reduced_escape_charge, 6, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    call require_mpi_ok(ierr, "MPI_Reduce(escape_boundary_charge)")
    call MPI_Barrier(MPI_COMM_WORLD, ierr)
    call require_mpi_ok(ierr, "MPI_Barrier(before serial append)")

    if (mpi_rank == 0) then
      call append_reduced_output_groups( &
        trim(path), reduced_flux, reduced_diagnostics, reduced_escape_count, reduced_escape_charge &
      )
    end if
    call MPI_Barrier(MPI_COMM_WORLD, ierr)
    call require_mpi_ok(ierr, "MPI_Barrier(after serial append)")
  end subroutine write_dust_output_hdf5_mpi

  subroutine flush_dust_record_hdf5_mpi(path, flux, step, record_index)
    use mpi
    character(len=*), intent(in) :: path
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: step
    integer, intent(in) :: record_index
    type(t_FluxAccumulator) :: reduced_flux
    integer :: ierr
    integer :: mpi_rank

    call reduce_flux_all(flux, reduced_flux)
    call MPI_Comm_rank(MPI_COMM_WORLD, mpi_rank, ierr)
    call require_mpi_ok(ierr, "MPI_Comm_rank")
    call MPI_Barrier(MPI_COMM_WORLD, ierr)
    call require_mpi_ok(ierr, "MPI_Barrier(before record flush)")
    if (mpi_rank == 0) call flush_dust_record_hdf5(trim(path), reduced_flux, step, record_index)
    call MPI_Barrier(MPI_COMM_WORLD, ierr)
    call require_mpi_ok(ierr, "MPI_Barrier(after record flush)")
  end subroutine flush_dust_record_hdf5_mpi
#else
  subroutine flush_dust_record_hdf5_spatial_mpi(path, flux, global_shape, global_lower, global_spacing, step, record_index)
    character(len=*), intent(in) :: path
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: global_shape(3)
    real(dp), intent(in) :: global_lower(3)
    real(dp), intent(in) :: global_spacing(3)
    integer, intent(in) :: step
    integer, intent(in) :: record_index

    error stop "DRIFT was built without MPI-HDF5 support"
  end subroutine flush_dust_record_hdf5_spatial_mpi

  subroutine flush_dust_record_hdf5_mpi(path, flux, step, record_index)
    character(len=*), intent(in) :: path
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: step
    integer, intent(in) :: record_index

    error stop "DRIFT was built without MPI-HDF5 support"
  end subroutine flush_dust_record_hdf5_mpi

  subroutine write_dust_output_hdf5_mpi( &
    path, particles, particle_count, history, flux, &
    total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
    conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
    escape_boundary_count, escape_boundary_charge &
  )
    character(len=*), intent(in) :: path
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    type(t_TrajectoryHistory), intent(in) :: history
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), intent(in) :: total_generated_weight
    real(dp), intent(in) :: total_impact_weight
    real(dp), intent(in) :: total_escape_weight
    real(dp), intent(in) :: total_active_weight
    real(dp), intent(in) :: conservation_error
    real(dp), intent(in) :: mean_flight_time
    real(dp), intent(in) :: mean_flight_distance
    real(dp), intent(in) :: mean_charge
    real(dp), intent(in) :: mean_velocity
    real(dp), intent(in) :: escape_boundary_count(6)
    real(dp), intent(in) :: escape_boundary_charge(6)

    call write_dust_output_hdf5( &
      path, particles, particle_count, history, flux, &
      total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
      conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
      escape_boundary_count, escape_boundary_charge &
    )
  end subroutine write_dust_output_hdf5_mpi
#endif

  subroutine write_product_metadata(file_id)
    use HDF5
    integer(HID_T), intent(in) :: file_id

    call write_string_attribute(file_id, "schema", "drift.dust_output")
    call write_string_attribute(file_id, "schema_version", "0.1.0-dev")
    call write_string_attribute(file_id, "schema_status", "draft")
    call write_string_attribute(file_id, "product", "dust_output.h5")
    call write_string_attribute(file_id, "unit_system", "SI")
  end subroutine write_product_metadata

  subroutine write_output_grid_group(file_id, flux)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    type(t_FluxAccumulator), intent(in) :: flux
    integer(HID_T) :: group_id
    integer :: hdferr
    real(dp), allocatable :: axis(:)

    if (.not. flux%enabled) return
    if (link_exists(file_id, "/grid")) return

    call h5gcreate_f(file_id, "/grid", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/grid)")
    call build_output_axis(flux%lower(1), flux%spacing(1), flux%grid_shape(1), axis)
    call write_real64_1d_output_dataset(group_id, "x", axis)
    call build_output_axis(flux%lower(2), flux%spacing(2), flux%grid_shape(2), axis)
    call write_real64_1d_output_dataset(group_id, "y", axis)
    call build_output_axis(flux%lower(3), flux%spacing(3), flux%grid_shape(3), axis)
    call write_real64_1d_output_dataset(group_id, "z", axis)
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/grid)")
  end subroutine write_output_grid_group

  subroutine build_output_axis(lower, spacing, count, axis)
    real(dp), intent(in) :: lower
    real(dp), intent(in) :: spacing
    integer, intent(in) :: count
    real(dp), allocatable, intent(out) :: axis(:)
    integer :: i

    allocate (axis(max(1, count)))
    do i = 1, size(axis)
      axis(i) = lower + (real(i, dp) - 0.5_dp) * spacing
    end do
  end subroutine build_output_axis

  subroutine write_particles_group(group_id, particles, particle_count)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    integer, allocatable :: ints(:)
    real(dp), allocatable :: reals(:)
    character(len=16), allocatable :: statuses(:)
    integer :: iparticle

    allocate (ints(particle_count), reals(particle_count), statuses(particle_count))
    do iparticle = 1, particle_count
      ints(iparticle) = particles(iparticle)%id
      reals(iparticle) = particles(iparticle)%weight
      statuses(iparticle) = status_name(particles(iparticle)%status)
    end do
    call write_int32_1d_dataset(group_id, "particle_id", ints)
    call write_real64_1d_output_dataset(group_id, "weight", reals)
    do iparticle = 1, particle_count
      reals(iparticle) = particles(iparticle)%radius
    end do
    call write_real64_1d_output_dataset(group_id, "size", reals)
    do iparticle = 1, particle_count
      reals(iparticle) = particles(iparticle)%mass
    end do
    call write_real64_1d_output_dataset(group_id, "mass", reals)
    do iparticle = 1, particle_count
      ints(iparticle) = particles(iparticle)%source_face
      reals(iparticle) = particles(iparticle)%source_time
    end do
    call write_int32_1d_dataset(group_id, "source_face", ints)
    call write_real64_1d_output_dataset(group_id, "source_time", reals)
    call write_string_1d_dataset(group_id, "status", statuses)
  end subroutine write_particles_group

  subroutine write_trajectory_group(group_id, particles, particle_count, history, flux)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    type(t_TrajectoryHistory), intent(in) :: history
    type(t_FluxAccumulator), intent(in) :: flux
    integer, allocatable :: record_count(:)
    integer, allocatable :: int_matrix(:, :)
    real(dp), allocatable :: matrix(:, :)
    integer :: max_records

    max_records = 1
    if (allocated(history%record_count)) then
      if (particle_count > 0) max_records = max(1, maxval(history%record_count(1:particle_count)))
    end if
    allocate (record_count(particle_count), matrix(particle_count, max_records), int_matrix(particle_count, max_records))
    record_count = 0
    matrix = 0.0_dp
    int_matrix = -1
    if (allocated(history%record_count) .and. particle_count > 0) then
      record_count = history%record_count(1:particle_count)
    end if
    where (record_count <= 0) record_count = 1
    call write_int32_1d_dataset(group_id, "record_count", record_count)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "t", matrix)
    call write_real64_2d_output_dataset(group_id, "t", matrix)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "x", matrix)
    call write_real64_2d_output_dataset(group_id, "x", matrix)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "y", matrix)
    call write_real64_2d_output_dataset(group_id, "y", matrix)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "z", matrix)
    call write_real64_2d_output_dataset(group_id, "z", matrix)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "vx", matrix)
    call write_real64_2d_output_dataset(group_id, "vx", matrix)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "vy", matrix)
    call write_real64_2d_output_dataset(group_id, "vy", matrix)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "vz", matrix)
    call write_real64_2d_output_dataset(group_id, "vz", matrix)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "Q", matrix)
    call write_real64_2d_output_dataset(group_id, "Q", matrix)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "psi", matrix)
    call write_real64_2d_output_dataset(group_id, "psi", matrix)
    call fill_trajectory_cell_matrix(history, particles, particle_count, max_records, flux, int_matrix)
    call write_int32_2d_output_dataset(group_id, "cell_id", int_matrix)
  end subroutine write_trajectory_group

  subroutine fill_trajectory_real_matrix(history, particles, particle_count, max_records, name, matrix)
    type(t_TrajectoryHistory), intent(in) :: history
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    integer, intent(in) :: max_records
    character(len=*), intent(in) :: name
    real(dp), intent(inout) :: matrix(:, :)
    integer :: iparticle
    integer :: record
    integer :: count

    matrix = 0.0_dp
    if (allocated(history%record_count)) then
      do iparticle = 1, particle_count
        count = min(history%record_count(iparticle), max_records)
        if (count <= 0) cycle
        select case (trim(name))
        case ("t")
          matrix(iparticle, 1:count) = history%t(iparticle, 1:count)
        case ("x")
          matrix(iparticle, 1:count) = history%x(iparticle, 1:count)
        case ("y")
          matrix(iparticle, 1:count) = history%y(iparticle, 1:count)
        case ("z")
          matrix(iparticle, 1:count) = history%z(iparticle, 1:count)
        case ("vx")
          matrix(iparticle, 1:count) = history%vx(iparticle, 1:count)
        case ("vy")
          matrix(iparticle, 1:count) = history%vy(iparticle, 1:count)
        case ("vz")
          matrix(iparticle, 1:count) = history%vz(iparticle, 1:count)
        case ("Q")
          matrix(iparticle, 1:count) = history%q(iparticle, 1:count)
        case ("psi")
          matrix(iparticle, 1:count) = history%psi(iparticle, 1:count)
        end select
      end do
      return
    end if
    do iparticle = 1, particle_count
      record = 1
      select case (trim(name))
      case ("t")
        matrix(iparticle, record) = particles(iparticle)%source_time + particles(iparticle)%flight_time
      case ("x")
        matrix(iparticle, record) = particles(iparticle)%position(1)
      case ("y")
        matrix(iparticle, record) = particles(iparticle)%position(2)
      case ("z")
        matrix(iparticle, record) = particles(iparticle)%position(3)
      case ("vx")
        matrix(iparticle, record) = particles(iparticle)%velocity(1)
      case ("vy")
        matrix(iparticle, record) = particles(iparticle)%velocity(2)
      case ("vz")
        matrix(iparticle, record) = particles(iparticle)%velocity(3)
      case ("Q")
        matrix(iparticle, record) = particles(iparticle)%charge
      case ("psi")
        matrix(iparticle, record) = particle_potential(particles(iparticle))
      end select
    end do
  end subroutine fill_trajectory_real_matrix

  subroutine fill_trajectory_cell_matrix(history, particles, particle_count, max_records, flux, matrix)
    type(t_TrajectoryHistory), intent(in) :: history
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    integer, intent(in) :: max_records
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(inout) :: matrix(:, :)
    integer :: iparticle
    integer :: count

    matrix = -1
    if (allocated(history%record_count)) then
      do iparticle = 1, particle_count
        count = min(history%record_count(iparticle), max_records)
        if (count > 0) matrix(iparticle, 1:count) = history%cell_id(iparticle, 1:count)
      end do
      return
    end if
    do iparticle = 1, particle_count
      matrix(iparticle, 1) = trajectory_cell_id(flux, particles(iparticle)%position)
    end do
  end subroutine fill_trajectory_cell_matrix

#ifdef DRIFT_ENABLE_MPI_HDF5
  subroutine mpi_particle_layout(local_count, world_size, counts, offsets, total_count, local_offset)
    use mpi
    integer, intent(in) :: local_count
    integer, intent(in) :: world_size
    integer, allocatable, intent(out) :: counts(:)
    integer, allocatable, intent(out) :: offsets(:)
    integer, intent(out) :: total_count
    integer, intent(out) :: local_offset
    integer :: ierr
    integer :: rank
    integer :: item

    allocate (counts(world_size), offsets(world_size))
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    call require_mpi_ok(ierr, "MPI_Comm_rank(layout)")
    call MPI_Allgather(local_count, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, MPI_COMM_WORLD, ierr)
    call require_mpi_ok(ierr, "MPI_Allgather(particle_count)")
    offsets(1) = 0
    do item = 2, world_size
      offsets(item) = offsets(item - 1) + counts(item - 1)
    end do
    total_count = sum(counts)
    local_offset = offsets(rank + 1)
  end subroutine mpi_particle_layout

  integer function local_history_max_records(history, particle_count) result(max_records)
    type(t_TrajectoryHistory), intent(in) :: history
    integer, intent(in) :: particle_count

    max_records = 1
    if (allocated(history%record_count) .and. particle_count > 0) then
      max_records = max(1, maxval(history%record_count(1:particle_count)))
    end if
  end function local_history_max_records

  subroutine write_particles_group_mpi(group_id, particles, particle_count, total_particles, local_offset)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    integer, intent(in) :: total_particles
    integer, intent(in) :: local_offset
    integer, allocatable :: ints(:)
    real(dp), allocatable :: reals(:)
    character(len=16), allocatable :: statuses(:)
    integer :: iparticle

    allocate (ints(particle_count), reals(particle_count), statuses(particle_count))
    do iparticle = 1, particle_count
      ints(iparticle) = particles(iparticle)%id
      reals(iparticle) = particles(iparticle)%weight
      statuses(iparticle) = status_name(particles(iparticle)%status)
    end do
    call write_int32_1d_dataset_mpi(group_id, "particle_id", ints, total_particles, local_offset)
    call write_real64_1d_dataset_mpi(group_id, "weight", reals, total_particles, local_offset)
    do iparticle = 1, particle_count
      reals(iparticle) = particles(iparticle)%radius
    end do
    call write_real64_1d_dataset_mpi(group_id, "size", reals, total_particles, local_offset)
    do iparticle = 1, particle_count
      reals(iparticle) = particles(iparticle)%mass
    end do
    call write_real64_1d_dataset_mpi(group_id, "mass", reals, total_particles, local_offset)
    do iparticle = 1, particle_count
      ints(iparticle) = particles(iparticle)%source_face
      reals(iparticle) = particles(iparticle)%source_time
    end do
    call write_int32_1d_dataset_mpi(group_id, "source_face", ints, total_particles, local_offset)
    call write_real64_1d_dataset_mpi(group_id, "source_time", reals, total_particles, local_offset)
    call write_string_1d_dataset_mpi(group_id, "status", statuses, total_particles, local_offset)
  end subroutine write_particles_group_mpi

  subroutine write_trajectory_group_mpi(group_id, particles, particle_count, history, flux, total_particles, local_offset, max_records)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    type(t_TrajectoryHistory), intent(in) :: history
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: total_particles
    integer, intent(in) :: local_offset
    integer, intent(in) :: max_records
    integer, allocatable :: record_count(:)
    integer, allocatable :: int_matrix(:, :)
    real(dp), allocatable :: matrix(:, :)

    allocate (record_count(particle_count), matrix(particle_count, max_records), int_matrix(particle_count, max_records))
    record_count = 0
    if (allocated(history%record_count) .and. particle_count > 0) then
      record_count = history%record_count(1:particle_count)
    end if
    where (record_count <= 0) record_count = 1
    call write_int32_1d_dataset_mpi(group_id, "record_count", record_count, total_particles, local_offset)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "t", matrix)
    call write_real64_2d_dataset_mpi(group_id, "t", matrix, total_particles, local_offset, max_records)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "x", matrix)
    call write_real64_2d_dataset_mpi(group_id, "x", matrix, total_particles, local_offset, max_records)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "y", matrix)
    call write_real64_2d_dataset_mpi(group_id, "y", matrix, total_particles, local_offset, max_records)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "z", matrix)
    call write_real64_2d_dataset_mpi(group_id, "z", matrix, total_particles, local_offset, max_records)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "vx", matrix)
    call write_real64_2d_dataset_mpi(group_id, "vx", matrix, total_particles, local_offset, max_records)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "vy", matrix)
    call write_real64_2d_dataset_mpi(group_id, "vy", matrix, total_particles, local_offset, max_records)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "vz", matrix)
    call write_real64_2d_dataset_mpi(group_id, "vz", matrix, total_particles, local_offset, max_records)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "Q", matrix)
    call write_real64_2d_dataset_mpi(group_id, "Q", matrix, total_particles, local_offset, max_records)
    call fill_trajectory_real_matrix(history, particles, particle_count, max_records, "psi", matrix)
    call write_real64_2d_dataset_mpi(group_id, "psi", matrix, total_particles, local_offset, max_records)
    call fill_trajectory_cell_matrix(history, particles, particle_count, max_records, flux, int_matrix)
    call write_int32_2d_dataset_mpi(group_id, "cell_id", int_matrix, total_particles, local_offset, max_records)
  end subroutine write_trajectory_group_mpi

  subroutine write_real64_1d_dataset_mpi(group_id, name, data, total_count, local_offset)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: data(:)
    integer, intent(in) :: total_count
    integer, intent(in) :: local_offset
    integer(HID_T) :: space_id
    integer(HID_T) :: mem_space_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: dxpl_id
    integer(HSIZE_T) :: file_dims(1)
    integer(HSIZE_T) :: mem_dims(1)
    integer(HSIZE_T) :: start(1)
    integer(HSIZE_T) :: count(1)
    integer :: hdferr

    file_dims = [int(total_count, HSIZE_T)]
    mem_dims = [int(max(1, size(data)), HSIZE_T)]
    start = [int(local_offset, HSIZE_T)]
    count = [int(size(data), HSIZE_T)]
    call h5screate_simple_f(1, file_dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_DOUBLE, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(name)//")")
    call h5screate_simple_f(1, mem_dims, mem_space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f(mem "//trim(name)//")")
    call select_or_none(space_id, mem_space_id, start, count, hdferr)
    call require_ok(hdferr, "h5sselect_hyperslab_f("//trim(name)//")")
    call collective_xfer(dxpl_id)
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, data, mem_dims, hdferr, &
      file_space_id=space_id, mem_space_id=mem_space_id, xfer_prp=dxpl_id)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call close_dataset_write_ids(dataset_id, space_id, mem_space_id, dxpl_id)
  end subroutine write_real64_1d_dataset_mpi

  subroutine write_int32_1d_dataset_mpi(group_id, name, data, total_count, local_offset)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    integer, intent(in) :: data(:)
    integer, intent(in) :: total_count
    integer, intent(in) :: local_offset
    integer(HID_T) :: space_id
    integer(HID_T) :: mem_space_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: dxpl_id
    integer(HSIZE_T) :: file_dims(1)
    integer(HSIZE_T) :: mem_dims(1)
    integer(HSIZE_T) :: start(1)
    integer(HSIZE_T) :: count(1)
    integer :: hdferr

    file_dims = [int(total_count, HSIZE_T)]
    mem_dims = [int(max(1, size(data)), HSIZE_T)]
    start = [int(local_offset, HSIZE_T)]
    count = [int(size(data), HSIZE_T)]
    call h5screate_simple_f(1, file_dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_INTEGER, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(name)//")")
    call h5screate_simple_f(1, mem_dims, mem_space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f(mem "//trim(name)//")")
    call select_or_none(space_id, mem_space_id, start, count, hdferr)
    call require_ok(hdferr, "h5sselect_hyperslab_f("//trim(name)//")")
    call collective_xfer(dxpl_id)
    call h5dwrite_f(dataset_id, H5T_NATIVE_INTEGER, data, mem_dims, hdferr, &
      file_space_id=space_id, mem_space_id=mem_space_id, xfer_prp=dxpl_id)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call close_dataset_write_ids(dataset_id, space_id, mem_space_id, dxpl_id)
  end subroutine write_int32_1d_dataset_mpi

  subroutine write_string_1d_dataset_mpi(group_id, name, data, total_count, local_offset)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: data(:)
    integer, intent(in) :: total_count
    integer, intent(in) :: local_offset
    integer(HID_T) :: type_id
    integer(HID_T) :: space_id
    integer(HID_T) :: mem_space_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: dxpl_id
    integer(HSIZE_T) :: file_dims(1)
    integer(HSIZE_T) :: mem_dims(1)
    integer(HSIZE_T) :: start(1)
    integer(HSIZE_T) :: count(1)
    integer :: hdferr

    file_dims = [int(total_count, HSIZE_T)]
    mem_dims = [int(max(1, size(data)), HSIZE_T)]
    start = [int(local_offset, HSIZE_T)]
    count = [int(size(data), HSIZE_T)]
    call h5tcopy_f(H5T_FORTRAN_S1, type_id, hdferr)
    call require_ok(hdferr, "h5tcopy_f("//trim(name)//")")
    call h5tset_size_f(type_id, int(len(data), SIZE_T), hdferr)
    call require_ok(hdferr, "h5tset_size_f("//trim(name)//")")
    call h5screate_simple_f(1, file_dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), type_id, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(name)//")")
    call h5screate_simple_f(1, mem_dims, mem_space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f(mem "//trim(name)//")")
    call select_or_none(space_id, mem_space_id, start, count, hdferr)
    call require_ok(hdferr, "h5sselect_hyperslab_f("//trim(name)//")")
    call collective_xfer(dxpl_id)
    call h5dwrite_f(dataset_id, type_id, data, mem_dims, hdferr, &
      file_space_id=space_id, mem_space_id=mem_space_id, xfer_prp=dxpl_id)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call close_dataset_write_ids(dataset_id, space_id, mem_space_id, dxpl_id)
    call h5tclose_f(type_id, hdferr)
    call require_ok(hdferr, "h5tclose_f")
  end subroutine write_string_1d_dataset_mpi

  subroutine write_real64_2d_dataset_mpi(group_id, name, data, total_particles, local_offset, max_records)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: data(:, :)
    integer, intent(in) :: total_particles
    integer, intent(in) :: local_offset
    integer, intent(in) :: max_records
    real(dp), allocatable :: raw(:, :)
    integer(HID_T) :: space_id
    integer(HID_T) :: mem_space_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: dxpl_id
    integer(HSIZE_T) :: file_dims(2)
    integer(HSIZE_T) :: mem_dims(2)
    integer(HSIZE_T) :: start(2)
    integer(HSIZE_T) :: count(2)
    integer :: hdferr
    integer :: i
    integer :: j

    allocate (raw(max_records, max(1, size(data, 1))))
    raw = 0.0_dp
    do j = 1, max_records
      do i = 1, size(data, 1)
        raw(j, i) = data(i, j)
      end do
    end do
    file_dims = [int(max_records, HSIZE_T), int(total_particles, HSIZE_T)]
    mem_dims = [int(max_records, HSIZE_T), int(max(1, size(data, 1)), HSIZE_T)]
    start = [0_HSIZE_T, int(local_offset, HSIZE_T)]
    count = [int(max_records, HSIZE_T), int(size(data, 1), HSIZE_T)]
    call create_collective_2d_dataset(group_id, name, H5T_NATIVE_DOUBLE, file_dims, dataset_id)
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(name)//")")
    call h5screate_simple_f(2, mem_dims, mem_space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f(mem "//trim(name)//")")
    call select_or_none(space_id, mem_space_id, start, count, hdferr)
    call require_ok(hdferr, "h5sselect_hyperslab_f("//trim(name)//")")
    call collective_xfer(dxpl_id)
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, raw, mem_dims, hdferr, &
      file_space_id=space_id, mem_space_id=mem_space_id, xfer_prp=dxpl_id)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call close_dataset_write_ids(dataset_id, space_id, mem_space_id, dxpl_id)
  end subroutine write_real64_2d_dataset_mpi

  subroutine write_int32_2d_dataset_mpi(group_id, name, data, total_particles, local_offset, max_records)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    integer, intent(in) :: data(:, :)
    integer, intent(in) :: total_particles
    integer, intent(in) :: local_offset
    integer, intent(in) :: max_records
    integer, allocatable :: raw(:, :)
    integer(HID_T) :: space_id
    integer(HID_T) :: mem_space_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: dxpl_id
    integer(HSIZE_T) :: file_dims(2)
    integer(HSIZE_T) :: mem_dims(2)
    integer(HSIZE_T) :: start(2)
    integer(HSIZE_T) :: count(2)
    integer :: hdferr
    integer :: i
    integer :: j

    allocate (raw(max_records, max(1, size(data, 1))))
    raw = -1
    do j = 1, max_records
      do i = 1, size(data, 1)
        raw(j, i) = data(i, j)
      end do
    end do
    file_dims = [int(max_records, HSIZE_T), int(total_particles, HSIZE_T)]
    mem_dims = [int(max_records, HSIZE_T), int(max(1, size(data, 1)), HSIZE_T)]
    start = [0_HSIZE_T, int(local_offset, HSIZE_T)]
    count = [int(max_records, HSIZE_T), int(size(data, 1), HSIZE_T)]
    call create_collective_2d_dataset(group_id, name, H5T_NATIVE_INTEGER, file_dims, dataset_id)
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(name)//")")
    call h5screate_simple_f(2, mem_dims, mem_space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f(mem "//trim(name)//")")
    call select_or_none(space_id, mem_space_id, start, count, hdferr)
    call require_ok(hdferr, "h5sselect_hyperslab_f("//trim(name)//")")
    call collective_xfer(dxpl_id)
    call h5dwrite_f(dataset_id, H5T_NATIVE_INTEGER, raw, mem_dims, hdferr, &
      file_space_id=space_id, mem_space_id=mem_space_id, xfer_prp=dxpl_id)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call close_dataset_write_ids(dataset_id, space_id, mem_space_id, dxpl_id)
  end subroutine write_int32_2d_dataset_mpi

  subroutine create_collective_2d_dataset(group_id, name, type_id, dims, dataset_id)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    integer(HID_T), intent(in) :: type_id
    integer(HSIZE_T), intent(in) :: dims(2)
    integer(HID_T), intent(out) :: dataset_id
    integer(HID_T) :: space_id
    integer :: hdferr

    call h5screate_simple_f(2, dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), type_id, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
  end subroutine create_collective_2d_dataset

  subroutine create_collective_4d_dataset(group_id, name, type_id, dims, dataset_id)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    integer(HID_T), intent(in) :: type_id
    integer(HSIZE_T), intent(in) :: dims(4)
    integer(HID_T), intent(out) :: dataset_id
    integer(HID_T) :: space_id
    integer :: hdferr

    call h5screate_simple_f(4, dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), type_id, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
  end subroutine create_collective_4d_dataset

  subroutine select_or_none(file_space_id, mem_space_id, start, count, hdferr)
    use HDF5
    integer(HID_T), intent(in) :: file_space_id
    integer(HID_T), intent(in) :: mem_space_id
    integer(HSIZE_T), intent(in) :: start(:)
    integer(HSIZE_T), intent(in) :: count(:)
    integer, intent(out) :: hdferr
    integer(HSIZE_T), allocatable :: zero_start(:)

    if (any(count == 0_HSIZE_T)) then
      call h5sselect_none_f(file_space_id, hdferr)
      if (hdferr /= 0) return
      call h5sselect_none_f(mem_space_id, hdferr)
    else
      call h5sselect_hyperslab_f(file_space_id, H5S_SELECT_SET_F, start, count, hdferr)
      if (hdferr /= 0) return
      allocate (zero_start(size(count)))
      zero_start = 0_HSIZE_T
      call h5sselect_hyperslab_f(mem_space_id, H5S_SELECT_SET_F, zero_start, count, hdferr)
    end if
  end subroutine select_or_none

  subroutine collective_xfer(dxpl_id)
    use HDF5
    integer(HID_T), intent(out) :: dxpl_id
    integer :: hdferr

    call h5pcreate_f(H5P_DATASET_XFER_F, dxpl_id, hdferr)
    call require_ok(hdferr, "h5pcreate_f(dataset xfer)")
    call h5pset_dxpl_mpio_f(dxpl_id, H5FD_MPIO_COLLECTIVE_F, hdferr)
    call require_ok(hdferr, "h5pset_dxpl_mpio_f")
  end subroutine collective_xfer

  subroutine close_dataset_write_ids(dataset_id, space_id, mem_space_id, dxpl_id)
    use HDF5
    integer(HID_T), intent(in) :: dataset_id
    integer(HID_T), intent(in) :: space_id
    integer(HID_T), intent(in) :: mem_space_id
    integer(HID_T), intent(in) :: dxpl_id
    integer :: hdferr

    call h5pclose_f(dxpl_id, hdferr)
    call require_ok(hdferr, "h5pclose_f(dataset xfer)")
    call h5sclose_f(mem_space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(mem)")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(file)")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine close_dataset_write_ids

  subroutine reduce_flux_all(source, target)
    use mpi
    type(t_FluxAccumulator), intent(in) :: source
    type(t_FluxAccumulator), intent(out) :: target

    target = source
    if (.not. target%enabled) return
    if (allocated(target%n_d)) call allreduce_real_vector(target%n_d, "flux n_d")
    if (allocated(target%rho_q)) call allreduce_real_vector(target%rho_q, "flux rho_q")
    if (allocated(target%solid_volume_fraction)) call allreduce_real_vector(target%solid_volume_fraction, "flux volume fraction")
    if (allocated(target%gamma_x)) call allreduce_real_vector(target%gamma_x, "flux gamma_x")
    if (allocated(target%gamma_y)) call allreduce_real_vector(target%gamma_y, "flux gamma_y")
    if (allocated(target%gamma_z)) call allreduce_real_vector(target%gamma_z, "flux gamma_z")
    if (allocated(target%charge_gamma_x)) call allreduce_real_vector(target%charge_gamma_x, "flux charge_gamma_x")
    if (allocated(target%charge_gamma_y)) call allreduce_real_vector(target%charge_gamma_y, "flux charge_gamma_y")
    if (allocated(target%charge_gamma_z)) call allreduce_real_vector(target%charge_gamma_z, "flux charge_gamma_z")
    if (allocated(target%volume_gamma_x)) call allreduce_real_vector(target%volume_gamma_x, "flux volume_gamma_x")
    if (allocated(target%volume_gamma_y)) call allreduce_real_vector(target%volume_gamma_y, "flux volume_gamma_y")
    if (allocated(target%volume_gamma_z)) call allreduce_real_vector(target%volume_gamma_z, "flux volume_gamma_z")
    if (allocated(target%generated_count)) call allreduce_real_vector(target%generated_count, "grid generated_count")
    if (allocated(target%generated_charge)) call allreduce_real_vector(target%generated_charge, "grid generated_charge")
    if (allocated(target%generated_volume)) call allreduce_real_vector(target%generated_volume, "grid generated_volume")
    if (allocated(target%impact_count)) call allreduce_real_vector(target%impact_count, "grid impact_count")
    if (allocated(target%impact_charge)) call allreduce_real_vector(target%impact_charge, "grid impact_charge")
    if (allocated(target%impact_volume)) call allreduce_real_vector(target%impact_volume, "grid impact_volume")
    if (allocated(target%impact_speed)) call allreduce_real_vector(target%impact_speed, "grid impact_speed")
  end subroutine reduce_flux_all

  subroutine allreduce_real_vector(values, context)
    use mpi
    real(dp), allocatable, intent(inout) :: values(:)
    character(len=*), intent(in) :: context
    real(dp), allocatable :: reduced(:)
    integer :: ierr

    allocate (reduced(size(values)))
    call MPI_Allreduce(values, reduced, size(values), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    call require_mpi_ok(ierr, "MPI_Allreduce("//trim(context)//")")
    values = reduced
  end subroutine allreduce_real_vector

  subroutine append_reduced_output_groups(path, flux, diagnostics, escape_count, escape_charge)
    use HDF5
    character(len=*), intent(in) :: path
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), intent(in) :: diagnostics(10)
    real(dp), intent(in) :: escape_count(6)
    real(dp), intent(in) :: escape_charge(6)
    integer(HID_T) :: file_id
    integer(HID_T) :: group_id
    integer :: hdferr
    real(dp) :: denominator

    call h5open_f(hdferr)
    call require_ok(hdferr, "h5open_f")
    call h5fopen_f(trim(path), H5F_ACC_RDWR_F, file_id, hdferr)
    call require_ok(hdferr, "h5fopen_f("//trim(path)//")")
    call write_output_grid_group(file_id, flux)
    call h5gcreate_f(file_id, "/dust_density", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/dust_density)")
    call write_flux_density_group(group_id, flux)
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/dust_density)")
    call h5gcreate_f(file_id, "/dust_flux", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/dust_flux)")
    call write_flux_vector_group(group_id, flux, "Gamma_x", "Gamma_y", "Gamma_z")
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/dust_flux)")
    call h5gcreate_f(file_id, "/dust_charge_flux", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/dust_charge_flux)")
    call write_flux_vector_group(group_id, flux, "Jx", "Jy", "Jz")
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/dust_charge_flux)")
    call h5gcreate_f(file_id, "/dust_volume_flux", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/dust_volume_flux)")
    call write_flux_vector_group(group_id, flux, "Vx", "Vy", "Vz")
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/dust_volume_flux)")
    call h5gcreate_f(file_id, "/grid_accumulation", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/grid_accumulation)")
    call write_grid_accumulation_group(group_id, flux)
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/grid_accumulation)")
    call h5gcreate_f(file_id, "/diagnostics", group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f(/diagnostics)")
    denominator = diagnostics(10)
    call write_diagnostics_group( &
      group_id, diagnostics(1), diagnostics(2), diagnostics(3), diagnostics(4), diagnostics(5), &
      safe_divide(diagnostics(6), denominator), safe_divide(diagnostics(7), denominator), &
      safe_divide(diagnostics(8), denominator), safe_divide(diagnostics(9), denominator), &
      escape_count, escape_charge &
    )
    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f(/diagnostics)")
    call h5fflush_f(file_id, H5F_SCOPE_LOCAL_F, hdferr)
    call require_ok(hdferr, "h5fflush_f")
    call h5fclose_f(file_id, hdferr)
    call require_ok(hdferr, "h5fclose_f")
    call h5close_f(hdferr)
    call require_ok(hdferr, "h5close_f")
  end subroutine append_reduced_output_groups

  subroutine require_mpi_ok(status, context)
    use mpi
    integer, intent(in) :: status
    character(len=*), intent(in) :: context

    if (status /= MPI_SUCCESS) then
      write (0, "(A,A)") "MPI error: ", trim(context)
      error stop "MPI operation failed"
    end if
  end subroutine require_mpi_ok
#endif

  subroutine write_flux_density_group(group_id, flux)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_FluxAccumulator), intent(in) :: flux

    call write_flux_flat_dataset(group_id, "n_d", flux, flux%n_d)
    call write_flux_flat_dataset(group_id, "rho_q", flux, flux%rho_q)
    call write_flux_flat_dataset(group_id, "solid_volume_fraction", flux, flux%solid_volume_fraction)
  end subroutine write_flux_density_group

  subroutine write_flux_vector_group(group_id, flux, name_x, name_y, name_z)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_FluxAccumulator), intent(in) :: flux
    character(len=*), intent(in) :: name_x
    character(len=*), intent(in) :: name_y
    character(len=*), intent(in) :: name_z

    select case (trim(name_x))
    case ("Gamma_x")
      call write_flux_flat_dataset(group_id, name_x, flux, flux%gamma_x)
      call write_flux_flat_dataset(group_id, name_y, flux, flux%gamma_y)
      call write_flux_flat_dataset(group_id, name_z, flux, flux%gamma_z)
    case ("Jx")
      call write_flux_flat_dataset(group_id, name_x, flux, flux%charge_gamma_x)
      call write_flux_flat_dataset(group_id, name_y, flux, flux%charge_gamma_y)
      call write_flux_flat_dataset(group_id, name_z, flux, flux%charge_gamma_z)
    case default
      call write_flux_flat_dataset(group_id, name_x, flux, flux%volume_gamma_x)
      call write_flux_flat_dataset(group_id, name_y, flux, flux%volume_gamma_y)
      call write_flux_flat_dataset(group_id, name_z, flux, flux%volume_gamma_z)
    end select
  end subroutine write_flux_vector_group

  subroutine write_grid_accumulation_group(group_id, flux)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_FluxAccumulator), intent(in) :: flux

    call write_flux_flat_dataset(group_id, "generated_count", flux, flux%generated_count)
    call write_flux_flat_dataset(group_id, "generated_charge", flux, flux%generated_charge)
    call write_flux_flat_dataset(group_id, "generated_volume", flux, flux%generated_volume)
    call write_flux_flat_dataset(group_id, "impact_count", flux, flux%impact_count)
    call write_flux_flat_dataset(group_id, "impact_charge", flux, flux%impact_charge)
    call write_flux_flat_dataset(group_id, "impact_volume", flux, flux%impact_volume)
    call write_flux_flat_dataset(group_id, "impact_speed_moment", flux, flux%impact_speed)
  end subroutine write_grid_accumulation_group

#ifdef DRIFT_ENABLE_MPI_HDF5
  subroutine initialize_global_flux_metadata(global_flux, local_flux, global_shape, global_lower, global_spacing)
    type(t_FluxAccumulator), intent(out) :: global_flux
    type(t_FluxAccumulator), intent(in) :: local_flux
    integer, intent(in) :: global_shape(3)
    real(dp), intent(in) :: global_lower(3)
    real(dp), intent(in) :: global_spacing(3)

    global_flux%enabled = local_flux%enabled
    global_flux%grid_shape = global_shape
    global_flux%nsize = local_flux%nsize
    global_flux%lower = global_lower
    global_flux%spacing = global_spacing
    global_flux%upper = global_lower + global_spacing * real(global_shape, dp)
    global_flux%cell_volume = max(product(global_spacing), tiny(1.0_dp))
  end subroutine initialize_global_flux_metadata

  subroutine write_flux_density_group_spatial_mpi(group_id, flux, global_shape, global_lower, global_spacing)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: global_shape(3)
    real(dp), intent(in) :: global_lower(3)
    real(dp), intent(in) :: global_spacing(3)

    call write_flux_flat_dataset_spatial_mpi(group_id, "n_d", flux, flux%n_d, global_shape, global_lower, global_spacing)
    call write_flux_flat_dataset_spatial_mpi(group_id, "rho_q", flux, flux%rho_q, global_shape, global_lower, global_spacing)
    call write_flux_flat_dataset_spatial_mpi( &
      group_id, "solid_volume_fraction", flux, flux%solid_volume_fraction, global_shape, global_lower, global_spacing &
    )
  end subroutine write_flux_density_group_spatial_mpi

  subroutine write_flux_vector_group_spatial_mpi(group_id, flux, global_shape, global_lower, global_spacing, x_name, y_name, z_name)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: global_shape(3)
    real(dp), intent(in) :: global_lower(3)
    real(dp), intent(in) :: global_spacing(3)
    character(len=*), intent(in) :: x_name
    character(len=*), intent(in) :: y_name
    character(len=*), intent(in) :: z_name

    select case (trim(x_name))
    case ("Gamma_x")
      call write_flux_flat_dataset_spatial_mpi(group_id, x_name, flux, flux%gamma_x, global_shape, global_lower, global_spacing)
      call write_flux_flat_dataset_spatial_mpi(group_id, y_name, flux, flux%gamma_y, global_shape, global_lower, global_spacing)
      call write_flux_flat_dataset_spatial_mpi(group_id, z_name, flux, flux%gamma_z, global_shape, global_lower, global_spacing)
    case ("Jx")
      call write_flux_flat_dataset_spatial_mpi(group_id, x_name, flux, flux%charge_gamma_x, global_shape, global_lower, global_spacing)
      call write_flux_flat_dataset_spatial_mpi(group_id, y_name, flux, flux%charge_gamma_y, global_shape, global_lower, global_spacing)
      call write_flux_flat_dataset_spatial_mpi(group_id, z_name, flux, flux%charge_gamma_z, global_shape, global_lower, global_spacing)
    case ("Vx")
      call write_flux_flat_dataset_spatial_mpi(group_id, x_name, flux, flux%volume_gamma_x, global_shape, global_lower, global_spacing)
      call write_flux_flat_dataset_spatial_mpi(group_id, y_name, flux, flux%volume_gamma_y, global_shape, global_lower, global_spacing)
      call write_flux_flat_dataset_spatial_mpi(group_id, z_name, flux, flux%volume_gamma_z, global_shape, global_lower, global_spacing)
    case default
      error stop "unknown spatial flux vector group"
    end select
  end subroutine write_flux_vector_group_spatial_mpi

  subroutine write_grid_accumulation_group_spatial_mpi(group_id, flux, global_shape, global_lower, global_spacing)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: global_shape(3)
    real(dp), intent(in) :: global_lower(3)
    real(dp), intent(in) :: global_spacing(3)

    call write_flux_flat_dataset_spatial_mpi(group_id, "generated_count", flux, flux%generated_count, global_shape, global_lower, global_spacing)
    call write_flux_flat_dataset_spatial_mpi(group_id, "generated_charge", flux, flux%generated_charge, global_shape, global_lower, global_spacing)
    call write_flux_flat_dataset_spatial_mpi(group_id, "generated_volume", flux, flux%generated_volume, global_shape, global_lower, global_spacing)
    call write_flux_flat_dataset_spatial_mpi(group_id, "impact_count", flux, flux%impact_count, global_shape, global_lower, global_spacing)
    call write_flux_flat_dataset_spatial_mpi(group_id, "impact_charge", flux, flux%impact_charge, global_shape, global_lower, global_spacing)
    call write_flux_flat_dataset_spatial_mpi(group_id, "impact_volume", flux, flux%impact_volume, global_shape, global_lower, global_spacing)
    call write_flux_flat_dataset_spatial_mpi(group_id, "impact_speed_moment", flux, flux%impact_speed, global_shape, global_lower, global_spacing)
  end subroutine write_grid_accumulation_group_spatial_mpi
#endif

  subroutine write_diagnostics_group( &
    group_id, total_generated_weight, total_impact_weight, total_escape_weight, total_active_weight, &
    conservation_error, mean_flight_time, mean_flight_distance, mean_charge, mean_velocity, &
    escape_boundary_count, escape_boundary_charge &
  )
    use HDF5
    integer(HID_T), intent(in) :: group_id
    real(dp), intent(in) :: total_generated_weight
    real(dp), intent(in) :: total_impact_weight
    real(dp), intent(in) :: total_escape_weight
    real(dp), intent(in) :: total_active_weight
    real(dp), intent(in) :: conservation_error
    real(dp), intent(in) :: mean_flight_time
    real(dp), intent(in) :: mean_flight_distance
    real(dp), intent(in) :: mean_charge
    real(dp), intent(in) :: mean_velocity
    real(dp), intent(in) :: escape_boundary_count(6)
    real(dp), intent(in) :: escape_boundary_charge(6)
    character(len=5) :: names(6)

    names = ["x_min", "x_max", "y_min", "y_max", "z_min", "z_max"]
    call write_real64_scalar_dataset(group_id, "total_emission_rate", total_generated_weight)
    call write_real64_scalar_dataset(group_id, "total_impact_rate", total_impact_weight)
    call write_real64_scalar_dataset(group_id, "total_escape_rate", total_escape_weight)
    call write_real64_scalar_dataset(group_id, "active_rate", total_active_weight)
    call write_real64_scalar_dataset(group_id, "particle_conservation_error", conservation_error)
    call write_real64_scalar_dataset(group_id, "mean_flight_time", mean_flight_time)
    call write_real64_scalar_dataset(group_id, "mean_flight_distance", mean_flight_distance)
    call write_real64_scalar_dataset(group_id, "mean_charge", mean_charge)
    call write_real64_scalar_dataset(group_id, "mean_velocity", mean_velocity)
    call write_string_1d_dataset(group_id, "escape_boundary_name", names)
    call write_real64_1d_output_dataset(group_id, "escape_boundary_count", escape_boundary_count)
    call write_real64_1d_output_dataset(group_id, "escape_boundary_charge", escape_boundary_charge)
  end subroutine write_diagnostics_group

  subroutine write_string_attribute(object_id, name, value)
    use HDF5
    integer(HID_T), intent(in) :: object_id
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: value
    integer(HID_T) :: type_id
    integer(HID_T) :: space_id
    integer(HID_T) :: attr_id
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr

    dims = [1_HSIZE_T]
    call h5screate_f(H5S_SCALAR_F, space_id, hdferr)
    call require_ok(hdferr, "h5screate_f(attribute)")
    call h5tcopy_f(H5T_FORTRAN_S1, type_id, hdferr)
    call require_ok(hdferr, "h5tcopy_f(attribute)")
    call h5tset_size_f(type_id, int(max(1, len_trim(value)), SIZE_T), hdferr)
    call require_ok(hdferr, "h5tset_size_f(attribute)")
    call h5acreate_f(object_id, trim(name), type_id, space_id, attr_id, hdferr)
    call require_ok(hdferr, "h5acreate_f("//trim(name)//")")
    call h5awrite_f(attr_id, type_id, trim(value), dims, hdferr)
    call require_ok(hdferr, "h5awrite_f("//trim(name)//")")
    call h5aclose_f(attr_id, hdferr)
    call require_ok(hdferr, "h5aclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5tclose_f(type_id, hdferr)
    call require_ok(hdferr, "h5tclose_f")
  end subroutine write_string_attribute

  subroutine write_real64_scalar_dataset(group_id, name, value)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: value
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr

    dims = [1_HSIZE_T]
    call h5screate_f(H5S_SCALAR_F, space_id, hdferr)
    call require_ok(hdferr, "h5screate_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_DOUBLE, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, value, dims, hdferr)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
  end subroutine write_real64_scalar_dataset

  subroutine write_real64_1d_output_dataset(group_id, name, data)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: data(:)
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr

    dims = [int(size(data), HSIZE_T)]
    call h5screate_simple_f(1, dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_DOUBLE, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, data, dims, hdferr)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
  end subroutine write_real64_1d_output_dataset

  subroutine write_int32_1d_dataset(group_id, name, data)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    integer, intent(in) :: data(:)
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr

    dims = [int(size(data), HSIZE_T)]
    call h5screate_simple_f(1, dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_INTEGER, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5dwrite_f(dataset_id, H5T_NATIVE_INTEGER, data, dims, hdferr)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
  end subroutine write_int32_1d_dataset

  subroutine write_string_1d_dataset(group_id, name, data)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: data(:)
    integer(HID_T) :: type_id
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(1)
    integer :: hdferr

    dims = [int(size(data), HSIZE_T)]
    call h5screate_simple_f(1, dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5tcopy_f(H5T_FORTRAN_S1, type_id, hdferr)
    call require_ok(hdferr, "h5tcopy_f("//trim(name)//")")
    call h5tset_size_f(type_id, int(len(data), SIZE_T), hdferr)
    call require_ok(hdferr, "h5tset_size_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), type_id, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5dwrite_f(dataset_id, type_id, data, dims, hdferr)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5tclose_f(type_id, hdferr)
    call require_ok(hdferr, "h5tclose_f")
  end subroutine write_string_1d_dataset

  subroutine write_real64_2d_output_dataset(group_id, name, data)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: data(:, :)
    real(dp), allocatable :: raw(:, :)
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(2)
    integer :: hdferr
    integer :: i
    integer :: j

    allocate (raw(size(data, 2), size(data, 1)))
    do j = 1, size(data, 2)
      do i = 1, size(data, 1)
        raw(j, i) = data(i, j)
      end do
    end do
    dims = [int(size(raw, 1), HSIZE_T), int(size(raw, 2), HSIZE_T)]
    call h5screate_simple_f(2, dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_DOUBLE, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, raw, dims, hdferr)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
  end subroutine write_real64_2d_output_dataset

  subroutine write_int32_2d_output_dataset(group_id, name, data)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    integer, intent(in) :: data(:, :)
    integer, allocatable :: raw(:, :)
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(2)
    integer :: hdferr
    integer :: i
    integer :: j

    allocate (raw(size(data, 2), size(data, 1)))
    do j = 1, size(data, 2)
      do i = 1, size(data, 1)
        raw(j, i) = data(i, j)
      end do
    end do
    dims = [int(size(raw, 1), HSIZE_T), int(size(raw, 2), HSIZE_T)]
    call h5screate_simple_f(2, dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_INTEGER, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5dwrite_f(dataset_id, H5T_NATIVE_INTEGER, raw, dims, hdferr)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
  end subroutine write_int32_2d_output_dataset

  subroutine write_flux_flat_dataset(group_id, name, flux, values)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), allocatable, intent(in) :: values(:)
    real(dp), allocatable :: raw(:, :, :, :)
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(4)
    integer :: hdferr
    integer :: i
    integer :: j
    integer :: k
    integer :: size_slot
    integer :: cell
    integer :: slot

    if (flux%enabled .and. allocated(values)) then
      allocate (raw(flux%nsize, flux%grid_shape(3), flux%grid_shape(2), flux%grid_shape(1)))
      do i = 1, flux%grid_shape(1)
        do j = 1, flux%grid_shape(2)
          do k = 1, flux%grid_shape(3)
            cell = i + (j - 1) * flux%grid_shape(1) + (k - 1) * flux%grid_shape(1) * flux%grid_shape(2)
            do size_slot = 1, flux%nsize
              slot = cell + (size_slot - 1) * product(flux%grid_shape)
              raw(size_slot, k, j, i) = values(slot)
            end do
          end do
        end do
      end do
    else
      allocate (raw(1, 1, 1, 1))
      raw = 0.0_dp
    end if
    dims = [int(size(raw, 1), HSIZE_T), int(size(raw, 2), HSIZE_T), &
      int(size(raw, 3), HSIZE_T), int(size(raw, 4), HSIZE_T)]
    call h5screate_simple_f(4, dims, space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f("//trim(name)//")")
    call h5dcreate_f(group_id, trim(name), H5T_NATIVE_DOUBLE, space_id, dataset_id, hdferr)
    call require_ok(hdferr, "h5dcreate_f("//trim(name)//")")
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, raw, dims, hdferr)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
  end subroutine write_flux_flat_dataset

#ifdef DRIFT_ENABLE_MPI_HDF5
  subroutine write_flux_flat_dataset_spatial_mpi(group_id, name, flux, values, global_shape, global_lower, global_spacing)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), allocatable, intent(in) :: values(:)
    integer, intent(in) :: global_shape(3)
    real(dp), intent(in) :: global_lower(3)
    real(dp), intent(in) :: global_spacing(3)
    real(dp), allocatable :: raw(:, :, :, :)
    integer(HID_T) :: space_id
    integer(HID_T) :: mem_space_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: dxpl_id
    integer(HSIZE_T) :: file_dims(4)
    integer(HSIZE_T) :: mem_dims(4)
    integer(HSIZE_T) :: start(4)
    integer(HSIZE_T) :: count(4)
    integer :: hdferr
    integer :: i
    integer :: j
    integer :: k
    integer :: size_slot
    integer :: cell
    integer :: slot
    integer :: local_start(3)

    if (.not. flux%enabled .or. .not. allocated(values)) error stop "spatial MPI flux dataset requires allocated values"
    call spatial_flux_start(flux, global_lower, global_spacing, local_start)
    allocate (raw(flux%nsize, flux%grid_shape(3), flux%grid_shape(2), flux%grid_shape(1)))
    do i = 1, flux%grid_shape(1)
      do j = 1, flux%grid_shape(2)
        do k = 1, flux%grid_shape(3)
          cell = i + (j - 1) * flux%grid_shape(1) + (k - 1) * flux%grid_shape(1) * flux%grid_shape(2)
          do size_slot = 1, flux%nsize
            slot = cell + (size_slot - 1) * product(flux%grid_shape)
            raw(size_slot, k, j, i) = values(slot)
          end do
        end do
      end do
    end do

    file_dims = [int(flux%nsize, HSIZE_T), int(global_shape(3), HSIZE_T), &
      int(global_shape(2), HSIZE_T), int(global_shape(1), HSIZE_T)]
    mem_dims = [int(flux%nsize, HSIZE_T), int(flux%grid_shape(3), HSIZE_T), &
      int(flux%grid_shape(2), HSIZE_T), int(flux%grid_shape(1), HSIZE_T)]
    start = [0_HSIZE_T, int(local_start(3), HSIZE_T), int(local_start(2), HSIZE_T), int(local_start(1), HSIZE_T)]
    count = [int(flux%nsize, HSIZE_T), int(flux%grid_shape(3), HSIZE_T), &
      int(flux%grid_shape(2), HSIZE_T), int(flux%grid_shape(1), HSIZE_T)]

    call create_collective_4d_dataset(group_id, name, H5T_NATIVE_DOUBLE, file_dims, dataset_id)
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(name)//")")
    call h5screate_simple_f(4, mem_dims, mem_space_id, hdferr)
    call require_ok(hdferr, "h5screate_simple_f(mem "//trim(name)//")")
    call select_or_none(space_id, mem_space_id, start, count, hdferr)
    call require_ok(hdferr, "h5sselect_hyperslab_f("//trim(name)//")")
    call collective_xfer(dxpl_id)
    call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, raw, mem_dims, hdferr, &
      file_space_id=space_id, mem_space_id=mem_space_id, xfer_prp=dxpl_id)
    call require_ok(hdferr, "h5dwrite_f("//trim(name)//")")
    call close_dataset_write_ids(dataset_id, space_id, mem_space_id, dxpl_id)
  end subroutine write_flux_flat_dataset_spatial_mpi

  subroutine spatial_flux_start(flux, global_lower, global_spacing, local_start)
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), intent(in) :: global_lower(3)
    real(dp), intent(in) :: global_spacing(3)
    integer, intent(out) :: local_start(3)
    integer :: axis

    do axis = 1, 3
      if (global_spacing(axis) <= 0.0_dp) error stop "invalid spatial MPI output spacing"
      local_start(axis) = nint((flux%lower(axis) - global_lower(axis)) / global_spacing(axis))
      if (local_start(axis) < 0) error stop "spatial MPI output local slab starts before global grid"
    end do
  end subroutine spatial_flux_start
#endif

  integer function trajectory_cell_id(flux, position) result(cell_id)
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), intent(in) :: position(3)
    integer :: ijk(3)
    integer :: axis

    cell_id = -1
    if (.not. flux%enabled) return
    if (any(position < flux%lower) .or. any(position > flux%upper)) return
    do axis = 1, 3
      ijk(axis) = int(floor((position(axis) - flux%lower(axis)) / flux%spacing(axis))) + 1
      ijk(axis) = max(1, min(flux%grid_shape(axis), ijk(axis)))
    end do
    cell_id = ijk(1) + (ijk(2) - 1) * flux%grid_shape(1) + &
      (ijk(3) - 1) * flux%grid_shape(1) * flux%grid_shape(2) - 1
  end function trajectory_cell_id

  character(len=16) function status_name(status) result(name)
    integer, intent(in) :: status

    select case (status)
    case (0)
      name = "active"
    case (1)
      name = "escaped"
    case (2)
      name = "stuck"
    case default
      name = "failed"
    end select
  end function status_name

  real(dp) function safe_divide(total, weight) result(value)
    real(dp), intent(in) :: total
    real(dp), intent(in) :: weight

    if (weight > 0.0_dp) then
      value = total / weight
    else
      value = 0.0_dp
    end if
  end function safe_divide

  subroutine read_real64_1d_dataset(file_id, dataset, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    real(dp), allocatable, intent(out) :: data(:)
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(1)
    integer(HSIZE_T) :: maxdims(1)
    integer :: hdferr
    integer :: rank

    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    call require_ok(hdferr, "h5dopen_f("//trim(dataset)//")")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    if (rank /= 1) error stop "HDF5 dataset rank mismatch for 1D read"
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
    allocate (data(int(dims(1))))
    call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, data, dims, hdferr)
    call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_real64_1d_dataset

  subroutine read_real64_3d_dataset(file_id, dataset, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    real(dp), allocatable, intent(out) :: data(:, :, :)
    real(dp), allocatable :: raw(:, :, :)
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(3)
    integer(HSIZE_T) :: maxdims(3)
    integer :: hdferr
    integer :: rank
    integer :: i
    integer :: j
    integer :: k

    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    call require_ok(hdferr, "h5dopen_f("//trim(dataset)//")")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    if (rank /= 3) error stop "HDF5 dataset rank mismatch for 3D read"
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
    allocate (raw(int(dims(1)), int(dims(2)), int(dims(3))))
    call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, raw, dims, hdferr)
    call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    allocate (data(int(dims(3)), int(dims(2)), int(dims(1))))
    do k = 1, size(data, 3)
      do j = 1, size(data, 2)
        do i = 1, size(data, 1)
          data(i, j, k) = raw(k, j, i)
        end do
      end do
    end do
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_real64_3d_dataset

  subroutine read_real64_2d_dataset(file_id, dataset, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    real(dp), allocatable, intent(out) :: data(:, :)
    real(dp), allocatable :: raw(:, :)
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(2)
    integer(HSIZE_T) :: maxdims(2)
    integer :: hdferr
    integer :: rank
    integer :: i
    integer :: j

    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    call require_ok(hdferr, "h5dopen_f("//trim(dataset)//")")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    if (rank /= 2) error stop "HDF5 dataset rank mismatch for 2D read"
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
    allocate (raw(int(dims(1)), int(dims(2))))
    call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, raw, dims, hdferr)
    call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    allocate (data(int(dims(2)), int(dims(1))))
    do j = 1, size(data, 2)
      do i = 1, size(data, 1)
        data(i, j) = raw(j, i)
      end do
    end do
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_real64_2d_dataset

  subroutine read_int32_1d_dataset(file_id, dataset, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    integer, allocatable, intent(out) :: data(:)
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(1)
    integer(HSIZE_T) :: maxdims(1)
    integer :: hdferr
    integer :: rank

    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    call require_ok(hdferr, "h5dopen_f("//trim(dataset)//")")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    if (rank /= 1) error stop "HDF5 dataset rank mismatch for 1D integer read"
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
    allocate (data(int(dims(1))))
    call h5dread_f(dataset_id, H5T_NATIVE_INTEGER, data, dims, hdferr)
    call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_int32_1d_dataset

  subroutine read_int32_2d_dataset(file_id, dataset, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    integer, allocatable, intent(out) :: data(:, :)
    integer, allocatable :: raw(:, :)
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(2)
    integer(HSIZE_T) :: maxdims(2)
    integer :: hdferr
    integer :: rank
    integer :: i
    integer :: j

    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    call require_ok(hdferr, "h5dopen_f("//trim(dataset)//")")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    if (rank /= 2) error stop "HDF5 dataset rank mismatch for 2D integer read"
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
    allocate (raw(int(dims(1)), int(dims(2))))
    call h5dread_f(dataset_id, H5T_NATIVE_INTEGER, raw, dims, hdferr)
    call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    allocate (data(int(dims(2)), int(dims(1))))
    do j = 1, size(data, 2)
      do i = 1, size(data, 1)
        data(i, j) = raw(j, i)
      end do
    end do
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_int32_2d_dataset

  subroutine read_node_size_dataset(file_id, dataset, data)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    real(dp), allocatable, intent(out) :: data(:, :)
    real(dp), allocatable :: vector(:)

    if (dataset_rank(file_id, dataset) == 1) then
      call read_real64_1d_dataset(file_id, dataset, vector)
      allocate (data(size(vector), 1))
      data(:, 1) = vector
    else
      call read_real64_2d_dataset(file_id, dataset, data)
    end if
  end subroutine read_node_size_dataset

  subroutine read_optional_real64_attribute(object_id, name, default_value, value)
    use HDF5
    integer(HID_T), intent(in) :: object_id
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: default_value(:)
    real(dp), intent(out) :: value(:)
    integer(HID_T) :: attr_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(1)
    integer(HSIZE_T) :: maxdims(1)
    integer :: hdferr
    integer :: rank
    logical :: exists

    if (size(value) /= size(default_value)) error stop "HDF5 attribute default size mismatch"
    value = default_value
    call h5aexists_f(object_id, trim(name), exists, hdferr)
    call require_ok(hdferr, "h5aexists_f("//trim(name)//")")
    if (.not. exists) return

    call h5aopen_f(object_id, trim(name), attr_id, hdferr)
    call require_ok(hdferr, "h5aopen_f("//trim(name)//")")
    call h5aget_space_f(attr_id, space_id, hdferr)
    call require_ok(hdferr, "h5aget_space_f("//trim(name)//")")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(name)//")")
    if (rank /= 1) error stop "HDF5 attribute rank mismatch"
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
    call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(name)//")")
    if (int(dims(1)) /= size(value)) error stop "HDF5 attribute length mismatch"
    call h5aread_f(attr_id, H5T_NATIVE_DOUBLE, value, dims, hdferr)
    call require_ok(hdferr, "h5aread_f("//trim(name)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f(attribute)")
    call h5aclose_f(attr_id, hdferr)
    call require_ok(hdferr, "h5aclose_f")
  end subroutine read_optional_real64_attribute

  integer function dataset_rank(file_id, dataset) result(rank)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer :: hdferr

    rank = -1
    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    if (hdferr /= 0) return
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end function dataset_rank

  logical function link_exists(file_id, link_name) result(exists)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: link_name
    integer :: hdferr

    call h5eset_auto_f(0, hdferr)
    call h5lexists_f(file_id, trim(link_name), exists, hdferr)
    call h5eset_auto_f(1, hdferr)
    if (hdferr /= 0) exists = .false.
  end function link_exists

  real(dp) function read_optional_scalar(file_id, dataset, default_value) result(value)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    real(dp), intent(in) :: default_value

    value = default_value
    if (.not. link_exists(file_id, dataset)) return
    call read_real64_scalar_or_first_dataset(file_id, dataset, value)
  end function read_optional_scalar

  subroutine read_real64_scalar_or_first_dataset(file_id, dataset, value)
    use HDF5
    integer(HID_T), intent(in) :: file_id
    character(len=*), intent(in) :: dataset
    real(dp), intent(out) :: value
    real(dp), allocatable :: values(:)
    integer(HID_T) :: dataset_id
    integer(HID_T) :: space_id
    integer(HSIZE_T) :: dims(1)
    integer(HSIZE_T) :: maxdims(1)
    integer :: hdferr
    integer :: rank

    call h5dopen_f(file_id, trim(dataset), dataset_id, hdferr)
    call require_ok(hdferr, "h5dopen_f("//trim(dataset)//")")
    call h5dget_space_f(dataset_id, space_id, hdferr)
    call require_ok(hdferr, "h5dget_space_f("//trim(dataset)//")")
    call h5sget_simple_extent_ndims_f(space_id, rank, hdferr)
    call require_ok(hdferr, "h5sget_simple_extent_ndims_f("//trim(dataset)//")")
    if (rank == 0) then
      dims = [1_HSIZE_T]
      call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, value, dims, hdferr)
      call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
    else if (rank == 1) then
      call h5sget_simple_extent_dims_f(space_id, dims, maxdims, hdferr)
      call require_nonnegative(hdferr, "h5sget_simple_extent_dims_f("//trim(dataset)//")")
      allocate (values(int(dims(1))))
      call h5dread_f(dataset_id, H5T_NATIVE_DOUBLE, values, dims, hdferr)
      call require_ok(hdferr, "h5dread_f("//trim(dataset)//")")
      if (size(values) > 0) value = values(1)
    else
      error stop "HDF5 dataset rank mismatch for scalar read"
    end if
    call h5sclose_f(space_id, hdferr)
    call require_ok(hdferr, "h5sclose_f")
    call h5dclose_f(dataset_id, hdferr)
    call require_ok(hdferr, "h5dclose_f")
  end subroutine read_real64_scalar_or_first_dataset

  real(dp) function mass_for_radius(dust_density, fallback_mass, radius) result(mass)
    real(dp), intent(in) :: dust_density
    real(dp), intent(in) :: fallback_mass
    real(dp), intent(in) :: radius

    if (dust_density > 0.0_dp) then
      mass = dust_density * (4.0_dp / 3.0_dp) * acos(-1.0_dp) * radius**3
    else
      mass = fallback_mass
    end if
  end function mass_for_radius

  real(dp) function equilibrium_psi_from_currents(psi_grid, electron, ion, radius) result(psi)
    real(dp), intent(in) :: psi_grid(:)
    real(dp), intent(in) :: electron(:)
    real(dp), intent(in) :: ion(:)
    real(dp), intent(in) :: radius
    real(dp) :: current0
    real(dp) :: current1
    real(dp) :: area
    integer :: i
    integer :: best

    area = acos(-1.0_dp) * radius**2
    best = 1
    do i = 1, size(psi_grid)
      if (abs(area * (electron(i) + ion(i))) < abs(area * (electron(best) + ion(best)))) best = i
    end do
    psi = psi_grid(best)
    do i = 1, size(psi_grid) - 1
      current0 = area * (electron(i) + ion(i))
      current1 = area * (electron(i + 1) + ion(i + 1))
      if (current0 == 0.0_dp) then
        psi = psi_grid(i)
        return
      end if
      if (current0 * current1 < 0.0_dp) then
        psi = psi_grid(i) - current0 * (psi_grid(i + 1) - psi_grid(i)) / (current1 - current0)
        return
      end if
    end do
  end function equilibrium_psi_from_currents

  subroutine assign_field_grid(x, y, z, ex, ey, ez, ex_offset, ey_offset, ez_offset, field_grid)
    real(dp), intent(in) :: x(:)
    real(dp), intent(in) :: y(:)
    real(dp), intent(in) :: z(:)
    real(dp), intent(in) :: ex(:, :, :)
    real(dp), intent(in) :: ey(:, :, :)
    real(dp), intent(in) :: ez(:, :, :)
    real(dp), intent(in) :: ex_offset(3)
    real(dp), intent(in) :: ey_offset(3)
    real(dp), intent(in) :: ez_offset(3)
    type(t_FieldGrid), intent(inout) :: field_grid
    integer :: i
    integer :: j
    integer :: k
    integer :: cell

    if (size(ex, 1) /= size(x) .or. size(ex, 2) /= size(y) .or. size(ex, 3) /= size(z)) then
      error stop "field_snapshot Ex shape does not match grid axes"
    end if
    if (any(shape(ey) /= shape(ex)) .or. any(shape(ez) /= shape(ex))) then
      error stop "field_snapshot E component shapes differ"
    end if
    call reset_field_grid(field_grid)
    field_grid%shape = [size(x), size(y), size(z)]
    field_grid%lower = [x(1), y(1), z(1)]
    field_grid%spacing = 1.0_dp
    if (size(x) > 1) field_grid%spacing(1) = x(2) - x(1)
    if (size(y) > 1) field_grid%spacing(2) = y(2) - y(1)
    if (size(z) > 1) field_grid%spacing(3) = z(2) - z(1)
    field_grid%electric_x_offset = ex_offset
    field_grid%electric_y_offset = ey_offset
    field_grid%electric_z_offset = ez_offset
    allocate ( &
      field_grid%electric_x(product(field_grid%shape)), &
      field_grid%electric_y(product(field_grid%shape)), &
      field_grid%electric_z(product(field_grid%shape)) &
    )
    do k = 1, field_grid%shape(3)
      do j = 1, field_grid%shape(2)
        do i = 1, field_grid%shape(1)
          cell = i + (j - 1) * field_grid%shape(1) + (k - 1) * field_grid%shape(1) * field_grid%shape(2)
          field_grid%electric_x(cell) = ex(i, j, k)
          field_grid%electric_y(cell) = ey(i, j, k)
          field_grid%electric_z(cell) = ez(i, j, k)
        end do
      end do
    end do
    field_grid%enabled = .true.
  end subroutine assign_field_grid

  subroutine require_ok(status, context)
    integer, intent(in) :: status
    character(len=*), intent(in) :: context

    if (status /= 0) then
      write (0, "(A,A)") "HDF5 error: ", trim(context)
      error stop "HDF5 operation failed"
    end if
  end subroutine require_ok

  subroutine require_nonnegative(status, context)
    integer, intent(in) :: status
    character(len=*), intent(in) :: context

    if (status < 0) then
      write (0, "(A,A)") "HDF5 error: ", trim(context)
      error stop "HDF5 operation failed"
    end if
  end subroutine require_nonnegative

end module drift_hdf5_io
