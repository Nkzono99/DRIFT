module drift_hdf5_geometry
  use drift_finbound_collision, only: configure_finbound_geometry, destroy_finbound_geometry, t_FinboundCollisionGeometry
  use drift_hdf5_common, only: link_exists, read_int32_1d_dataset, read_int32_2d_dataset, &
    read_real64_1d_dataset, read_real64_2d_dataset, require_ok
  use drift_kinds, only: dp
  use drift_simulation_types, only: t_SurfaceMesh
  implicit none
  private

  public :: read_finbound_primitives_hdf5
  public :: read_surface_mesh_hdf5

contains

  subroutine reset_surface_mesh(surface)
    type(t_SurfaceMesh), intent(inout) :: surface

    surface%enabled = .false.
    surface%nfaces = 0
    if (allocated(surface%face_id)) deallocate (surface%face_id)
    if (allocated(surface%triangle)) deallocate (surface%triangle)
    if (allocated(surface%face_normal)) deallocate (surface%face_normal)
    if (allocated(surface%surface_charge_density)) deallocate (surface%surface_charge_density)
    if (allocated(surface%illumination_flag)) deallocate (surface%illumination_flag)
    if (allocated(surface%solar_incidence_angle)) deallocate (surface%solar_incidence_angle)
  end subroutine reset_surface_mesh

  subroutine read_surface_mesh_hdf5(path, surface)
    use HDF5
    character(len=*), intent(in) :: path
    type(t_SurfaceMesh), intent(inout) :: surface
    integer(HID_T) :: file_id
    integer :: hdferr
    real(dp), allocatable :: vertices(:, :)
    integer, allocatable :: faces(:, :)
    real(dp), allocatable :: face_normal(:, :)
    real(dp), allocatable :: surface_charge_density(:)
    real(dp), allocatable :: solar_incidence_angle(:)
    integer, allocatable :: illumination_flag(:)
    integer :: face
    integer :: vertex
    integer :: vertex_id

    call reset_surface_mesh(surface)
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
    allocate ( &
      surface%face_id(surface%nfaces), surface%triangle(3, 3, surface%nfaces), &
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

end module drift_hdf5_geometry
