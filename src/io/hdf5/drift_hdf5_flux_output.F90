module drift_hdf5_flux_output
  use drift_hdf5_common, only: require_ok
  use drift_kinds, only: dp
  use drift_simulation_types, only: t_FluxAccumulator
  implicit none
  private
  public :: initialize_global_flux_metadata
  public :: write_flux_output_groups

contains

  subroutine write_flux_output_groups(parent_id, flux, context, spatial_mpi, global_shape, global_lower, global_spacing)
    use HDF5
    integer(HID_T), intent(in) :: parent_id
    type(t_FluxAccumulator), intent(in) :: flux
    character(len=*), intent(in) :: context
    logical, intent(in), optional :: spatial_mpi
    integer, intent(in), optional :: global_shape(3)
    real(dp), intent(in), optional :: global_lower(3)
    real(dp), intent(in), optional :: global_spacing(3)
    integer(HID_T) :: group_id
    real(dp), allocatable :: raw(:, :, :, :)

    call allocate_flux_raw_buffer(flux, raw)

    call create_child_group(parent_id, "dust_density", context, group_id)
    call write_flux_density_group(group_id, flux, raw, spatial_mpi, global_shape, global_lower, global_spacing)
    call close_child_group(group_id, "dust_density", context)

    call create_child_group(parent_id, "dust_flux", context, group_id)
    call write_dust_flux_group(group_id, flux, raw, spatial_mpi, global_shape, global_lower, global_spacing)
    call close_child_group(group_id, "dust_flux", context)

    call create_child_group(parent_id, "dust_charge_flux", context, group_id)
    call write_dust_charge_flux_group(group_id, flux, raw, spatial_mpi, global_shape, global_lower, global_spacing)
    call close_child_group(group_id, "dust_charge_flux", context)

    call create_child_group(parent_id, "dust_volume_flux", context, group_id)
    call write_dust_volume_flux_group(group_id, flux, raw, spatial_mpi, global_shape, global_lower, global_spacing)
    call close_child_group(group_id, "dust_volume_flux", context)

    call create_child_group(parent_id, "grid_accumulation", context, group_id)
    call write_grid_accumulation_group(group_id, flux, raw, spatial_mpi, global_shape, global_lower, global_spacing)
    call close_child_group(group_id, "grid_accumulation", context)
  end subroutine write_flux_output_groups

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
    global_flux%charge_from_equilibrium = local_flux%charge_from_equilibrium
  end subroutine initialize_global_flux_metadata

  subroutine write_flux_density_group(group_id, flux, raw, spatial_mpi, global_shape, global_lower, global_spacing)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), allocatable, intent(inout) :: raw(:, :, :, :)
    logical, intent(in), optional :: spatial_mpi
    integer, intent(in), optional :: global_shape(3)
    real(dp), intent(in), optional :: global_lower(3)
    real(dp), intent(in), optional :: global_spacing(3)

    call write_flux_component(group_id, "n_d", flux, flux%n_d, raw, spatial_mpi, global_shape, global_lower, global_spacing)
    if (flux%charge_from_equilibrium) then
      call write_flux_component( &
        group_id, "rho_q", flux, flux%n_d, raw, spatial_mpi, global_shape, global_lower, global_spacing, &
        multiplier=flux%equilibrium_charge &
      )
    else
      call write_flux_component(group_id, "rho_q", flux, flux%rho_q, raw, spatial_mpi, global_shape, global_lower, &
        global_spacing)
    end if
    call write_flux_component( &
      group_id, "solid_volume_fraction", flux, flux%solid_volume_fraction, raw, spatial_mpi, global_shape, global_lower, &
      global_spacing &
    )
  end subroutine write_flux_density_group

  subroutine write_dust_flux_group(group_id, flux, raw, spatial_mpi, global_shape, global_lower, global_spacing)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), allocatable, intent(inout) :: raw(:, :, :, :)
    logical, intent(in), optional :: spatial_mpi
    integer, intent(in), optional :: global_shape(3)
    real(dp), intent(in), optional :: global_lower(3)
    real(dp), intent(in), optional :: global_spacing(3)

    call write_flux_component(group_id, "Gamma_x", flux, flux%gamma_x, raw, spatial_mpi, global_shape, global_lower, &
      global_spacing)
    call write_flux_component(group_id, "Gamma_y", flux, flux%gamma_y, raw, spatial_mpi, global_shape, global_lower, &
      global_spacing)
    call write_flux_component(group_id, "Gamma_z", flux, flux%gamma_z, raw, spatial_mpi, global_shape, global_lower, &
      global_spacing)
  end subroutine write_dust_flux_group

  subroutine write_dust_charge_flux_group(group_id, flux, raw, spatial_mpi, global_shape, global_lower, global_spacing)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), allocatable, intent(inout) :: raw(:, :, :, :)
    logical, intent(in), optional :: spatial_mpi
    integer, intent(in), optional :: global_shape(3)
    real(dp), intent(in), optional :: global_lower(3)
    real(dp), intent(in), optional :: global_spacing(3)

    if (flux%charge_from_equilibrium) then
      call write_flux_component(group_id, "Jx", flux, flux%gamma_x, raw, spatial_mpi, global_shape, global_lower, &
        global_spacing, multiplier=flux%equilibrium_charge)
      call write_flux_component(group_id, "Jy", flux, flux%gamma_y, raw, spatial_mpi, global_shape, global_lower, &
        global_spacing, multiplier=flux%equilibrium_charge)
      call write_flux_component(group_id, "Jz", flux, flux%gamma_z, raw, spatial_mpi, global_shape, global_lower, &
        global_spacing, multiplier=flux%equilibrium_charge)
    else
      call write_flux_component(group_id, "Jx", flux, flux%charge_gamma_x, raw, spatial_mpi, global_shape, global_lower, &
        global_spacing)
      call write_flux_component(group_id, "Jy", flux, flux%charge_gamma_y, raw, spatial_mpi, global_shape, global_lower, &
        global_spacing)
      call write_flux_component(group_id, "Jz", flux, flux%charge_gamma_z, raw, spatial_mpi, global_shape, global_lower, &
        global_spacing)
    end if
  end subroutine write_dust_charge_flux_group

  subroutine write_dust_volume_flux_group(group_id, flux, raw, spatial_mpi, global_shape, global_lower, global_spacing)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), allocatable, intent(inout) :: raw(:, :, :, :)
    logical, intent(in), optional :: spatial_mpi
    integer, intent(in), optional :: global_shape(3)
    real(dp), intent(in), optional :: global_lower(3)
    real(dp), intent(in), optional :: global_spacing(3)

    call write_flux_component(group_id, "Vx", flux, flux%volume_gamma_x, raw, spatial_mpi, global_shape, global_lower, &
      global_spacing)
    call write_flux_component(group_id, "Vy", flux, flux%volume_gamma_y, raw, spatial_mpi, global_shape, global_lower, &
      global_spacing)
    call write_flux_component(group_id, "Vz", flux, flux%volume_gamma_z, raw, spatial_mpi, global_shape, global_lower, &
      global_spacing)
  end subroutine write_dust_volume_flux_group

  subroutine write_grid_accumulation_group(group_id, flux, raw, spatial_mpi, global_shape, global_lower, global_spacing)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), allocatable, intent(inout) :: raw(:, :, :, :)
    logical, intent(in), optional :: spatial_mpi
    integer, intent(in), optional :: global_shape(3)
    real(dp), intent(in), optional :: global_lower(3)
    real(dp), intent(in), optional :: global_spacing(3)

    call write_flux_component(group_id, "generated_count", flux, flux%generated_count, raw, spatial_mpi, global_shape, &
      global_lower, global_spacing)
    if (flux%charge_from_equilibrium) then
      call write_flux_component( &
        group_id, "generated_charge", flux, flux%generated_count, raw, spatial_mpi, global_shape, global_lower, &
        global_spacing, multiplier=flux%equilibrium_charge &
      )
    else
      call write_flux_component(group_id, "generated_charge", flux, flux%generated_charge, raw, spatial_mpi, global_shape, &
        global_lower, global_spacing)
    end if
    call write_flux_component(group_id, "generated_volume", flux, flux%generated_volume, raw, spatial_mpi, global_shape, &
      global_lower, global_spacing)
    call write_flux_component(group_id, "impact_count", flux, flux%impact_count, raw, spatial_mpi, global_shape, &
      global_lower, global_spacing)
    if (flux%charge_from_equilibrium) then
      call write_flux_component( &
        group_id, "impact_charge", flux, flux%impact_count, raw, spatial_mpi, global_shape, global_lower, &
        global_spacing, multiplier=flux%equilibrium_charge &
      )
    else
      call write_flux_component(group_id, "impact_charge", flux, flux%impact_charge, raw, spatial_mpi, global_shape, &
        global_lower, global_spacing)
    end if
    call write_flux_component(group_id, "impact_volume", flux, flux%impact_volume, raw, spatial_mpi, global_shape, &
      global_lower, global_spacing)
    call write_flux_component(group_id, "impact_speed_moment", flux, flux%impact_speed, raw, spatial_mpi, global_shape, &
      global_lower, global_spacing)
  end subroutine write_grid_accumulation_group

  subroutine write_flux_component( &
    group_id, name, flux, values, raw, spatial_mpi, global_shape, global_lower, global_spacing, multiplier &
  )
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), allocatable, intent(in) :: values(:)
    real(dp), allocatable, intent(inout) :: raw(:, :, :, :)
    logical, intent(in), optional :: spatial_mpi
    integer, intent(in), optional :: global_shape(3)
    real(dp), intent(in), optional :: global_lower(3)
    real(dp), intent(in), optional :: global_spacing(3)
    real(dp), allocatable, intent(in), optional :: multiplier(:)
    logical :: use_spatial_mpi

    use_spatial_mpi = .false.
    if (present(spatial_mpi)) use_spatial_mpi = spatial_mpi
    if (use_spatial_mpi) then
#ifdef DRIFT_ENABLE_MPI_HDF5
      if (.not. present(global_shape) .or. .not. present(global_lower) .or. .not. present(global_spacing)) then
        error stop "spatial MPI flux dataset requires global grid metadata"
      end if
      call write_flux_flat_dataset_spatial_mpi( &
        group_id, name, flux, values, raw, global_shape, global_lower, global_spacing, multiplier &
      )
#else
      error stop "spatial MPI HDF5 output requested without DRIFT_ENABLE_MPI_HDF5"
#endif
    else
      call write_flux_flat_dataset(group_id, name, flux, values, raw, multiplier)
    end if
  end subroutine write_flux_component

  subroutine write_flux_flat_dataset(group_id, name, flux, values, raw, multiplier)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), allocatable, intent(in) :: values(:)
    real(dp), allocatable, intent(inout) :: raw(:, :, :, :)
    real(dp), allocatable, intent(in), optional :: multiplier(:)
    integer(HID_T) :: space_id
    integer(HID_T) :: dataset_id
    integer(HSIZE_T) :: dims(4)
    integer :: hdferr

    call pack_flux_flat_values(flux, values, raw, multiplier)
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

  subroutine allocate_flux_raw_buffer(flux, raw)
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), allocatable, intent(out) :: raw(:, :, :, :)

    if (flux%enabled) then
      allocate (raw(flux%nsize, flux%grid_shape(3), flux%grid_shape(2), flux%grid_shape(1)))
    else
      allocate (raw(1, 1, 1, 1))
    end if
  end subroutine allocate_flux_raw_buffer

  subroutine pack_flux_flat_values(flux, values, raw, multiplier)
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), allocatable, intent(in) :: values(:)
    real(dp), allocatable, intent(inout) :: raw(:, :, :, :)
    real(dp), allocatable, intent(in), optional :: multiplier(:)
    integer :: i
    integer :: j
    integer :: k
    integer :: size_slot
    integer :: cell
    integer :: ncell
    integer :: slot

    raw = 0.0_dp
    if (.not. flux%enabled .or. .not. allocated(values)) return
    if (present(multiplier)) then
      if (.not. allocated(multiplier)) error stop "derived flux output requires allocated multiplier"
      if (size(multiplier) /= size(values)) error stop "derived flux output multiplier shape mismatch"
    end if
    ncell = product(flux%grid_shape)
    do i = 1, flux%grid_shape(1)
      do j = 1, flux%grid_shape(2)
        do k = 1, flux%grid_shape(3)
          cell = i + (j - 1) * flux%grid_shape(1) + (k - 1) * flux%grid_shape(1) * flux%grid_shape(2)
          do size_slot = 1, flux%nsize
            slot = cell + (size_slot - 1) * ncell
            if (present(multiplier)) then
              raw(size_slot, k, j, i) = values(slot) * multiplier(slot)
            else
              raw(size_slot, k, j, i) = values(slot)
            end if
          end do
        end do
      end do
    end do
  end subroutine pack_flux_flat_values

  subroutine create_child_group(parent_id, name, context, group_id)
    use HDF5
    integer(HID_T), intent(in) :: parent_id
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: context
    integer(HID_T), intent(out) :: group_id
    integer :: hdferr

    call h5gcreate_f(parent_id, trim(name), group_id, hdferr)
    call require_ok(hdferr, "h5gcreate_f("//child_context(context, name)//")")
  end subroutine create_child_group

  subroutine close_child_group(group_id, name, context)
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: context
    integer :: hdferr

    call h5gclose_f(group_id, hdferr)
    call require_ok(hdferr, "h5gclose_f("//child_context(context, name)//")")
  end subroutine close_child_group

  pure function child_context(context, name) result(path)
    character(len=*), intent(in) :: context
    character(len=*), intent(in) :: name
    character(len=:), allocatable :: path

    if (len_trim(context) > 0) then
      path = trim(context)//"/"//trim(name)
    else
      path = "/"//trim(name)
    end if
  end function child_context

#ifdef DRIFT_ENABLE_MPI_HDF5
  subroutine write_flux_flat_dataset_spatial_mpi( &
    group_id, name, flux, values, raw, global_shape, global_lower, global_spacing, multiplier &
  )
    use HDF5
    integer(HID_T), intent(in) :: group_id
    character(len=*), intent(in) :: name
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), allocatable, intent(in) :: values(:)
    real(dp), allocatable, intent(inout) :: raw(:, :, :, :)
    integer, intent(in) :: global_shape(3)
    real(dp), intent(in) :: global_lower(3)
    real(dp), intent(in) :: global_spacing(3)
    real(dp), allocatable, intent(in), optional :: multiplier(:)
    integer(HID_T) :: space_id
    integer(HID_T) :: mem_space_id
    integer(HID_T) :: dataset_id
    integer(HID_T) :: dxpl_id
    integer(HSIZE_T) :: file_dims(4)
    integer(HSIZE_T) :: mem_dims(4)
    integer(HSIZE_T) :: start(4)
    integer(HSIZE_T) :: count(4)
    integer :: hdferr
    integer :: local_start(3)

    if (.not. flux%enabled .or. .not. allocated(values)) error stop "spatial MPI flux dataset requires allocated values"
    call spatial_flux_start(flux, global_lower, global_spacing, local_start)
    call pack_flux_flat_values(flux, values, raw, multiplier)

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
#endif

end module drift_hdf5_flux_output
