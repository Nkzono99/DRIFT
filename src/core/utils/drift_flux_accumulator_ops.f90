module drift_flux_accumulator_ops
  use drift_kinds, only: dp
  use drift_simulation_types, only: t_FluxAccumulator
  implicit none
  private

  public :: add_flux_storage
  public :: allocate_flux_storage
  public :: copy_flux_slot_values
  public :: copy_flux_storage
  public :: deallocate_flux_storage
  public :: flux_cell_id
  public :: reduce_flux_storage
  public :: zero_flux_storage

  abstract interface
    subroutine flux_array_reducer(primary, secondary)
      import :: dp
      real(dp), allocatable, intent(inout) :: primary(:)
      real(dp), allocatable, intent(in) :: secondary(:)
    end subroutine flux_array_reducer
  end interface

contains

  subroutine allocate_flux_storage(flux, ncell)
    type(t_FluxAccumulator), intent(inout) :: flux
    integer, intent(in) :: ncell

    allocate ( &
      flux%n_d(ncell), flux%rho_q(ncell), flux%solid_volume_fraction(ncell), &
      flux%gamma_x(ncell), flux%gamma_y(ncell), flux%gamma_z(ncell), &
      flux%charge_gamma_x(ncell), flux%charge_gamma_y(ncell), flux%charge_gamma_z(ncell), &
      flux%volume_gamma_x(ncell), flux%volume_gamma_y(ncell), flux%volume_gamma_z(ncell), &
      flux%generated_count(ncell), flux%generated_charge(ncell), flux%generated_volume(ncell), &
      flux%impact_count(ncell), flux%impact_charge(ncell), flux%impact_volume(ncell), flux%impact_speed(ncell) &
    )
    call zero_flux_storage(flux)
  end subroutine allocate_flux_storage

  subroutine zero_flux_storage(flux)
    type(t_FluxAccumulator), intent(inout) :: flux

    if (allocated(flux%n_d)) flux%n_d = 0.0_dp
    if (allocated(flux%rho_q)) flux%rho_q = 0.0_dp
    if (allocated(flux%solid_volume_fraction)) flux%solid_volume_fraction = 0.0_dp
    if (allocated(flux%gamma_x)) flux%gamma_x = 0.0_dp
    if (allocated(flux%gamma_y)) flux%gamma_y = 0.0_dp
    if (allocated(flux%gamma_z)) flux%gamma_z = 0.0_dp
    if (allocated(flux%charge_gamma_x)) flux%charge_gamma_x = 0.0_dp
    if (allocated(flux%charge_gamma_y)) flux%charge_gamma_y = 0.0_dp
    if (allocated(flux%charge_gamma_z)) flux%charge_gamma_z = 0.0_dp
    if (allocated(flux%volume_gamma_x)) flux%volume_gamma_x = 0.0_dp
    if (allocated(flux%volume_gamma_y)) flux%volume_gamma_y = 0.0_dp
    if (allocated(flux%volume_gamma_z)) flux%volume_gamma_z = 0.0_dp
    if (allocated(flux%generated_count)) flux%generated_count = 0.0_dp
    if (allocated(flux%generated_charge)) flux%generated_charge = 0.0_dp
    if (allocated(flux%generated_volume)) flux%generated_volume = 0.0_dp
    if (allocated(flux%impact_count)) flux%impact_count = 0.0_dp
    if (allocated(flux%impact_charge)) flux%impact_charge = 0.0_dp
    if (allocated(flux%impact_volume)) flux%impact_volume = 0.0_dp
    if (allocated(flux%impact_speed)) flux%impact_speed = 0.0_dp
  end subroutine zero_flux_storage

  subroutine deallocate_flux_storage(flux)
    type(t_FluxAccumulator), intent(inout) :: flux

    if (allocated(flux%n_d)) deallocate (flux%n_d)
    if (allocated(flux%rho_q)) deallocate (flux%rho_q)
    if (allocated(flux%solid_volume_fraction)) deallocate (flux%solid_volume_fraction)
    if (allocated(flux%gamma_x)) deallocate (flux%gamma_x)
    if (allocated(flux%gamma_y)) deallocate (flux%gamma_y)
    if (allocated(flux%gamma_z)) deallocate (flux%gamma_z)
    if (allocated(flux%charge_gamma_x)) deallocate (flux%charge_gamma_x)
    if (allocated(flux%charge_gamma_y)) deallocate (flux%charge_gamma_y)
    if (allocated(flux%charge_gamma_z)) deallocate (flux%charge_gamma_z)
    if (allocated(flux%volume_gamma_x)) deallocate (flux%volume_gamma_x)
    if (allocated(flux%volume_gamma_y)) deallocate (flux%volume_gamma_y)
    if (allocated(flux%volume_gamma_z)) deallocate (flux%volume_gamma_z)
    if (allocated(flux%generated_count)) deallocate (flux%generated_count)
    if (allocated(flux%generated_charge)) deallocate (flux%generated_charge)
    if (allocated(flux%generated_volume)) deallocate (flux%generated_volume)
    if (allocated(flux%impact_count)) deallocate (flux%impact_count)
    if (allocated(flux%impact_charge)) deallocate (flux%impact_charge)
    if (allocated(flux%impact_volume)) deallocate (flux%impact_volume)
    if (allocated(flux%impact_speed)) deallocate (flux%impact_speed)
    if (allocated(flux%size_radius)) deallocate (flux%size_radius)
    if (allocated(flux%equilibrium_charge)) deallocate (flux%equilibrium_charge)
    flux%charge_from_equilibrium = .false.
  end subroutine deallocate_flux_storage

  subroutine add_flux_storage(target, source)
    type(t_FluxAccumulator), intent(inout) :: target
    type(t_FluxAccumulator), intent(in) :: source

    call add_flux_array(target%n_d, source%n_d)
    call add_flux_array(target%rho_q, source%rho_q)
    call add_flux_array(target%solid_volume_fraction, source%solid_volume_fraction)
    call add_flux_array(target%gamma_x, source%gamma_x)
    call add_flux_array(target%gamma_y, source%gamma_y)
    call add_flux_array(target%gamma_z, source%gamma_z)
    call add_flux_array(target%charge_gamma_x, source%charge_gamma_x)
    call add_flux_array(target%charge_gamma_y, source%charge_gamma_y)
    call add_flux_array(target%charge_gamma_z, source%charge_gamma_z)
    call add_flux_array(target%volume_gamma_x, source%volume_gamma_x)
    call add_flux_array(target%volume_gamma_y, source%volume_gamma_y)
    call add_flux_array(target%volume_gamma_z, source%volume_gamma_z)
    call add_flux_array(target%generated_count, source%generated_count)
    call add_flux_array(target%generated_charge, source%generated_charge)
    call add_flux_array(target%generated_volume, source%generated_volume)
    call add_flux_array(target%impact_count, source%impact_count)
    call add_flux_array(target%impact_charge, source%impact_charge)
    call add_flux_array(target%impact_volume, source%impact_volume)
    call add_flux_array(target%impact_speed, source%impact_speed)
  end subroutine add_flux_storage

  subroutine copy_flux_storage(source, target)
    type(t_FluxAccumulator), intent(in) :: source
    type(t_FluxAccumulator), intent(inout) :: target

    call copy_flux_array(source%n_d, target%n_d)
    call copy_flux_array(source%rho_q, target%rho_q)
    call copy_flux_array(source%solid_volume_fraction, target%solid_volume_fraction)
    call copy_flux_array(source%gamma_x, target%gamma_x)
    call copy_flux_array(source%gamma_y, target%gamma_y)
    call copy_flux_array(source%gamma_z, target%gamma_z)
    call copy_flux_array(source%charge_gamma_x, target%charge_gamma_x)
    call copy_flux_array(source%charge_gamma_y, target%charge_gamma_y)
    call copy_flux_array(source%charge_gamma_z, target%charge_gamma_z)
    call copy_flux_array(source%volume_gamma_x, target%volume_gamma_x)
    call copy_flux_array(source%volume_gamma_y, target%volume_gamma_y)
    call copy_flux_array(source%volume_gamma_z, target%volume_gamma_z)
    call copy_flux_array(source%generated_count, target%generated_count)
    call copy_flux_array(source%generated_charge, target%generated_charge)
    call copy_flux_array(source%generated_volume, target%generated_volume)
    call copy_flux_array(source%impact_count, target%impact_count)
    call copy_flux_array(source%impact_charge, target%impact_charge)
    call copy_flux_array(source%impact_volume, target%impact_volume)
    call copy_flux_array(source%impact_speed, target%impact_speed)
    call copy_flux_metadata(source, target)
  end subroutine copy_flux_storage

  subroutine reduce_flux_storage(primary, secondary, reduce_array)
    type(t_FluxAccumulator), intent(inout) :: primary
    type(t_FluxAccumulator), intent(in) :: secondary
    procedure(flux_array_reducer) :: reduce_array

    call reduce_array(primary%n_d, secondary%n_d)
    call reduce_array(primary%rho_q, secondary%rho_q)
    call reduce_array(primary%solid_volume_fraction, secondary%solid_volume_fraction)
    call reduce_array(primary%gamma_x, secondary%gamma_x)
    call reduce_array(primary%gamma_y, secondary%gamma_y)
    call reduce_array(primary%gamma_z, secondary%gamma_z)
    call reduce_array(primary%charge_gamma_x, secondary%charge_gamma_x)
    call reduce_array(primary%charge_gamma_y, secondary%charge_gamma_y)
    call reduce_array(primary%charge_gamma_z, secondary%charge_gamma_z)
    call reduce_array(primary%volume_gamma_x, secondary%volume_gamma_x)
    call reduce_array(primary%volume_gamma_y, secondary%volume_gamma_y)
    call reduce_array(primary%volume_gamma_z, secondary%volume_gamma_z)
    call reduce_array(primary%generated_count, secondary%generated_count)
    call reduce_array(primary%generated_charge, secondary%generated_charge)
    call reduce_array(primary%generated_volume, secondary%generated_volume)
    call reduce_array(primary%impact_count, secondary%impact_count)
    call reduce_array(primary%impact_charge, secondary%impact_charge)
    call reduce_array(primary%impact_volume, secondary%impact_volume)
    call reduce_array(primary%impact_speed, secondary%impact_speed)
  end subroutine reduce_flux_storage

  subroutine copy_flux_slot_values(source, source_slot, target, target_slot)
    type(t_FluxAccumulator), intent(in) :: source
    integer, intent(in) :: source_slot
    type(t_FluxAccumulator), intent(inout) :: target
    integer, intent(in) :: target_slot

    call copy_flux_slot_value(source%n_d, source_slot, target%n_d, target_slot)
    call copy_flux_slot_value(source%rho_q, source_slot, target%rho_q, target_slot)
    call copy_flux_slot_value(source%solid_volume_fraction, source_slot, target%solid_volume_fraction, target_slot)
    call copy_flux_slot_value(source%gamma_x, source_slot, target%gamma_x, target_slot)
    call copy_flux_slot_value(source%gamma_y, source_slot, target%gamma_y, target_slot)
    call copy_flux_slot_value(source%gamma_z, source_slot, target%gamma_z, target_slot)
    call copy_flux_slot_value(source%charge_gamma_x, source_slot, target%charge_gamma_x, target_slot)
    call copy_flux_slot_value(source%charge_gamma_y, source_slot, target%charge_gamma_y, target_slot)
    call copy_flux_slot_value(source%charge_gamma_z, source_slot, target%charge_gamma_z, target_slot)
    call copy_flux_slot_value(source%volume_gamma_x, source_slot, target%volume_gamma_x, target_slot)
    call copy_flux_slot_value(source%volume_gamma_y, source_slot, target%volume_gamma_y, target_slot)
    call copy_flux_slot_value(source%volume_gamma_z, source_slot, target%volume_gamma_z, target_slot)
    call copy_flux_slot_value(source%generated_count, source_slot, target%generated_count, target_slot)
    call copy_flux_slot_value(source%generated_charge, source_slot, target%generated_charge, target_slot)
    call copy_flux_slot_value(source%generated_volume, source_slot, target%generated_volume, target_slot)
    call copy_flux_slot_value(source%impact_count, source_slot, target%impact_count, target_slot)
    call copy_flux_slot_value(source%impact_charge, source_slot, target%impact_charge, target_slot)
    call copy_flux_slot_value(source%impact_volume, source_slot, target%impact_volume, target_slot)
    call copy_flux_slot_value(source%impact_speed, source_slot, target%impact_speed, target_slot)
    call copy_flux_slot_value(source%equilibrium_charge, source_slot, target%equilibrium_charge, target_slot)
  end subroutine copy_flux_slot_values

  subroutine copy_flux_metadata(source, target)
    type(t_FluxAccumulator), intent(in) :: source
    type(t_FluxAccumulator), intent(inout) :: target

    target%charge_from_equilibrium = source%charge_from_equilibrium
    if (allocated(target%size_radius)) deallocate (target%size_radius)
    if (allocated(source%size_radius)) then
      allocate (target%size_radius(size(source%size_radius)))
      target%size_radius = source%size_radius
    end if
    if (allocated(target%equilibrium_charge)) deallocate (target%equilibrium_charge)
    if (allocated(source%equilibrium_charge)) then
      allocate (target%equilibrium_charge(size(source%equilibrium_charge)))
      target%equilibrium_charge = source%equilibrium_charge
    end if
  end subroutine copy_flux_metadata

  subroutine add_flux_array(target, source)
    real(dp), allocatable, intent(inout) :: target(:)
    real(dp), allocatable, intent(in) :: source(:)
    integer :: item

    if (allocated(target) .and. allocated(source)) then
      if (size(target) /= size(source)) error stop "flux array shape mismatch"
      !$omp simd
      do item = 1, size(target)
        target(item) = target(item) + source(item)
      end do
    end if
  end subroutine add_flux_array

  subroutine copy_flux_array(source, target)
    real(dp), allocatable, intent(in) :: source(:)
    real(dp), allocatable, intent(inout) :: target(:)
    integer :: item

    if (allocated(target) .and. allocated(source)) then
      if (size(target) /= size(source)) error stop "flux array shape mismatch"
      !$omp simd
      do item = 1, size(target)
        target(item) = source(item)
      end do
    end if
  end subroutine copy_flux_array

  subroutine copy_flux_slot_value(source, source_slot, target, target_slot)
    real(dp), allocatable, intent(in) :: source(:)
    integer, intent(in) :: source_slot
    real(dp), allocatable, intent(inout) :: target(:)
    integer, intent(in) :: target_slot

    if (allocated(target) .and. allocated(source)) target(target_slot) = source(source_slot)
  end subroutine copy_flux_slot_value

  integer function flux_cell_id(flux, position) result(cell_id)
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
  end function flux_cell_id

end module drift_flux_accumulator_ops
