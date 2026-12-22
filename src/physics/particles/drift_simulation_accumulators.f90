module drift_simulation_accumulators
  use drift_config, only: t_DriftConfig
  use drift_flux_accumulator_ops, only: add_flux_storage, allocate_flux_storage, deallocate_flux_storage
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_fields, only: charging_values_at
  use drift_simulation_geometry, only: minimum_image_displacement, point_inside_domain, vector_norm, &
    wrap_periodic_point
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator, t_LaunchTable
  implicit none
  private
  public :: initialize_flux_accumulator, initialize_flux_records, &
    initialize_flux_accumulator_like, merge_flux_accumulator, destroy_flux_accumulator, &
    append_flux_record, &
    accumulate_flux_segment, accumulate_flux_segment_values, accumulate_grid_generation_cic, &
    accumulate_grid_impact_cic, accumulate_grid_impact_values, &
    configure_flux_equilibrium_charge, &
    particle_solid_volume, particle_weighted_means

contains

  subroutine initialize_flux_accumulator(flux, config, nsize, field_grid)
    type(t_FluxAccumulator), intent(inout) :: flux
    type(t_DriftConfig), intent(in) :: config
    integer, intent(in) :: nsize
    type(t_FieldGrid), intent(in), optional :: field_grid

    flux%enabled = .false.
    if (present(field_grid) .and. .not. config%flux_grid_shape_configured) then
      if (field_grid%enabled .and. all(field_grid%shape > 0) .and. all(field_grid%spacing > 0.0_dp)) then
        flux%enabled = .true.
        flux%grid_shape = field_grid%shape
        flux%lower = field_grid%lower
        flux%spacing = field_grid%spacing
        flux%upper = flux%lower + flux%spacing * real(flux%grid_shape, dp)
      end if
    end if
    if (.not. flux%enabled) then
      if (config%flux_grid_shape_configured .and. present(field_grid)) then
        if (field_grid%enabled .and. all(field_grid%shape > 0) .and. all(field_grid%spacing > 0.0_dp)) then
          flux%enabled = .true.
          flux%grid_shape = max(1, config%flux_grid_shape)
          flux%lower = field_grid%lower
          flux%upper = field_grid%lower + field_grid%spacing * real(field_grid%shape, dp)
          flux%spacing = (flux%upper - flux%lower) / real(flux%grid_shape, dp)
        end if
      end if
    end if
    if (.not. flux%enabled) then
      flux%enabled = config%domain_configured .and. all(config%domain_upper > config%domain_lower)
      if (.not. flux%enabled) return
      flux%grid_shape = max(1, config%flux_grid_shape)
      flux%lower = config%domain_lower
      flux%upper = config%domain_upper
      flux%spacing = (flux%upper - flux%lower) / real(flux%grid_shape, dp)
    end if
    if (.not. flux%enabled) return

    flux%nsize = max(1, nsize)
    flux%cell_volume = max(product(flux%spacing), tiny(1.0_dp))
  end subroutine initialize_flux_accumulator

  subroutine initialize_flux_accumulator_like(source, flux)
    type(t_FluxAccumulator), intent(in) :: source
    type(t_FluxAccumulator), intent(inout) :: flux
    integer :: ncell

    call destroy_flux_accumulator(flux)
    flux%enabled = source%enabled
    flux%grid_shape = source%grid_shape
    flux%nsize = source%nsize
    flux%lower = source%lower
    flux%upper = source%upper
    flux%spacing = source%spacing
    flux%cell_volume = source%cell_volume
    flux%charge_from_equilibrium = source%charge_from_equilibrium
    if (allocated(source%size_radius)) then
      allocate (flux%size_radius(size(source%size_radius)))
      flux%size_radius = source%size_radius
    end if
    if (allocated(source%equilibrium_charge)) then
      allocate (flux%equilibrium_charge(size(source%equilibrium_charge)))
      flux%equilibrium_charge = source%equilibrium_charge
    end if
    flux%record_count = 0
    flux%max_records = 0
    if (.not. source%enabled) return

    ncell = product(source%grid_shape) * source%nsize
    call allocate_flux_storage(flux, ncell)
  end subroutine initialize_flux_accumulator_like

  subroutine destroy_flux_accumulator(flux)
    type(t_FluxAccumulator), intent(inout) :: flux

    flux%enabled = .false.
    flux%record_count = 0
    flux%max_records = 0
    call deallocate_flux_storage(flux)
    if (allocated(flux%record_step)) deallocate (flux%record_step)
  end subroutine destroy_flux_accumulator

  subroutine merge_flux_accumulator(target, source)
    type(t_FluxAccumulator), intent(inout) :: target
    type(t_FluxAccumulator), intent(in) :: source

    if (.not. target%enabled .or. .not. source%enabled) return
    call add_flux_storage(target, source)
  end subroutine merge_flux_accumulator

  subroutine initialize_flux_records(flux, max_records)
    type(t_FluxAccumulator), intent(inout) :: flux
    integer, intent(in) :: max_records

    flux%record_count = 0
    flux%max_records = 0
    if (.not. flux%enabled .or. max_records <= 0) return
    flux%max_records = max_records
    allocate (flux%record_step(max_records))
    flux%record_step = 0
  end subroutine initialize_flux_records

  subroutine append_flux_record(flux, step)
    type(t_FluxAccumulator), intent(inout) :: flux
    integer, intent(in) :: step
    integer :: record

    if (.not. allocated(flux%record_step)) return
    if (flux%record_count >= flux%max_records) return
    record = flux%record_count + 1
    flux%record_count = record
    flux%record_step(record) = step
  end subroutine append_flux_record

  subroutine configure_flux_equilibrium_charge(flux, size_radius, charging_table)
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(in), optional :: size_radius(:)
    type(t_ChargingTable), intent(in), optional :: charging_table

    if (present(size_radius)) then
      if (allocated(flux%size_radius)) deallocate (flux%size_radius)
      if (size(size_radius) > 0) then
        allocate (flux%size_radius(size(size_radius)))
        flux%size_radius = size_radius
        flux%charge_from_equilibrium = .true.
      else
        flux%charge_from_equilibrium = .false.
      end if
    end if
    if (.not. flux%enabled) return
    if (.not. flux%charge_from_equilibrium) return
    if (.not. allocated(flux%size_radius)) return
    if (present(charging_table)) call precompute_flux_equilibrium_charge(flux, charging_table)
  end subroutine configure_flux_equilibrium_charge

  subroutine precompute_flux_equilibrium_charge(flux, charging_table)
    type(t_FluxAccumulator), intent(inout) :: flux
    type(t_ChargingTable), intent(in) :: charging_table
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp
    integer :: i
    integer :: j
    integer :: k
    integer :: isize
    integer :: cell
    integer :: ncell
    integer :: slot
    integer :: size_bin
    real(dp) :: position(3)
    real(dp) :: psi_eq
    real(dp) :: tau_q
    real(dp) :: radius

    if (.not. flux%enabled) return
    if (.not. charging_table%enabled) return
    if (.not. allocated(flux%size_radius)) return
    ncell = product(flux%grid_shape)
    if (ncell <= 0) return
    if (allocated(flux%equilibrium_charge)) deallocate (flux%equilibrium_charge)
    allocate (flux%equilibrium_charge(ncell * max(1, flux%nsize)))
    flux%equilibrium_charge = 0.0_dp
    do isize = 1, max(1, flux%nsize)
      size_bin = isize - 1
      radius = flux%size_radius(min(isize, size(flux%size_radius)))
      do k = 1, flux%grid_shape(3)
        position(3) = flux%lower(3) + (real(k, dp) - 0.5_dp) * flux%spacing(3)
        do j = 1, flux%grid_shape(2)
          position(2) = flux%lower(2) + (real(j, dp) - 0.5_dp) * flux%spacing(2)
          do i = 1, flux%grid_shape(1)
            position(1) = flux%lower(1) + (real(i, dp) - 0.5_dp) * flux%spacing(1)
            call charging_values_at(charging_table, position, size_bin, psi_eq, tau_q)
            cell = i + (j - 1) * flux%grid_shape(1) + (k - 1) * flux%grid_shape(1) * flux%grid_shape(2)
            slot = cell + (isize - 1) * ncell
            flux%equilibrium_charge(slot) = 4.0_dp * pi * epsilon_0 * radius * psi_eq
          end do
        end do
      end do
    end do
  end subroutine precompute_flux_equilibrium_charge

  subroutine accumulate_grid_generation_cic(flux, particle)
    type(t_FluxAccumulator), intent(inout) :: flux
    type(t_DustParticle), intent(in) :: particle

    call accumulate_grid_cic( &
      flux, particle%position, particle, flux%generated_count, flux%generated_charge, &
      flux%generated_volume &
    )
  end subroutine accumulate_grid_generation_cic

  subroutine accumulate_grid_impact_cic(flux, position, particle, total_impact_weight)
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(in) :: position(3)
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(inout) :: total_impact_weight
    call accumulate_grid_impact_values( &
      flux, position, particle%velocity, particle%radius, particle%charge, particle%weight, particle%size_bin, &
      total_impact_weight &
    )
  end subroutine accumulate_grid_impact_cic

  subroutine accumulate_grid_impact_values( &
    flux, position, velocity, radius, charge, weight, size_bin, total_impact_weight &
  )
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(in) :: position(3)
    real(dp), intent(in) :: velocity(3)
    real(dp), intent(in) :: radius
    real(dp), intent(in) :: charge
    real(dp), intent(in) :: weight
    integer, intent(in) :: size_bin
    real(dp), intent(inout) :: total_impact_weight
    integer :: item
    integer :: stencil_count
    integer :: slots(8)
    real(dp) :: weights(8)
    real(dp) :: solid_volume
    real(dp) :: speed

    ! An impact terminates the particle even outside the diagnostic grid.
    total_impact_weight = total_impact_weight + weight
    if (.not. flux%enabled) return
    if (.not. allocated(flux%impact_count)) return
    call build_cic_stencil(flux, position, size_bin, slots, weights, stencil_count)
    if (stencil_count <= 0) return
    solid_volume = particle_solid_volume(radius)
    speed = sqrt(dot_product(velocity, velocity))
    !$omp simd
    do item = 1, stencil_count
      flux%impact_count(slots(item)) = flux%impact_count(slots(item)) + weights(item) * weight
      if (.not. flux%charge_from_equilibrium) then
        flux%impact_charge(slots(item)) = flux%impact_charge(slots(item)) + weights(item) * weight * charge
      end if
      flux%impact_volume(slots(item)) = flux%impact_volume(slots(item)) + weights(item) * weight * solid_volume
      flux%impact_speed(slots(item)) = flux%impact_speed(slots(item)) + weights(item) * weight * speed
    end do
  end subroutine accumulate_grid_impact_values

  subroutine accumulate_grid_cic(flux, position, particle, count_values, charge_values, volume_values)
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(in) :: position(3)
    type(t_DustParticle), intent(in) :: particle
    real(dp), allocatable, intent(inout) :: count_values(:)
    real(dp), allocatable, intent(inout) :: charge_values(:)
    real(dp), allocatable, intent(inout) :: volume_values(:)
    integer :: item
    integer :: stencil_count
    integer :: slots(8)
    real(dp) :: weights(8)
    real(dp) :: solid_volume

    if (.not. flux%enabled) return
    if (.not. allocated(count_values)) return
    call build_cic_stencil(flux, position, particle%size_bin, slots, weights, stencil_count)
    if (stencil_count <= 0) return
    solid_volume = particle_solid_volume(particle%radius)
    !$omp simd
    do item = 1, stencil_count
      count_values(slots(item)) = count_values(slots(item)) + weights(item) * particle%weight
      if (.not. flux%charge_from_equilibrium) then
        charge_values(slots(item)) = charge_values(slots(item)) + weights(item) * particle%weight * particle%charge
      end if
      volume_values(slots(item)) = volume_values(slots(item)) + weights(item) * particle%weight * solid_volume
    end do
  end subroutine accumulate_grid_cic

  subroutine accumulate_flux_segment(flux, old_position, particle, dt, periodic_axes)
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(in) :: old_position(3)
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(in) :: dt
    logical, intent(in) :: periodic_axes(3)
    real(dp) :: midpoint(3)
    real(dp) :: displacement(3)
    real(dp) :: segment_displacement(3)
    real(dp) :: segment_dt
    integer :: segment
    integer :: segment_count

    if (.not. flux%enabled) return
    displacement = particle%position - old_position
    call minimum_image_displacement(displacement, flux%lower, flux%upper, periodic_axes)
    segment_count = flux_segment_count(flux, displacement)
    segment_dt = dt / real(segment_count, dp)
    segment_displacement = displacement / real(segment_count, dp)

    do segment = 1, segment_count
      midpoint = old_position + (real(segment, dp) - 0.5_dp) * segment_displacement
      call wrap_periodic_point(midpoint, flux%lower, flux%upper, periodic_axes)
      if (.not. point_inside_domain(midpoint, flux%lower, flux%upper)) cycle
      call accumulate_flux_midpoint_cic(flux, midpoint, particle, segment_dt, segment_displacement)
    end do
  end subroutine accumulate_flux_segment

  subroutine accumulate_flux_segment_values( &
    flux, old_position, position, radius, charge, weight, size_bin, dt, periodic_axes &
  )
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(in) :: old_position(3)
    real(dp), intent(in) :: position(3)
    real(dp), intent(in) :: radius
    real(dp), intent(in) :: charge
    real(dp), intent(in) :: weight
    integer, intent(in) :: size_bin
    real(dp), intent(in) :: dt
    logical, intent(in) :: periodic_axes(3)
    real(dp) :: midpoint(3)
    real(dp) :: displacement(3)
    real(dp) :: segment_displacement(3)
    real(dp) :: segment_dt
    integer :: segment
    integer :: segment_count

    if (.not. flux%enabled) return
    displacement = position - old_position
    call minimum_image_displacement(displacement, flux%lower, flux%upper, periodic_axes)
    segment_count = flux_segment_count(flux, displacement)
    segment_dt = dt / real(segment_count, dp)
    segment_displacement = displacement / real(segment_count, dp)

    do segment = 1, segment_count
      midpoint = old_position + (real(segment, dp) - 0.5_dp) * segment_displacement
      call wrap_periodic_point(midpoint, flux%lower, flux%upper, periodic_axes)
      if (.not. point_inside_domain(midpoint, flux%lower, flux%upper)) cycle
      call accumulate_flux_midpoint_values( &
        flux, midpoint, radius, charge, weight, size_bin, segment_dt, segment_displacement &
      )
    end do
  end subroutine accumulate_flux_segment_values

  integer function flux_segment_count(flux, displacement) result(count)
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), intent(in) :: displacement(3)
    integer :: axis

    count = 1
    do axis = 1, 3
      if (flux%spacing(axis) > 0.0_dp) then
        count = max(count, ceiling(abs(displacement(axis)) / flux%spacing(axis)))
      end if
    end do
  end function flux_segment_count

  subroutine accumulate_flux_midpoint_cic(flux, midpoint, particle, dt, displacement)
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(in) :: midpoint(3)
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(in) :: dt
    real(dp), intent(in) :: displacement(3)
    integer :: item
    integer :: stencil_count
    integer :: slots(8)
    real(dp) :: weights(8)
    real(dp) :: solid_volume
    real(dp) :: weighted_cell_volume
    real(dp) :: weighted_count
    real(dp) :: weighted_charge
    real(dp) :: weighted_volume

    call build_cic_stencil(flux, midpoint, particle%size_bin, slots, weights, stencil_count)
    if (stencil_count <= 0) return
    solid_volume = particle_solid_volume(particle%radius)
    if (flux%charge_from_equilibrium) then
      !$omp simd
      do item = 1, stencil_count
        weighted_cell_volume = weights(item) / flux%cell_volume
        weighted_count = particle%weight * weighted_cell_volume
        weighted_volume = weighted_count * solid_volume
        flux%n_d(slots(item)) = flux%n_d(slots(item)) + weighted_count * dt
        flux%solid_volume_fraction(slots(item)) = flux%solid_volume_fraction(slots(item)) + weighted_volume * dt
        flux%gamma_x(slots(item)) = flux%gamma_x(slots(item)) + weighted_count * displacement(1)
        flux%gamma_y(slots(item)) = flux%gamma_y(slots(item)) + weighted_count * displacement(2)
        flux%gamma_z(slots(item)) = flux%gamma_z(slots(item)) + weighted_count * displacement(3)
        flux%volume_gamma_x(slots(item)) = flux%volume_gamma_x(slots(item)) + weighted_volume * displacement(1)
        flux%volume_gamma_y(slots(item)) = flux%volume_gamma_y(slots(item)) + weighted_volume * displacement(2)
        flux%volume_gamma_z(slots(item)) = flux%volume_gamma_z(slots(item)) + weighted_volume * displacement(3)
      end do
    else
      !$omp simd
      do item = 1, stencil_count
        weighted_cell_volume = weights(item) / flux%cell_volume
        weighted_count = particle%weight * weighted_cell_volume
        weighted_volume = weighted_count * solid_volume
        weighted_charge = weighted_count * particle%charge
        flux%n_d(slots(item)) = flux%n_d(slots(item)) + weighted_count * dt
        flux%rho_q(slots(item)) = flux%rho_q(slots(item)) + weighted_charge * dt
        flux%solid_volume_fraction(slots(item)) = flux%solid_volume_fraction(slots(item)) + weighted_volume * dt
        flux%gamma_x(slots(item)) = flux%gamma_x(slots(item)) + weighted_count * displacement(1)
        flux%gamma_y(slots(item)) = flux%gamma_y(slots(item)) + weighted_count * displacement(2)
        flux%gamma_z(slots(item)) = flux%gamma_z(slots(item)) + weighted_count * displacement(3)
        flux%charge_gamma_x(slots(item)) = flux%charge_gamma_x(slots(item)) + weighted_charge * displacement(1)
        flux%charge_gamma_y(slots(item)) = flux%charge_gamma_y(slots(item)) + weighted_charge * displacement(2)
        flux%charge_gamma_z(slots(item)) = flux%charge_gamma_z(slots(item)) + weighted_charge * displacement(3)
        flux%volume_gamma_x(slots(item)) = flux%volume_gamma_x(slots(item)) + weighted_volume * displacement(1)
        flux%volume_gamma_y(slots(item)) = flux%volume_gamma_y(slots(item)) + weighted_volume * displacement(2)
        flux%volume_gamma_z(slots(item)) = flux%volume_gamma_z(slots(item)) + weighted_volume * displacement(3)
      end do
    end if
  end subroutine accumulate_flux_midpoint_cic

  subroutine accumulate_flux_midpoint_values(flux, midpoint, radius, charge, weight, size_bin, dt, displacement)
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(in) :: midpoint(3)
    real(dp), intent(in) :: radius
    real(dp), intent(in) :: charge
    real(dp), intent(in) :: weight
    integer, intent(in) :: size_bin
    real(dp), intent(in) :: dt
    real(dp), intent(in) :: displacement(3)
    integer :: item
    integer :: stencil_count
    integer :: slots(8)
    real(dp) :: weights(8)
    real(dp) :: solid_volume
    real(dp) :: weighted_cell_volume
    real(dp) :: weighted_count
    real(dp) :: weighted_charge
    real(dp) :: weighted_volume

    call build_cic_stencil(flux, midpoint, size_bin, slots, weights, stencil_count)
    if (stencil_count <= 0) return
    solid_volume = particle_solid_volume(radius)
    if (flux%charge_from_equilibrium) then
      !$omp simd
      do item = 1, stencil_count
        weighted_cell_volume = weights(item) / flux%cell_volume
        weighted_count = weight * weighted_cell_volume
        weighted_volume = weighted_count * solid_volume
        flux%n_d(slots(item)) = flux%n_d(slots(item)) + weighted_count * dt
        flux%solid_volume_fraction(slots(item)) = flux%solid_volume_fraction(slots(item)) + weighted_volume * dt
        flux%gamma_x(slots(item)) = flux%gamma_x(slots(item)) + weighted_count * displacement(1)
        flux%gamma_y(slots(item)) = flux%gamma_y(slots(item)) + weighted_count * displacement(2)
        flux%gamma_z(slots(item)) = flux%gamma_z(slots(item)) + weighted_count * displacement(3)
        flux%volume_gamma_x(slots(item)) = flux%volume_gamma_x(slots(item)) + weighted_volume * displacement(1)
        flux%volume_gamma_y(slots(item)) = flux%volume_gamma_y(slots(item)) + weighted_volume * displacement(2)
        flux%volume_gamma_z(slots(item)) = flux%volume_gamma_z(slots(item)) + weighted_volume * displacement(3)
      end do
    else
      !$omp simd
      do item = 1, stencil_count
        weighted_cell_volume = weights(item) / flux%cell_volume
        weighted_count = weight * weighted_cell_volume
        weighted_volume = weighted_count * solid_volume
        weighted_charge = weighted_count * charge
        flux%n_d(slots(item)) = flux%n_d(slots(item)) + weighted_count * dt
        flux%rho_q(slots(item)) = flux%rho_q(slots(item)) + weighted_charge * dt
        flux%solid_volume_fraction(slots(item)) = flux%solid_volume_fraction(slots(item)) + weighted_volume * dt
        flux%gamma_x(slots(item)) = flux%gamma_x(slots(item)) + weighted_count * displacement(1)
        flux%gamma_y(slots(item)) = flux%gamma_y(slots(item)) + weighted_count * displacement(2)
        flux%gamma_z(slots(item)) = flux%gamma_z(slots(item)) + weighted_count * displacement(3)
        flux%charge_gamma_x(slots(item)) = flux%charge_gamma_x(slots(item)) + weighted_charge * displacement(1)
        flux%charge_gamma_y(slots(item)) = flux%charge_gamma_y(slots(item)) + weighted_charge * displacement(2)
        flux%charge_gamma_z(slots(item)) = flux%charge_gamma_z(slots(item)) + weighted_charge * displacement(3)
        flux%volume_gamma_x(slots(item)) = flux%volume_gamma_x(slots(item)) + weighted_volume * displacement(1)
        flux%volume_gamma_y(slots(item)) = flux%volume_gamma_y(slots(item)) + weighted_volume * displacement(2)
        flux%volume_gamma_z(slots(item)) = flux%volume_gamma_z(slots(item)) + weighted_volume * displacement(3)
      end do
    end if
  end subroutine accumulate_flux_midpoint_values

  subroutine build_cic_stencil(flux, position, size_bin, slots, weights, stencil_count)
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), intent(in) :: position(3)
    integer, intent(in) :: size_bin
    integer, intent(out) :: slots(8)
    real(dp), intent(out) :: weights(8)
    integer, intent(out) :: stencil_count
    integer :: i0(3)
    integer :: i1(3)
    integer :: axis
    integer :: cell
    integer :: ncell
    integer :: size_index
    integer :: size_offset
    integer :: x_stride
    integer :: y_stride
    real(dp) :: coord
    real(dp) :: frac(3)
    real(dp) :: xz0
    real(dp) :: xz1
    real(dp) :: yz0
    real(dp) :: yz1
    real(dp) :: xyz0
    real(dp) :: xyz1
    real(dp) :: xy
    real(dp) :: z0
    real(dp) :: w000
    real(dp) :: w100
    real(dp) :: w010
    real(dp) :: w110
    real(dp) :: w001
    real(dp) :: w101
    real(dp) :: w011
    real(dp) :: w111
    real(dp) :: boundary_tolerance(3)

    slots = 0
    weights = 0.0_dp
    stencil_count = 0
    if (.not. flux%enabled) return
    if (any(position < flux%lower) .or. any(position > flux%upper)) then
      ! Interpolating a boundary hit and converting back to SI can place it
      ! a few ulps outside. The CIC coordinate below clamps it to the edge.
      boundary_tolerance = 8.0_dp * epsilon(1.0_dp) * max(abs(flux%lower), abs(flux%upper), flux%spacing)
      if (any(position < flux%lower - boundary_tolerance) .or. any(position > flux%upper + boundary_tolerance)) return
    end if

    do axis = 1, 3
      if (flux%grid_shape(axis) <= 1 .or. flux%spacing(axis) <= 0.0_dp) then
        i0(axis) = 1
        i1(axis) = 1
        frac(axis) = 0.0_dp
      else
        coord = (position(axis) - flux%lower(axis)) / flux%spacing(axis) + 0.5_dp
        coord = max(1.0_dp, min(real(flux%grid_shape(axis), dp), coord))
        i0(axis) = max(1, min(flux%grid_shape(axis), int(floor(coord))))
        i1(axis) = min(flux%grid_shape(axis), i0(axis) + 1)
        frac(axis) = max(0.0_dp, min(1.0_dp, coord - real(i0(axis), dp)))
      end if
    end do

    ncell = product(flux%grid_shape)
    size_index = max(1, min(flux%nsize, size_bin + 1))
    size_offset = (size_index - 1) * ncell
    x_stride = flux%grid_shape(1)
    y_stride = flux%grid_shape(1) * flux%grid_shape(2)

    xy = frac(1) * frac(2)
    z0 = 1.0_dp - frac(3)
    xz0 = frac(1) * z0
    yz0 = frac(2) * z0
    xyz0 = xy * z0
    w110 = xyz0
    w100 = xz0 - w110
    w010 = yz0 - w110
    w000 = z0 - xz0 - w010

    xz1 = frac(1) * frac(3)
    yz1 = frac(2) * frac(3)
    xyz1 = xy * frac(3)
    w111 = xyz1
    w101 = xz1 - w111
    w011 = yz1 - w111
    w001 = frac(3) - xz1 - w011

    cell = i0(1) + (i0(2) - 1) * x_stride + (i0(3) - 1) * y_stride + size_offset
    if (w000 > 0.0_dp) then
      stencil_count = stencil_count + 1
      slots(stencil_count) = cell
      weights(stencil_count) = w000
    end if
    if (w100 > 0.0_dp) then
      stencil_count = stencil_count + 1
      slots(stencil_count) = i1(1) + (i0(2) - 1) * x_stride + (i0(3) - 1) * y_stride + size_offset
      weights(stencil_count) = w100
    end if
    if (w110 > 0.0_dp) then
      stencil_count = stencil_count + 1
      slots(stencil_count) = i1(1) + (i1(2) - 1) * x_stride + (i0(3) - 1) * y_stride + size_offset
      weights(stencil_count) = w110
    end if
    if (w010 > 0.0_dp) then
      stencil_count = stencil_count + 1
      slots(stencil_count) = i0(1) + (i1(2) - 1) * x_stride + (i0(3) - 1) * y_stride + size_offset
      weights(stencil_count) = w010
    end if
    if (w001 > 0.0_dp) then
      stencil_count = stencil_count + 1
      slots(stencil_count) = i0(1) + (i0(2) - 1) * x_stride + (i1(3) - 1) * y_stride + size_offset
      weights(stencil_count) = w001
    end if
    if (w101 > 0.0_dp) then
      stencil_count = stencil_count + 1
      slots(stencil_count) = i1(1) + (i0(2) - 1) * x_stride + (i1(3) - 1) * y_stride + size_offset
      weights(stencil_count) = w101
    end if
    if (w111 > 0.0_dp) then
      stencil_count = stencil_count + 1
      slots(stencil_count) = i1(1) + (i1(2) - 1) * x_stride + (i1(3) - 1) * y_stride + size_offset
      weights(stencil_count) = w111
    end if
    if (w011 > 0.0_dp) then
      stencil_count = stencil_count + 1
      slots(stencil_count) = i0(1) + (i1(2) - 1) * x_stride + (i1(3) - 1) * y_stride + size_offset
      weights(stencil_count) = w011
    end if
  end subroutine build_cic_stencil

  real(dp) function particle_solid_volume(radius) result(volume)
    real(dp), intent(in) :: radius
    real(dp), parameter :: pi = acos(-1.0_dp)

    volume = (4.0_dp / 3.0_dp) * pi * radius**3
  end function particle_solid_volume

  subroutine particle_weighted_means( &
    particles, particle_count, mean_time, mean_distance, mean_charge, mean_velocity, total_particle_weight &
  )
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    real(dp), intent(out) :: mean_time
    real(dp), intent(out) :: mean_distance
    real(dp), intent(out) :: mean_charge
    real(dp), intent(out) :: mean_velocity
    real(dp), intent(out), optional :: total_particle_weight
    integer :: iparticle
    real(dp) :: total_weight
    real(dp) :: weight

    total_weight = 0.0_dp
    mean_time = 0.0_dp
    mean_distance = 0.0_dp
    mean_charge = 0.0_dp
    mean_velocity = 0.0_dp
    do iparticle = 1, particle_count
      weight = particles(iparticle)%weight
      total_weight = total_weight + weight
      mean_time = mean_time + weight * particles(iparticle)%flight_time
      mean_distance = mean_distance + weight * particles(iparticle)%flight_distance
      mean_charge = mean_charge + weight * particles(iparticle)%charge
      mean_velocity = mean_velocity + weight * vector_norm(particles(iparticle)%velocity)
    end do
    if (total_weight > 0.0_dp) then
      mean_time = mean_time / total_weight
      mean_distance = mean_distance / total_weight
      mean_charge = mean_charge / total_weight
      mean_velocity = mean_velocity / total_weight
    end if
    if (present(total_particle_weight)) total_particle_weight = total_weight
  end subroutine particle_weighted_means
end module drift_simulation_accumulators
