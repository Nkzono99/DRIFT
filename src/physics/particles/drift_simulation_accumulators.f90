module drift_simulation_accumulators
  use drift_config, only: t_DriftConfig
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_geometry, only: minimum_image_displacement, point_inside_domain, vector_norm, &
    wrap_periodic_point
  use drift_simulation_types, only: t_FieldGrid, t_FluxAccumulator, t_GenerationAccumulator, t_LaunchTable
  implicit none
  private
  public :: initialize_flux_accumulator, initialize_flux_records, &
    initialize_flux_accumulator_like, merge_flux_accumulator, destroy_flux_accumulator, &
    append_flux_record, accumulate_generation, &
    accumulate_flux_segment, accumulate_grid_generation_cic, accumulate_grid_impact_cic, &
    flux_cell_index, particle_solid_volume, particle_weight_by_status, &
    particle_weighted_means

contains

  subroutine initialize_flux_accumulator(flux, config, nsize, field_grid)
    type(t_FluxAccumulator), intent(inout) :: flux
    type(t_DriftConfig), intent(in) :: config
    integer, intent(in) :: nsize
    type(t_FieldGrid), intent(in), optional :: field_grid
    integer :: ncell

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
    ncell = product(flux%grid_shape) * flux%nsize
    allocate ( &
      flux%n_d(ncell), flux%rho_q(ncell), flux%solid_volume_fraction(ncell), &
      flux%gamma_x(ncell), flux%gamma_y(ncell), flux%gamma_z(ncell), &
      flux%charge_gamma_x(ncell), flux%charge_gamma_y(ncell), flux%charge_gamma_z(ncell), &
      flux%volume_gamma_x(ncell), flux%volume_gamma_y(ncell), flux%volume_gamma_z(ncell), &
      flux%generated_count(ncell), flux%generated_charge(ncell), flux%generated_volume(ncell), &
      flux%impact_count(ncell), flux%impact_charge(ncell), flux%impact_volume(ncell), flux%impact_speed(ncell) &
    )
    flux%n_d = 0.0_dp
    flux%rho_q = 0.0_dp
    flux%solid_volume_fraction = 0.0_dp
    flux%gamma_x = 0.0_dp
    flux%gamma_y = 0.0_dp
    flux%gamma_z = 0.0_dp
    flux%charge_gamma_x = 0.0_dp
    flux%charge_gamma_y = 0.0_dp
    flux%charge_gamma_z = 0.0_dp
    flux%volume_gamma_x = 0.0_dp
    flux%volume_gamma_y = 0.0_dp
    flux%volume_gamma_z = 0.0_dp
    flux%generated_count = 0.0_dp
    flux%generated_charge = 0.0_dp
    flux%generated_volume = 0.0_dp
    flux%impact_count = 0.0_dp
    flux%impact_charge = 0.0_dp
    flux%impact_volume = 0.0_dp
    flux%impact_speed = 0.0_dp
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
    flux%record_count = 0
    flux%max_records = 0
    if (.not. source%enabled) return

    ncell = product(source%grid_shape) * source%nsize
    allocate ( &
      flux%n_d(ncell), flux%rho_q(ncell), flux%solid_volume_fraction(ncell), &
      flux%gamma_x(ncell), flux%gamma_y(ncell), flux%gamma_z(ncell), &
      flux%charge_gamma_x(ncell), flux%charge_gamma_y(ncell), flux%charge_gamma_z(ncell), &
      flux%volume_gamma_x(ncell), flux%volume_gamma_y(ncell), flux%volume_gamma_z(ncell), &
      flux%generated_count(ncell), flux%generated_charge(ncell), flux%generated_volume(ncell), &
      flux%impact_count(ncell), flux%impact_charge(ncell), flux%impact_volume(ncell), flux%impact_speed(ncell) &
    )
    flux%n_d = 0.0_dp
    flux%rho_q = 0.0_dp
    flux%solid_volume_fraction = 0.0_dp
    flux%gamma_x = 0.0_dp
    flux%gamma_y = 0.0_dp
    flux%gamma_z = 0.0_dp
    flux%charge_gamma_x = 0.0_dp
    flux%charge_gamma_y = 0.0_dp
    flux%charge_gamma_z = 0.0_dp
    flux%volume_gamma_x = 0.0_dp
    flux%volume_gamma_y = 0.0_dp
    flux%volume_gamma_z = 0.0_dp
    flux%generated_count = 0.0_dp
    flux%generated_charge = 0.0_dp
    flux%generated_volume = 0.0_dp
    flux%impact_count = 0.0_dp
    flux%impact_charge = 0.0_dp
    flux%impact_volume = 0.0_dp
    flux%impact_speed = 0.0_dp
  end subroutine initialize_flux_accumulator_like

  subroutine destroy_flux_accumulator(flux)
    type(t_FluxAccumulator), intent(inout) :: flux

    flux%enabled = .false.
    flux%record_count = 0
    flux%max_records = 0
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
    if (allocated(flux%record_step)) deallocate (flux%record_step)
  end subroutine destroy_flux_accumulator

  subroutine merge_flux_accumulator(target, source)
    type(t_FluxAccumulator), intent(inout) :: target
    type(t_FluxAccumulator), intent(in) :: source

    if (.not. target%enabled .or. .not. source%enabled) return
    if (allocated(target%n_d) .and. allocated(source%n_d)) target%n_d = target%n_d + source%n_d
    if (allocated(target%rho_q) .and. allocated(source%rho_q)) target%rho_q = target%rho_q + source%rho_q
    if (allocated(target%solid_volume_fraction) .and. allocated(source%solid_volume_fraction)) &
      target%solid_volume_fraction = target%solid_volume_fraction + source%solid_volume_fraction
    if (allocated(target%gamma_x) .and. allocated(source%gamma_x)) target%gamma_x = target%gamma_x + source%gamma_x
    if (allocated(target%gamma_y) .and. allocated(source%gamma_y)) target%gamma_y = target%gamma_y + source%gamma_y
    if (allocated(target%gamma_z) .and. allocated(source%gamma_z)) target%gamma_z = target%gamma_z + source%gamma_z
    if (allocated(target%charge_gamma_x) .and. allocated(source%charge_gamma_x)) &
      target%charge_gamma_x = target%charge_gamma_x + source%charge_gamma_x
    if (allocated(target%charge_gamma_y) .and. allocated(source%charge_gamma_y)) &
      target%charge_gamma_y = target%charge_gamma_y + source%charge_gamma_y
    if (allocated(target%charge_gamma_z) .and. allocated(source%charge_gamma_z)) &
      target%charge_gamma_z = target%charge_gamma_z + source%charge_gamma_z
    if (allocated(target%volume_gamma_x) .and. allocated(source%volume_gamma_x)) &
      target%volume_gamma_x = target%volume_gamma_x + source%volume_gamma_x
    if (allocated(target%volume_gamma_y) .and. allocated(source%volume_gamma_y)) &
      target%volume_gamma_y = target%volume_gamma_y + source%volume_gamma_y
    if (allocated(target%volume_gamma_z) .and. allocated(source%volume_gamma_z)) &
      target%volume_gamma_z = target%volume_gamma_z + source%volume_gamma_z
    if (allocated(target%generated_count) .and. allocated(source%generated_count)) &
      target%generated_count = target%generated_count + source%generated_count
    if (allocated(target%generated_charge) .and. allocated(source%generated_charge)) &
      target%generated_charge = target%generated_charge + source%generated_charge
    if (allocated(target%generated_volume) .and. allocated(source%generated_volume)) &
      target%generated_volume = target%generated_volume + source%generated_volume
    if (allocated(target%impact_count) .and. allocated(source%impact_count)) &
      target%impact_count = target%impact_count + source%impact_count
    if (allocated(target%impact_charge) .and. allocated(source%impact_charge)) &
      target%impact_charge = target%impact_charge + source%impact_charge
    if (allocated(target%impact_volume) .and. allocated(source%impact_volume)) &
      target%impact_volume = target%impact_volume + source%impact_volume
    if (allocated(target%impact_speed) .and. allocated(source%impact_speed)) &
      target%impact_speed = target%impact_speed + source%impact_speed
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

  subroutine accumulate_generation(generation, particle)
    type(t_GenerationAccumulator), intent(inout) :: generation
    type(t_DustParticle), intent(in) :: particle
    integer :: entry

    entry = generation_entry(generation, particle%source_face, particle%size_bin)
    generation%generated_count(entry) = generation%generated_count(entry) + particle%weight
    generation%generated_charge(entry) = generation%generated_charge(entry) + particle%weight * particle%charge
    generation%generated_volume(entry) = generation%generated_volume(entry) + &
      particle%weight * particle_solid_volume(particle%radius)
  end subroutine accumulate_generation

  subroutine accumulate_grid_generation_cic(flux, particle, use_atomic)
    type(t_FluxAccumulator), intent(inout) :: flux
    type(t_DustParticle), intent(in) :: particle
    logical, intent(in), optional :: use_atomic

    call accumulate_grid_cic( &
      flux, particle%position, particle, flux%generated_count, flux%generated_charge, &
      flux%generated_volume, use_atomic &
    )
  end subroutine accumulate_grid_generation_cic

  integer function generation_entry(generation, source_face, size_bin) result(entry)
    type(t_GenerationAccumulator), intent(inout) :: generation
    integer, intent(in) :: source_face
    integer, intent(in) :: size_bin
    integer :: i

    do i = 1, generation%count
      if (generation%source_face(i) == source_face .and. generation%size_bin(i) == size_bin) then
        entry = i
        return
      end if
    end do

    if (generation%count >= generation%capacity) call grow_generation(generation)
    generation%count = generation%count + 1
    entry = generation%count
    generation%source_face(entry) = source_face
    generation%size_bin(entry) = size_bin
    generation%generated_count(entry) = 0.0_dp
    generation%generated_charge(entry) = 0.0_dp
    generation%generated_volume(entry) = 0.0_dp
  end function generation_entry

  subroutine grow_generation(generation)
    type(t_GenerationAccumulator), intent(inout) :: generation
    type(t_GenerationAccumulator) :: old
    integer :: new_capacity

    old = generation
    new_capacity = max(4, 2 * generation%capacity)
    if (allocated(generation%source_face)) deallocate ( &
      generation%source_face, generation%size_bin, generation%generated_count, &
      generation%generated_charge, generation%generated_volume &
    )
    allocate ( &
      generation%source_face(new_capacity), generation%size_bin(new_capacity), &
      generation%generated_count(new_capacity), generation%generated_charge(new_capacity), &
      generation%generated_volume(new_capacity) &
    )
    generation%source_face = 0
    generation%size_bin = 0
    generation%generated_count = 0.0_dp
    generation%generated_charge = 0.0_dp
    generation%generated_volume = 0.0_dp
    if (old%count > 0) then
      generation%source_face(1:old%count) = old%source_face(1:old%count)
      generation%size_bin(1:old%count) = old%size_bin(1:old%count)
      generation%generated_count(1:old%count) = old%generated_count(1:old%count)
      generation%generated_charge(1:old%count) = old%generated_charge(1:old%count)
      generation%generated_volume(1:old%count) = old%generated_volume(1:old%count)
    end if
    generation%count = old%count
    generation%capacity = new_capacity
  end subroutine grow_generation

  subroutine accumulate_grid_impact_cic(flux, position, particle, total_impact_weight, use_atomic)
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(in) :: position(3)
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(inout) :: total_impact_weight
    logical, intent(in), optional :: use_atomic
    logical :: atomic_updates

    atomic_updates = .true.
    if (present(use_atomic)) atomic_updates = use_atomic
    call accumulate_grid_cic( &
      flux, position, particle, flux%impact_count, flux%impact_charge, flux%impact_volume, atomic_updates &
    )
    call accumulate_grid_speed_cic(flux, position, particle, flux%impact_speed, atomic_updates)
    if (atomic_updates) then
      !$omp atomic update
      total_impact_weight = total_impact_weight + particle%weight
    else
      total_impact_weight = total_impact_weight + particle%weight
    end if
  end subroutine accumulate_grid_impact_cic

  subroutine accumulate_grid_cic(flux, position, particle, count_values, charge_values, volume_values, use_atomic)
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(in) :: position(3)
    type(t_DustParticle), intent(in) :: particle
    real(dp), allocatable, intent(inout) :: count_values(:)
    real(dp), allocatable, intent(inout) :: charge_values(:)
    real(dp), allocatable, intent(inout) :: volume_values(:)
    logical, intent(in), optional :: use_atomic
    integer :: i0(3)
    integer :: i1(3)
    integer :: axis
    integer :: ix
    integer :: iy
    integer :: iz
    integer :: cell
    integer :: slot
    integer :: size_index
    real(dp) :: coord
    real(dp) :: frac(3)
    real(dp) :: wx
    real(dp) :: wy
    real(dp) :: wz
    real(dp) :: weight
    real(dp) :: solid_volume
    logical :: atomic_updates

    atomic_updates = .true.
    if (present(use_atomic)) atomic_updates = use_atomic
    if (.not. flux%enabled) return
    if (.not. allocated(count_values)) return
    if (any(position < flux%lower) .or. any(position > flux%upper)) return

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

    size_index = max(1, min(flux%nsize, particle%size_bin + 1))
    solid_volume = particle_solid_volume(particle%radius)
    do iz = 0, 1
      wz = merge(frac(3), 1.0_dp - frac(3), iz == 1)
      do iy = 0, 1
        wy = merge(frac(2), 1.0_dp - frac(2), iy == 1)
        do ix = 0, 1
          wx = merge(frac(1), 1.0_dp - frac(1), ix == 1)
          weight = wx * wy * wz
          if (weight <= 0.0_dp) cycle
          cell = merge(i1(1), i0(1), ix == 1) + (merge(i1(2), i0(2), iy == 1) - 1) * flux%grid_shape(1) + &
            (merge(i1(3), i0(3), iz == 1) - 1) * flux%grid_shape(1) * flux%grid_shape(2)
          slot = cell + (size_index - 1) * product(flux%grid_shape)
          if (atomic_updates) then
            !$omp atomic update
            count_values(slot) = count_values(slot) + weight * particle%weight
            !$omp atomic update
            charge_values(slot) = charge_values(slot) + weight * particle%weight * particle%charge
            !$omp atomic update
            volume_values(slot) = volume_values(slot) + weight * particle%weight * solid_volume
          else
            count_values(slot) = count_values(slot) + weight * particle%weight
            charge_values(slot) = charge_values(slot) + weight * particle%weight * particle%charge
            volume_values(slot) = volume_values(slot) + weight * particle%weight * solid_volume
          end if
        end do
      end do
    end do
  end subroutine accumulate_grid_cic

  subroutine accumulate_grid_speed_cic(flux, position, particle, speed_values, use_atomic)
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(in) :: position(3)
    type(t_DustParticle), intent(in) :: particle
    real(dp), allocatable, intent(inout) :: speed_values(:)
    logical, intent(in), optional :: use_atomic
    integer :: i0(3)
    integer :: i1(3)
    integer :: axis
    integer :: ix
    integer :: iy
    integer :: iz
    integer :: cell
    integer :: slot
    integer :: size_index
    real(dp) :: coord
    real(dp) :: frac(3)
    real(dp) :: wx
    real(dp) :: wy
    real(dp) :: wz
    real(dp) :: weight
    real(dp) :: speed
    logical :: atomic_updates

    atomic_updates = .true.
    if (present(use_atomic)) atomic_updates = use_atomic
    if (.not. flux%enabled) return
    if (.not. allocated(speed_values)) return
    if (any(position < flux%lower) .or. any(position > flux%upper)) return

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

    size_index = max(1, min(flux%nsize, particle%size_bin + 1))
    speed = sqrt(dot_product(particle%velocity, particle%velocity))
    do iz = 0, 1
      wz = merge(frac(3), 1.0_dp - frac(3), iz == 1)
      do iy = 0, 1
        wy = merge(frac(2), 1.0_dp - frac(2), iy == 1)
        do ix = 0, 1
          wx = merge(frac(1), 1.0_dp - frac(1), ix == 1)
          weight = wx * wy * wz
          if (weight <= 0.0_dp) cycle
          cell = merge(i1(1), i0(1), ix == 1) + (merge(i1(2), i0(2), iy == 1) - 1) * flux%grid_shape(1) + &
            (merge(i1(3), i0(3), iz == 1) - 1) * flux%grid_shape(1) * flux%grid_shape(2)
          slot = cell + (size_index - 1) * product(flux%grid_shape)
          if (atomic_updates) then
            !$omp atomic update
            speed_values(slot) = speed_values(slot) + weight * particle%weight * speed
          else
            speed_values(slot) = speed_values(slot) + weight * particle%weight * speed
          end if
        end do
      end do
    end do
  end subroutine accumulate_grid_speed_cic

  subroutine accumulate_flux_segment(flux, old_position, particle, dt, periodic_axes, use_atomic)
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(in) :: old_position(3)
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(in) :: dt
    logical, intent(in) :: periodic_axes(3)
    logical, intent(in), optional :: use_atomic
    real(dp) :: midpoint(3)
    real(dp) :: displacement(3)
    real(dp) :: segment_displacement(3)
    real(dp) :: segment_dt
    integer :: segment
    integer :: segment_count
    logical :: atomic_updates

    atomic_updates = .true.
    if (present(use_atomic)) atomic_updates = use_atomic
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
      call accumulate_flux_midpoint_cic(flux, midpoint, particle, segment_dt, segment_displacement, atomic_updates)
    end do
  end subroutine accumulate_flux_segment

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

  subroutine accumulate_flux_midpoint_cic(flux, midpoint, particle, dt, displacement, use_atomic)
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(in) :: midpoint(3)
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(in) :: dt
    real(dp), intent(in) :: displacement(3)
    logical, intent(in), optional :: use_atomic
    integer :: i0(3)
    integer :: i1(3)
    integer :: axis
    integer :: ix
    integer :: iy
    integer :: iz
    integer :: cell
    integer :: slot
    integer :: size_index
    real(dp) :: coord
    real(dp) :: frac(3)
    real(dp) :: wx
    real(dp) :: wy
    real(dp) :: wz
    real(dp) :: weight
    real(dp) :: solid_volume
    real(dp) :: weighted_cell_volume
    logical :: atomic_updates

    atomic_updates = .true.
    if (present(use_atomic)) atomic_updates = use_atomic
    do axis = 1, 3
      if (flux%grid_shape(axis) <= 1 .or. flux%spacing(axis) <= 0.0_dp) then
        i0(axis) = 1
        i1(axis) = 1
        frac(axis) = 0.0_dp
      else
        coord = (midpoint(axis) - flux%lower(axis)) / flux%spacing(axis) + 0.5_dp
        coord = max(1.0_dp, min(real(flux%grid_shape(axis), dp), coord))
        i0(axis) = max(1, min(flux%grid_shape(axis), int(floor(coord))))
        i1(axis) = min(flux%grid_shape(axis), i0(axis) + 1)
        frac(axis) = max(0.0_dp, min(1.0_dp, coord - real(i0(axis), dp)))
      end if
    end do

    size_index = max(1, min(flux%nsize, particle%size_bin + 1))
    solid_volume = particle_solid_volume(particle%radius)
    do iz = 0, 1
      wz = merge(frac(3), 1.0_dp - frac(3), iz == 1)
      do iy = 0, 1
        wy = merge(frac(2), 1.0_dp - frac(2), iy == 1)
        do ix = 0, 1
          wx = merge(frac(1), 1.0_dp - frac(1), ix == 1)
          weight = wx * wy * wz
          if (weight <= 0.0_dp) cycle
          weighted_cell_volume = weight / flux%cell_volume
          cell = merge(i1(1), i0(1), ix == 1) + (merge(i1(2), i0(2), iy == 1) - 1) * flux%grid_shape(1) + &
            (merge(i1(3), i0(3), iz == 1) - 1) * flux%grid_shape(1) * flux%grid_shape(2)
          slot = cell + (size_index - 1) * product(flux%grid_shape)
          if (atomic_updates) then
            !$omp atomic update
            flux%n_d(slot) = flux%n_d(slot) + particle%weight * dt * weighted_cell_volume
            !$omp atomic update
            flux%rho_q(slot) = flux%rho_q(slot) + particle%weight * particle%charge * dt * weighted_cell_volume
            !$omp atomic update
            flux%solid_volume_fraction(slot) = flux%solid_volume_fraction(slot) + &
              particle%weight * solid_volume * dt * weighted_cell_volume
            !$omp atomic update
            flux%gamma_x(slot) = flux%gamma_x(slot) + particle%weight * displacement(1) * weighted_cell_volume
            !$omp atomic update
            flux%gamma_y(slot) = flux%gamma_y(slot) + particle%weight * displacement(2) * weighted_cell_volume
            !$omp atomic update
            flux%gamma_z(slot) = flux%gamma_z(slot) + particle%weight * displacement(3) * weighted_cell_volume
            !$omp atomic update
            flux%charge_gamma_x(slot) = flux%charge_gamma_x(slot) + &
              particle%weight * particle%charge * displacement(1) * weighted_cell_volume
            !$omp atomic update
            flux%charge_gamma_y(slot) = flux%charge_gamma_y(slot) + &
              particle%weight * particle%charge * displacement(2) * weighted_cell_volume
            !$omp atomic update
            flux%charge_gamma_z(slot) = flux%charge_gamma_z(slot) + &
              particle%weight * particle%charge * displacement(3) * weighted_cell_volume
            !$omp atomic update
            flux%volume_gamma_x(slot) = flux%volume_gamma_x(slot) + &
              particle%weight * solid_volume * displacement(1) * weighted_cell_volume
            !$omp atomic update
            flux%volume_gamma_y(slot) = flux%volume_gamma_y(slot) + &
              particle%weight * solid_volume * displacement(2) * weighted_cell_volume
            !$omp atomic update
            flux%volume_gamma_z(slot) = flux%volume_gamma_z(slot) + &
              particle%weight * solid_volume * displacement(3) * weighted_cell_volume
          else
            flux%n_d(slot) = flux%n_d(slot) + particle%weight * dt * weighted_cell_volume
            flux%rho_q(slot) = flux%rho_q(slot) + particle%weight * particle%charge * dt * weighted_cell_volume
            flux%solid_volume_fraction(slot) = flux%solid_volume_fraction(slot) + &
              particle%weight * solid_volume * dt * weighted_cell_volume
            flux%gamma_x(slot) = flux%gamma_x(slot) + particle%weight * displacement(1) * weighted_cell_volume
            flux%gamma_y(slot) = flux%gamma_y(slot) + particle%weight * displacement(2) * weighted_cell_volume
            flux%gamma_z(slot) = flux%gamma_z(slot) + particle%weight * displacement(3) * weighted_cell_volume
            flux%charge_gamma_x(slot) = flux%charge_gamma_x(slot) + &
              particle%weight * particle%charge * displacement(1) * weighted_cell_volume
            flux%charge_gamma_y(slot) = flux%charge_gamma_y(slot) + &
              particle%weight * particle%charge * displacement(2) * weighted_cell_volume
            flux%charge_gamma_z(slot) = flux%charge_gamma_z(slot) + &
              particle%weight * particle%charge * displacement(3) * weighted_cell_volume
            flux%volume_gamma_x(slot) = flux%volume_gamma_x(slot) + &
              particle%weight * solid_volume * displacement(1) * weighted_cell_volume
            flux%volume_gamma_y(slot) = flux%volume_gamma_y(slot) + &
              particle%weight * solid_volume * displacement(2) * weighted_cell_volume
            flux%volume_gamma_z(slot) = flux%volume_gamma_z(slot) + &
              particle%weight * solid_volume * displacement(3) * weighted_cell_volume
          end if
        end do
      end do
    end do
  end subroutine accumulate_flux_midpoint_cic

  integer function flux_size_slot(flux, cell, size_bin) result(slot)
    type(t_FluxAccumulator), intent(in) :: flux
    integer, intent(in) :: cell
    integer, intent(in) :: size_bin
    integer :: size_index
    integer :: ncell

    ncell = product(flux%grid_shape)
    size_index = max(1, min(flux%nsize, size_bin + 1))
    slot = cell + (size_index - 1) * ncell
  end function flux_size_slot

  integer function flux_cell_index(flux, position) result(cell)
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), intent(in) :: position(3)
    integer :: ijk(3)
    integer :: axis

    do axis = 1, 3
      ijk(axis) = int(floor((position(axis) - flux%lower(axis)) / flux%spacing(axis))) + 1
      ijk(axis) = max(1, min(flux%grid_shape(axis), ijk(axis)))
    end do
    cell = ijk(1) + (ijk(2) - 1) * flux%grid_shape(1) + &
      (ijk(3) - 1) * flux%grid_shape(1) * flux%grid_shape(2)
  end function flux_cell_index

  real(dp) function particle_solid_volume(radius) result(volume)
    real(dp), intent(in) :: radius
    real(dp), parameter :: pi = acos(-1.0_dp)

    volume = (4.0_dp / 3.0_dp) * pi * radius**3
  end function particle_solid_volume

  real(dp) function particle_weight_by_status(particles, particle_count, status) result(weight)
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    integer, intent(in) :: status
    integer :: iparticle

    weight = 0.0_dp
    do iparticle = 1, particle_count
      if (particles(iparticle)%status == status) weight = weight + particles(iparticle)%weight
    end do
  end function particle_weight_by_status

  subroutine particle_weighted_means( &
    particles, particle_count, mean_time, mean_distance, mean_charge, mean_velocity &
  )
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    real(dp), intent(out) :: mean_time
    real(dp), intent(out) :: mean_distance
    real(dp), intent(out) :: mean_charge
    real(dp), intent(out) :: mean_velocity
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
  end subroutine particle_weighted_means
end module drift_simulation_accumulators
