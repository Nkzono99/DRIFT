module drift_simulation_accumulators
  use drift_config, only: t_DriftConfig
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_geometry, only: minimum_image_displacement, point_inside_domain, surface_index_for_source, &
    surface_size_index, vector_norm, wrap_periodic_point
  use drift_simulation_types, only: t_FieldGrid, t_FluxAccumulator, t_GenerationAccumulator, t_LaunchTable, t_SurfaceMesh
  implicit none
  private
  public :: initialize_flux_accumulator, initialize_flux_records, initialize_surface_records, &
    append_flux_record, append_surface_record, accumulate_generation, accumulate_surface_impact, &
    accumulate_flux_segment, flux_cell_index, particle_solid_volume, particle_weight_by_status, &
    particle_weighted_means

contains

  subroutine initialize_flux_accumulator(flux, config, nsize, field_grid)
    type(t_FluxAccumulator), intent(inout) :: flux
    type(t_DriftConfig), intent(in) :: config
    integer, intent(in) :: nsize
    type(t_FieldGrid), intent(in), optional :: field_grid
    integer :: ncell

    flux%enabled = .false.
    if (present(field_grid)) then
      if (field_grid%enabled .and. all(field_grid%shape > 0) .and. all(field_grid%spacing > 0.0_dp)) then
        flux%enabled = .true.
        flux%grid_shape = field_grid%shape
        flux%lower = field_grid%lower
        flux%spacing = field_grid%spacing
        flux%upper = flux%lower + flux%spacing * real(flux%grid_shape, dp)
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
      flux%volume_gamma_x(ncell), flux%volume_gamma_y(ncell), flux%volume_gamma_z(ncell) &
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
  end subroutine initialize_flux_accumulator

  subroutine initialize_flux_records(flux, max_records)
    type(t_FluxAccumulator), intent(inout) :: flux
    integer, intent(in) :: max_records
    integer :: nslot

    flux%record_count = 0
    flux%max_records = 0
    if (.not. flux%enabled .or. max_records <= 0) return
    nslot = product(flux%grid_shape) * flux%nsize
    flux%max_records = max_records
    allocate ( &
      flux%record_step(max_records), &
      flux%record_n_d(nslot, max_records), flux%record_rho_q(nslot, max_records), &
      flux%record_solid_volume_fraction(nslot, max_records), &
      flux%record_gamma_x(nslot, max_records), flux%record_gamma_y(nslot, max_records), &
      flux%record_gamma_z(nslot, max_records), &
      flux%record_charge_gamma_x(nslot, max_records), flux%record_charge_gamma_y(nslot, max_records), &
      flux%record_charge_gamma_z(nslot, max_records), &
      flux%record_volume_gamma_x(nslot, max_records), flux%record_volume_gamma_y(nslot, max_records), &
      flux%record_volume_gamma_z(nslot, max_records) &
    )
    flux%record_step = 0
    flux%record_n_d = 0.0_dp
    flux%record_rho_q = 0.0_dp
    flux%record_solid_volume_fraction = 0.0_dp
    flux%record_gamma_x = 0.0_dp
    flux%record_gamma_y = 0.0_dp
    flux%record_gamma_z = 0.0_dp
    flux%record_charge_gamma_x = 0.0_dp
    flux%record_charge_gamma_y = 0.0_dp
    flux%record_charge_gamma_z = 0.0_dp
    flux%record_volume_gamma_x = 0.0_dp
    flux%record_volume_gamma_y = 0.0_dp
    flux%record_volume_gamma_z = 0.0_dp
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
    flux%record_n_d(:, record) = flux%n_d
    flux%record_rho_q(:, record) = flux%rho_q
    flux%record_solid_volume_fraction(:, record) = flux%solid_volume_fraction
    flux%record_gamma_x(:, record) = flux%gamma_x
    flux%record_gamma_y(:, record) = flux%gamma_y
    flux%record_gamma_z(:, record) = flux%gamma_z
    flux%record_charge_gamma_x(:, record) = flux%charge_gamma_x
    flux%record_charge_gamma_y(:, record) = flux%charge_gamma_y
    flux%record_charge_gamma_z(:, record) = flux%charge_gamma_z
    flux%record_volume_gamma_x(:, record) = flux%volume_gamma_x
    flux%record_volume_gamma_y(:, record) = flux%volume_gamma_y
    flux%record_volume_gamma_z(:, record) = flux%volume_gamma_z
  end subroutine append_flux_record

  subroutine initialize_surface_records(surface, max_records)
    type(t_SurfaceMesh), intent(inout) :: surface
    integer, intent(in) :: max_records
    integer :: nface
    integer :: nsize

    surface%record_count = 0
    surface%max_records = 0
    surface%record_nface = 0
    surface%record_nsize = 0
    if (.not. surface%enabled .or. max_records <= 0) return
    nface = max(1, maxval(surface%face_id(1:surface%nfaces)) + 1)
    nsize = max(1, surface%nsize)
    surface%max_records = max_records
    surface%record_nface = nface
    surface%record_nsize = nsize
    allocate ( &
      surface%record_step(max_records), &
      surface%record_generated_count(nface, nsize, max_records), &
      surface%record_generated_charge(nface, nsize, max_records), &
      surface%record_impact_count(nface, nsize, max_records), &
      surface%record_impact_charge(nface, nsize, max_records) &
    )
    surface%record_step = 0
    surface%record_generated_count = 0.0_dp
    surface%record_generated_charge = 0.0_dp
    surface%record_impact_count = 0.0_dp
    surface%record_impact_charge = 0.0_dp
  end subroutine initialize_surface_records

  subroutine append_surface_record(surface, generation, step)
    type(t_SurfaceMesh), intent(inout) :: surface
    type(t_GenerationAccumulator), intent(in) :: generation
    integer, intent(in) :: step
    integer :: record
    integer :: entry
    integer :: face
    integer :: size_slot

    if (.not. allocated(surface%record_step)) return
    if (surface%record_count >= surface%max_records) return
    record = surface%record_count + 1
    surface%record_count = record
    surface%record_step(record) = step

    do entry = 1, generation%count
      face = generation%source_face(entry) + 1
      size_slot = generation%size_bin(entry) + 1
      if (face < 1 .or. face > surface%record_nface) cycle
      if (size_slot < 1 .or. size_slot > surface%record_nsize) cycle
      surface%record_generated_count(face, size_slot, record) = &
        surface%record_generated_count(face, size_slot, record) + generation%generated_count(entry)
      surface%record_generated_charge(face, size_slot, record) = &
        surface%record_generated_charge(face, size_slot, record) + generation%generated_charge(entry)
    end do
    do face = 1, surface%nfaces
      if (surface%face_id(face) + 1 < 1 .or. surface%face_id(face) + 1 > surface%record_nface) cycle
      do size_slot = 1, min(surface%nsize, surface%record_nsize)
        surface%record_impact_count(surface%face_id(face) + 1, size_slot, record) = &
          surface%impact_count(face, size_slot)
        surface%record_impact_charge(surface%face_id(face) + 1, size_slot, record) = &
          surface%impact_charge(face, size_slot)
      end do
    end do
  end subroutine append_surface_record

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

  subroutine accumulate_surface_impact(surface, hit_face, particle, total_impact_weight)
    type(t_SurfaceMesh), intent(inout) :: surface
    integer, intent(in) :: hit_face
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(inout) :: total_impact_weight
    integer :: size_index
    integer :: source_index
    real(dp) :: speed

    size_index = surface_size_index(surface, particle%size_bin)
    source_index = surface_index_for_source(surface, particle%source_face)
    speed = sqrt(dot_product(particle%velocity, particle%velocity))
    !$omp atomic update
    surface%impact_count(hit_face, size_index) = surface%impact_count(hit_face, size_index) + particle%weight
    !$omp atomic update
    surface%impact_charge(hit_face, size_index) = surface%impact_charge(hit_face, size_index) + &
      particle%weight * particle%charge
    !$omp atomic update
    surface%impact_volume(hit_face, size_index) = surface%impact_volume(hit_face, size_index) + &
      particle%weight * particle_solid_volume(particle%radius)
    !$omp atomic update
    surface%impact_speed(hit_face, size_index) = surface%impact_speed(hit_face, size_index) + &
      particle%weight * speed
    if (source_index > 0) then
      !$omp atomic update
      surface%source_to_sink(source_index, hit_face) = surface%source_to_sink(source_index, hit_face) + particle%weight
    end if
    !$omp atomic update
    total_impact_weight = total_impact_weight + particle%weight
  end subroutine accumulate_surface_impact

  subroutine accumulate_flux_segment(flux, old_position, particle, dt, periodic_axes)
    type(t_FluxAccumulator), intent(inout) :: flux
    real(dp), intent(in) :: old_position(3)
    type(t_DustParticle), intent(in) :: particle
    real(dp), intent(in) :: dt
    logical, intent(in) :: periodic_axes(3)
    real(dp) :: midpoint(3)
    real(dp) :: displacement(3)
    real(dp) :: solid_volume
    integer :: cell
    integer :: slot

    if (.not. flux%enabled) return
    midpoint = 0.5_dp * (old_position + particle%position)
    displacement = particle%position - old_position
    call wrap_periodic_point(midpoint, flux%lower, flux%upper, periodic_axes)
    call minimum_image_displacement(displacement, flux%lower, flux%upper, periodic_axes)
    if (.not. point_inside_domain(midpoint, flux%lower, flux%upper)) return
    cell = flux_cell_index(flux, midpoint)
    slot = flux_size_slot(flux, cell, particle%size_bin)
    solid_volume = particle_solid_volume(particle%radius)

    !$omp atomic update
    flux%n_d(slot) = flux%n_d(slot) + particle%weight * dt / flux%cell_volume
    !$omp atomic update
    flux%rho_q(slot) = flux%rho_q(slot) + particle%weight * particle%charge * dt / flux%cell_volume
    !$omp atomic update
    flux%solid_volume_fraction(slot) = flux%solid_volume_fraction(slot) + &
      particle%weight * solid_volume * dt / flux%cell_volume
    !$omp atomic update
    flux%gamma_x(slot) = flux%gamma_x(slot) + particle%weight * displacement(1) / flux%cell_volume
    !$omp atomic update
    flux%gamma_y(slot) = flux%gamma_y(slot) + particle%weight * displacement(2) / flux%cell_volume
    !$omp atomic update
    flux%gamma_z(slot) = flux%gamma_z(slot) + particle%weight * displacement(3) / flux%cell_volume
    !$omp atomic update
    flux%charge_gamma_x(slot) = flux%charge_gamma_x(slot) + &
      particle%weight * particle%charge * displacement(1) / flux%cell_volume
    !$omp atomic update
    flux%charge_gamma_y(slot) = flux%charge_gamma_y(slot) + &
      particle%weight * particle%charge * displacement(2) / flux%cell_volume
    !$omp atomic update
    flux%charge_gamma_z(slot) = flux%charge_gamma_z(slot) + &
      particle%weight * particle%charge * displacement(3) / flux%cell_volume
    !$omp atomic update
    flux%volume_gamma_x(slot) = flux%volume_gamma_x(slot) + &
      particle%weight * solid_volume * displacement(1) / flux%cell_volume
    !$omp atomic update
    flux%volume_gamma_y(slot) = flux%volume_gamma_y(slot) + &
      particle%weight * solid_volume * displacement(2) / flux%cell_volume
    !$omp atomic update
    flux%volume_gamma_z(slot) = flux%volume_gamma_z(slot) + &
      particle%weight * solid_volume * displacement(3) / flux%cell_volume
  end subroutine accumulate_flux_segment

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
