module drift_simulation_output
  use drift_kinds, only: dp
  use drift_particle, only: t_DustParticle
  use drift_simulation_accumulators, only: flux_cell_index, particle_solid_volume
  use drift_simulation_geometry, only: point_inside_domain, surface_index_for_source
  use drift_simulation_types, only: t_FluxAccumulator, t_GenerationAccumulator, t_SurfaceMesh
  implicit none
  private
  public :: write_escape_diagnostics, write_flux_csv, write_generated_csv, write_accumulation_csv, &
    write_surface_accumulation_csv, write_surface_source_sink_csv, write_trajectory_snapshot, &
    ensure_output_directory

contains

  subroutine write_escape_diagnostics(unit, escape_boundary_count, escape_boundary_charge)
    integer, intent(in) :: unit
    real(dp), intent(in) :: escape_boundary_count(6)
    real(dp), intent(in) :: escape_boundary_charge(6)

    write (unit, "(A,6(ES24.16,','))") "escape_boundary_count=x_min,x_max,y_min,y_max,z_min,z_max,", &
      escape_boundary_count
    write (unit, "(A,6(ES24.16,','))") "escape_boundary_charge=x_min,x_max,y_min,y_max,z_min,z_max,", &
      escape_boundary_charge
  end subroutine write_escape_diagnostics

  subroutine write_flux_csv(path, flux)
    character(len=*), intent(in) :: path
    type(t_FluxAccumulator), intent(in) :: flux
    integer :: unit
    integer :: i
    integer :: j
    integer :: k
    integer :: cell
    integer :: size_index
    integer :: slot

    open (newunit=unit, file=path, status="replace", action="write")
    write (unit, "(A)") "i,j,k,size_bin,n_d,rho_q,solid_volume_fraction,Gamma_x,Gamma_y,Gamma_z,Jx,Jy,Jz,Vx,Vy,Vz"
    do k = 1, flux%grid_shape(3)
      do j = 1, flux%grid_shape(2)
        do i = 1, flux%grid_shape(1)
          cell = i + (j - 1) * flux%grid_shape(1) + (k - 1) * flux%grid_shape(1) * flux%grid_shape(2)
          do size_index = 1, flux%nsize
            slot = cell + (size_index - 1) * product(flux%grid_shape)
            write (unit, "(I0,',',I0,',',I0,',',I0,12(',',ES24.16))") &
              i, j, k, size_index - 1, &
              flux%n_d(slot), flux%rho_q(slot), flux%solid_volume_fraction(slot), &
              flux%gamma_x(slot), flux%gamma_y(slot), flux%gamma_z(slot), &
              flux%charge_gamma_x(slot), flux%charge_gamma_y(slot), flux%charge_gamma_z(slot), &
              flux%volume_gamma_x(slot), flux%volume_gamma_y(slot), flux%volume_gamma_z(slot)
          end do
        end do
      end do
    end do
    close (unit)
  end subroutine write_flux_csv

  subroutine write_generated_csv(path, generation, surface)
    character(len=*), intent(in) :: path
    type(t_GenerationAccumulator), intent(in) :: generation
    type(t_SurfaceMesh), intent(in) :: surface
    integer :: unit
    integer :: entry
    real(dp) :: area

    open (newunit=unit, file=path, status="replace", action="write")
    write (unit, "(A)") "source_face,size_bin,generated_count,generated_flux,generated_charge,"// &
      "generated_charge_flux,generated_volume,generated_volume_flux"
    do entry = 1, generation%count
      area = generation_surface_area(surface, generation%source_face(entry))
      write (unit, "(I0,',',I0,6(',',ES24.16))") &
        generation%source_face(entry), generation%size_bin(entry), &
        generation%generated_count(entry), generation%generated_count(entry) / area, &
        generation%generated_charge(entry), generation%generated_charge(entry) / area, &
        generation%generated_volume(entry), generation%generated_volume(entry) / area
    end do
    close (unit)
  end subroutine write_generated_csv

  real(dp) function generation_surface_area(surface, source_face) result(area)
    type(t_SurfaceMesh), intent(in) :: surface
    integer, intent(in) :: source_face
    integer :: face

    area = 1.0_dp
    if (.not. surface%enabled) return
    face = surface_index_for_source(surface, source_face)
    if (face > 0) area = max(surface%face_area(face), tiny(1.0_dp))
  end function generation_surface_area

  subroutine write_accumulation_csv(path, domain_lower, domain_upper, impact_count, impact_charge, impact_volume)
    character(len=*), intent(in) :: path
    real(dp), intent(in) :: domain_lower(3)
    real(dp), intent(in) :: domain_upper(3)
    real(dp), intent(in) :: impact_count(6)
    real(dp), intent(in) :: impact_charge(6)
    real(dp), intent(in) :: impact_volume(6)
    integer :: unit
    integer :: face
    real(dp) :: area

    open (newunit=unit, file=path, status="replace", action="write")
    write (unit, "(A)") "face_id,size_bin,face_name,impact_count,impact_flux,impact_charge,"// &
      "impact_charge_flux,impact_volume,impact_volume_flux,sticking_count,sticking_flux,"// &
      "sticking_charge,sticking_charge_flux,sticking_volume,sticking_volume_flux,"// &
      "mean_impact_velocity,mean_impact_charge"
    do face = 1, 6
      area = boundary_area(domain_lower, domain_upper, face)
      write (unit, "(I0,',',I0,',',A,14(',',ES24.16))") &
        face - 1, 0, boundary_name(face), &
        impact_count(face), impact_count(face) / area, &
        impact_charge(face), impact_charge(face) / area, &
        impact_volume(face), impact_volume(face) / area, &
        impact_count(face), impact_count(face) / area, &
        impact_charge(face), impact_charge(face) / area, &
        impact_volume(face), impact_volume(face) / area, &
        0.0_dp, safe_mean(impact_charge(face), impact_count(face))
    end do
    close (unit)
  end subroutine write_accumulation_csv

  subroutine write_surface_accumulation_csv(path, surface)
    character(len=*), intent(in) :: path
    type(t_SurfaceMesh), intent(in) :: surface
    integer :: unit
    integer :: face
    real(dp) :: area
    character(len=32) :: name
    integer :: size_index
    real(dp) :: mean_speed
    real(dp) :: mean_charge

    open (newunit=unit, file=path, status="replace", action="write")
    write (unit, "(A)") "face_id,size_bin,face_name,impact_count,impact_flux,impact_charge,"// &
      "impact_charge_flux,impact_volume,impact_volume_flux,sticking_count,sticking_flux,"// &
      "sticking_charge,sticking_charge_flux,sticking_volume,sticking_volume_flux,"// &
      "mean_impact_velocity,mean_impact_charge"
    do face = 1, surface%nfaces
      area = max(surface%face_area(face), tiny(1.0_dp))
      write (name, "('surface_',I0)") surface%face_id(face)
      do size_index = 1, surface%nsize
        mean_speed = safe_mean(surface%impact_speed(face, size_index), surface%impact_count(face, size_index))
        mean_charge = safe_mean(surface%impact_charge(face, size_index), surface%impact_count(face, size_index))
        write (unit, "(I0,',',I0,',',A,14(',',ES24.16))") &
          surface%face_id(face), size_index - 1, trim(name), &
          surface%impact_count(face, size_index), surface%impact_count(face, size_index) / area, &
          surface%impact_charge(face, size_index), surface%impact_charge(face, size_index) / area, &
          surface%impact_volume(face, size_index), surface%impact_volume(face, size_index) / area, &
          surface%impact_count(face, size_index), surface%impact_count(face, size_index) / area, &
          surface%impact_charge(face, size_index), surface%impact_charge(face, size_index) / area, &
          surface%impact_volume(face, size_index), surface%impact_volume(face, size_index) / area, &
          mean_speed, mean_charge
      end do
    end do
    close (unit)
  end subroutine write_surface_accumulation_csv

  subroutine write_surface_source_sink_csv(path, surface)
    character(len=*), intent(in) :: path
    type(t_SurfaceMesh), intent(in) :: surface
    integer :: unit
    integer :: source
    integer :: sink

    open (newunit=unit, file=path, status="replace", action="write")
    write (unit, "(A)") "source_face,sink_face,count"
    do source = 1, surface%nfaces
      do sink = 1, surface%nfaces
        write (unit, "(I0,',',I0,',',ES24.16)") &
          surface%face_id(source), surface%face_id(sink), surface%source_to_sink(source, sink)
      end do
    end do
    close (unit)
  end subroutine write_surface_source_sink_csv

  real(dp) function safe_mean(total, weight) result(mean)
    real(dp), intent(in) :: total
    real(dp), intent(in) :: weight

    if (weight > 0.0_dp) then
      mean = total / weight
    else
      mean = 0.0_dp
    end if
  end function safe_mean

  real(dp) function boundary_area(domain_lower, domain_upper, face) result(area)
    real(dp), intent(in) :: domain_lower(3)
    real(dp), intent(in) :: domain_upper(3)
    integer, intent(in) :: face
    real(dp) :: span(3)

    span = max(domain_upper - domain_lower, tiny(1.0_dp))
    select case (face)
    case (1, 2)
      area = span(2) * span(3)
    case (3, 4)
      area = span(1) * span(3)
    case default
      area = span(1) * span(2)
    end select
  end function boundary_area

  character(len=5) function boundary_name(face) result(name)
    integer, intent(in) :: face

    select case (face)
    case (1)
      name = "x_min"
    case (2)
      name = "x_max"
    case (3)
      name = "y_min"
    case (4)
      name = "y_max"
    case (5)
      name = "z_min"
    case default
      name = "z_max"
    end select
  end function boundary_name

  subroutine write_trajectory_snapshot(unit, particles, particle_count, step, time, flux)
    integer, intent(in) :: unit
    type(t_DustParticle), intent(in) :: particles(:)
    integer, intent(in) :: particle_count
    integer, intent(in) :: step
    real(dp), intent(in) :: time
    type(t_FluxAccumulator), intent(in) :: flux
    integer :: iparticle
    integer :: cell_id

    do iparticle = 1, particle_count
      cell_id = trajectory_cell_id(flux, particles(iparticle)%position)
      write (unit, "(I0,',',I0,',',ES24.16,8(',',ES24.16),',',I0,4(',',ES24.16),3(',',I0))") &
        particles(iparticle)%id, step, time, &
        particles(iparticle)%position(1), particles(iparticle)%position(2), particles(iparticle)%position(3), &
        particles(iparticle)%velocity(1), particles(iparticle)%velocity(2), particles(iparticle)%velocity(3), &
        particles(iparticle)%charge, particle_psi(particles(iparticle)), cell_id, &
        particles(iparticle)%weight, particles(iparticle)%radius, particles(iparticle)%mass, &
        particles(iparticle)%source_time, &
        particles(iparticle)%source_face, particles(iparticle)%size_bin, &
        particles(iparticle)%status
    end do
  end subroutine write_trajectory_snapshot

  integer function trajectory_cell_id(flux, position) result(cell_id)
    type(t_FluxAccumulator), intent(in) :: flux
    real(dp), intent(in) :: position(3)

    cell_id = -1
    if (.not. flux%enabled) return
    if (.not. point_inside_domain(position, flux%lower, flux%upper)) return
    cell_id = flux_cell_index(flux, position) - 1
  end function trajectory_cell_id

  real(dp) function particle_psi(particle) result(psi)
    type(t_DustParticle), intent(in) :: particle
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp

    if (particle%radius > 0.0_dp) then
      psi = particle%charge / (4.0_dp * pi * epsilon_0 * particle%radius)
    else
      psi = 0.0_dp
    end if
  end function particle_psi

  subroutine ensure_output_directory(directory)
    character(len=*), intent(in) :: directory
    character(len=512) :: command
    integer :: exitstat

    if (len_trim(directory) == 0) return
    if (is_windows()) then
      command = 'cmd /c if not exist "'//trim(directory)//'" mkdir "'//trim(directory)//'"'
    else
      command = 'mkdir -p "'//trim(directory)//'"'
    end if
    call execute_command_line(trim(command), exitstat=exitstat)
    if (exitstat /= 0) error stop "failed to create output directory"
  end subroutine ensure_output_directory

  logical function is_windows()
    character(len=64) :: os_name

    os_name = ""
    call get_environment_variable("OS", os_name)
    is_windows = index(os_name, "Windows") > 0 .or. index(os_name, "windows") > 0 .or. &
        index(os_name, "WINDOWS") > 0
  end function is_windows
end module drift_simulation_output
