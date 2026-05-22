module drift_ohhelp_particle_advance
  use drift_field, only: t_UniformField
  use drift_finbound_collision, only: t_FinboundCollisionGeometry
  use drift_kinds, only: dp
  use drift_ohhelp, only: oh_particle
  use drift_ohhelp_particle_codec, only: dust_particle_to_ohhelp, restore_dust_particle_payload_from_ohhelp
  use drift_particle, only: t_DustParticle
  use drift_simulation_particles, only: advance_particle_state, t_ParticleAdvanceOptions
  use drift_simulation_types, only: t_ChargingTable, t_FieldGrid, t_FluxAccumulator, t_SurfaceMesh
  implicit none
  private

  public :: advance_ohhelp_particle_state

contains

  subroutine advance_ohhelp_particle_state( &
    packed_particle, inactive_particle, active_after_advance, ownership_field_grid, nodes, dt, field, options, &
    field_grid, charging_table, charging_mode, surface_mesh, finbound_geometry, escape_boundary_count, &
    escape_boundary_charge, total_escape_weight, impact_boundary_count, impact_boundary_charge, impact_boundary_volume, &
    total_impact_weight, flux &
  )
    type(oh_particle), intent(inout) :: packed_particle
    type(t_DustParticle), intent(out) :: inactive_particle
    logical, intent(out) :: active_after_advance
    type(t_FieldGrid), intent(in) :: ownership_field_grid
    integer, intent(in) :: nodes(3)
    real(dp), intent(in) :: dt
    type(t_UniformField), intent(in) :: field
    type(t_ParticleAdvanceOptions), intent(in) :: options
    type(t_FieldGrid), intent(in) :: field_grid
    type(t_ChargingTable), intent(in) :: charging_table
    character(len=*), intent(in) :: charging_mode
    type(t_SurfaceMesh), intent(inout) :: surface_mesh
    type(t_FinboundCollisionGeometry), intent(in) :: finbound_geometry
    real(dp), intent(inout) :: escape_boundary_count(6)
    real(dp), intent(inout) :: escape_boundary_charge(6)
    real(dp), intent(inout) :: total_escape_weight
    real(dp), intent(inout) :: impact_boundary_count(6)
    real(dp), intent(inout) :: impact_boundary_charge(6)
    real(dp), intent(inout) :: impact_boundary_volume(6)
    real(dp), intent(inout) :: total_impact_weight
    type(t_FluxAccumulator), intent(inout) :: flux
    type(t_DustParticle) :: particle_view

    call restore_dust_particle_payload_from_ohhelp(packed_particle, ownership_field_grid, particle_view, dt=dt)
    call advance_particle_state( &
      particle_view, field, options, field_grid, charging_table, charging_mode, surface_mesh, finbound_geometry, &
      escape_boundary_count, escape_boundary_charge, total_escape_weight, impact_boundary_count, impact_boundary_charge, &
      impact_boundary_volume, total_impact_weight, flux, atomic_updates=.false. &
    )
    active_after_advance = particle_view%status == 0
    if (active_after_advance) then
      call dust_particle_to_ohhelp(particle_view, ownership_field_grid, nodes, packed_particle, dt=dt)
      inactive_particle = t_DustParticle()
    else
      inactive_particle = particle_view
    end if
  end subroutine advance_ohhelp_particle_state

end module drift_ohhelp_particle_advance
