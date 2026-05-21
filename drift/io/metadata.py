from __future__ import annotations

from collections.abc import Mapping

SCHEMA_VERSION = "0.1.0-dev"
SCHEMA_STATUS = "draft"
UNIT_SYSTEM = "SI"


def write_product_metadata(handle: object, *, schema: str, product: str) -> None:
    handle.attrs["schema"] = schema
    handle.attrs["schema_version"] = SCHEMA_VERSION
    handle.attrs["schema_status"] = SCHEMA_STATUS
    handle.attrs["product"] = product
    handle.attrs["unit_system"] = UNIT_SYSTEM


def annotate_units(handle: object, units: Mapping[str, str]) -> None:
    for path, unit in units.items():
        if path in handle:
            handle[path].attrs["unit"] = unit


FIELD_SNAPSHOT_UNITS = {
    "/grid/x": "m",
    "/grid/y": "m",
    "/grid/z": "m",
    "/grid/phi": "V",
    "/grid/Ex": "V/m",
    "/grid/Ey": "V/m",
    "/grid/Ez": "V/m",
    "/grid/Bx": "T",
    "/grid/By": "T",
    "/grid/Bz": "T",
    "/surface/vertices": "m",
    "/surface/face_center": "m",
    "/surface/face_area": "m^2",
    "/surface/face_normal": "1",
    "/surface/surface_phi": "V",
    "/surface/surface_charge_density": "C/m^2",
    "/surface/illumination_flag": "1",
    "/surface/solar_incidence_angle": "rad",
    "/charge/space_charge_density": "C/m^3",
    "/charge/accumulated_charge_density": "C/m^3",
    "/geometry/finbound/primitive_id": "1",
    "/geometry/finbound/kind": "1",
    "/geometry/finbound/tag": "1",
    "/geometry/finbound/params": "m",
}

CHARGING_LUT_UNITS = {
    "/charging_lut/psi_grid": "V",
    "/charging_lut/j_e": "A/m^2",
    "/charging_lut/j_i": "A/m^2",
    "/charging_lut/j_photo": "A/m^2",
    "/charging_lut/j_total": "A/m^2",
    "/charging_lut/tau_Q": "s",
    "/charging_lut/psi_eq": "V",
    "/charging_lut/equilibrium_status": "1",
    "/charging_lut/statistical_error": "1",
}

RELEASE_KERNEL_UNITS = {
    "/release/face_id": "1",
    "/release/source_position": "m",
    "/release/source_normal": "1",
    "/release/source_area": "m^2",
    "/release/size_bin": "1",
    "/release/J_emit": "1/(m^2 s)",
    "/release/source_weight": "1",
    "/release/launch_height": "m",
    "/release/radius": "m",
    "/release/radius_edges": "m",
    "/release/velocity/value": "m/s",
    "/release/velocity/bin_edges": "m/s",
    "/release/velocity/pdf": "1",
    "/release/direction/theta_bin_edges": "rad",
    "/release/direction/phi_bin_edges": "rad",
    "/release/direction/pdf": "1",
    "/release/charge/value": "C",
    "/release/charge/bin_edges": "C",
    "/release/charge/pdf": "1",
    "/representatives/representative_id": "1",
    "/representatives/face_id": "1",
    "/representatives/velocity/value": "m/s",
    "/representatives/charge/value": "C",
    "/assignment/face_id": "1",
    "/assignment/representative_id": "1",
    "/assignment/rank": "1",
    "/assignment/weight": "1",
    "/assignment/distance": "1",
}

BEACH_CHARGE_HISTORY_UNITS = {
    "/time/t": "s",
    "/mesh/node_position": "m",
    "/mesh/element_area": "m^2",
    "/mesh/object_id": "1",
    "/charge_history/q_mesh": "C",
    "/charge_history/phi_mesh": "V",
    "/object/object_id": "1",
    "/object/target_flag": "1",
    "/snapshots/selected_snapshot_ids": "1",
}

DUST_TRAJECTORY_UNITS = {
    "/particles/particle_id": "1",
    "/particles/weight": "1/s",
    "/particles/size": "m",
    "/particles/mass": "kg",
    "/particles/source_face": "1",
    "/particles/source_time": "s",
    "/particles/status": "1",
    "/trajectory/record_count": "1",
    "/trajectory/t": "s",
    "/trajectory/x": "m",
    "/trajectory/y": "m",
    "/trajectory/z": "m",
    "/trajectory/vx": "m/s",
    "/trajectory/vy": "m/s",
    "/trajectory/vz": "m/s",
    "/trajectory/Q": "C",
    "/trajectory/psi": "V",
    "/trajectory/cell_id": "1",
}

DUST_FLUX_UNITS = {
    "/dust_density/n_d": "1/m^3",
    "/dust_density/rho_q": "C/m^3",
    "/dust_density/solid_volume_fraction": "1",
    "/dust_flux/Gamma_x": "1/(m^2 s)",
    "/dust_flux/Gamma_y": "1/(m^2 s)",
    "/dust_flux/Gamma_z": "1/(m^2 s)",
    "/dust_charge_flux/Jx": "C/(m^2 s)",
    "/dust_charge_flux/Jy": "C/(m^2 s)",
    "/dust_charge_flux/Jz": "C/(m^2 s)",
    "/dust_volume_flux/Vx": "m/s",
    "/dust_volume_flux/Vy": "m/s",
    "/dust_volume_flux/Vz": "m/s",
}

SURFACE_ACCUMULATION_UNITS = {
    "/surface_accumulation/generated_count": "1/s",
    "/surface_accumulation/generated_flux": "1/(m^2 s)",
    "/surface_accumulation/generated_charge": "C/s",
    "/surface_accumulation/generated_charge_flux": "C/(m^2 s)",
    "/surface_accumulation/generated_volume": "m^3/s",
    "/surface_accumulation/generated_volume_flux": "m/s",
    "/surface_accumulation/impact_count": "1/s",
    "/surface_accumulation/impact_flux": "1/(m^2 s)",
    "/surface_accumulation/impact_charge": "C/s",
    "/surface_accumulation/impact_charge_flux": "C/(m^2 s)",
    "/surface_accumulation/impact_volume": "m^3/s",
    "/surface_accumulation/impact_volume_flux": "m/s",
    "/surface_accumulation/sticking_count": "1/s",
    "/surface_accumulation/sticking_flux": "1/(m^2 s)",
    "/surface_accumulation/sticking_charge": "C/s",
    "/surface_accumulation/sticking_charge_flux": "C/(m^2 s)",
    "/surface_accumulation/sticking_volume": "m^3/s",
    "/surface_accumulation/sticking_volume_flux": "m/s",
    "/surface_accumulation/mean_impact_velocity": "m/s",
    "/surface_accumulation/mean_impact_charge": "C",
}

DUST_DIAGNOSTICS_UNITS = {
    "/diagnostics/total_emission_rate": "1/s",
    "/diagnostics/total_impact_rate": "1/s",
    "/diagnostics/total_escape_rate": "1/s",
    "/diagnostics/active_rate": "1/s",
    "/diagnostics/particle_conservation_error": "1/s",
    "/diagnostics/mean_flight_time": "s",
    "/diagnostics/mean_flight_distance": "m",
    "/diagnostics/mean_charge": "C",
    "/diagnostics/mean_velocity": "m/s",
    "/diagnostics/escape_boundary_name": "1",
    "/diagnostics/escape_boundary_count": "1/s",
    "/diagnostics/escape_boundary_charge": "C/s",
}

GRID_RECORD_UNITS = {
    "/records/step": "1",
    **{f"/records/{path[1:]}": unit for path, unit in DUST_FLUX_UNITS.items()},
}

SURFACE_RECORD_UNITS = {
    "/records/step": "1",
    "/records/surface_accumulation/generated_count": "1/s",
    "/records/surface_accumulation/generated_charge": "C/s",
    "/records/surface_accumulation/impact_count": "1/s",
    "/records/surface_accumulation/impact_charge": "C/s",
}

DUST_OUTPUT_UNITS = {
    **DUST_TRAJECTORY_UNITS,
    **DUST_FLUX_UNITS,
    **SURFACE_ACCUMULATION_UNITS,
    **DUST_DIAGNOSTICS_UNITS,
    **GRID_RECORD_UNITS,
    **SURFACE_RECORD_UNITS,
}


__all__ = [
    "BEACH_CHARGE_HISTORY_UNITS",
    "CHARGING_LUT_UNITS",
    "DUST_DIAGNOSTICS_UNITS",
    "DUST_FLUX_UNITS",
    "DUST_OUTPUT_UNITS",
    "DUST_TRAJECTORY_UNITS",
    "FIELD_SNAPSHOT_UNITS",
    "RELEASE_KERNEL_UNITS",
    "SCHEMA_STATUS",
    "SCHEMA_VERSION",
    "SURFACE_ACCUMULATION_UNITS",
    "UNIT_SYSTEM",
    "annotate_units",
    "write_product_metadata",
]
