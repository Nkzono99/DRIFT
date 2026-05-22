from __future__ import annotations

from pathlib import Path
from typing import Union

import h5py

from drift.io.hdf5_schema_common import decode_string_array as _decode_string_array
from drift.io.hdf5_schema_common import require_dataset as _require_dataset
from drift.io.hdf5_schema_common import require_group as _require_group
from drift.io.hdf5_schema_common import validate_product_metadata as _validate_product_metadata


PARTICLE_STATUS_VALUES = {"active", "escaped", "impacted", "stuck", "terminated", "failed"}
GRID_ACCUMULATION_DATASETS = [
    "generated_count",
    "generated_charge",
    "generated_volume",
    "impact_count",
    "impact_charge",
    "impact_volume",
    "impact_speed_moment",
]


def validate_dust_output_schema(path: Union[str, Path]) -> None:
    path = Path(path)
    if path.is_dir():
        path = path / "dust_output.h5"
    with h5py.File(path, "r") as handle:
        _validate_product_metadata(handle, "drift.dust_output", "dust_output.h5")
        _validate_particles_and_trajectory(handle)
        _validate_flux_groups(handle)
        _validate_grid_accumulation(handle)
        _validate_output_grid(handle)
        _validate_record_groups(handle, flux=True)
        _validate_diagnostics(handle)


def _validate_particles_and_trajectory(handle: object) -> None:
    _require_group(handle, "particles")
    particles = handle["particles"]
    particle_fields = ["particle_id", "weight", "size", "mass", "source_face", "source_area", "source_time", "status"]
    for name in particle_fields:
        _require_dataset(particles, name)
    nparticle = particles["particle_id"].shape[0]
    for name in particle_fields:
        if particles[name].shape != (nparticle,):
            raise ValueError(f"/particles/{name} must have shape ({nparticle},)")
    _validate_particle_statuses(particles["status"])

    if "trajectory" not in handle:
        return
    trajectory = handle["trajectory"]
    trajectory_fields = ["record_count", "t", "x", "y", "z", "vx", "vy", "vz", "Q", "psi", "cell_id"]
    for name in trajectory_fields:
        _require_dataset(trajectory, name)
    if trajectory["record_count"].shape != (nparticle,):
        raise ValueError(f"/trajectory/record_count must have shape ({nparticle},)")
    record_shape = trajectory["t"].shape
    if len(record_shape) != 2 or record_shape[0] != nparticle:
        raise ValueError(f"/trajectory/t must have shape ({nparticle}, n_record)")
    for name in ["x", "y", "z", "vx", "vy", "vz", "Q", "psi", "cell_id"]:
        if trajectory[name].shape != record_shape:
            raise ValueError(f"/trajectory/{name} must have shape {record_shape}")


def _validate_particle_statuses(dataset: object) -> None:
    statuses = _decode_string_array(dataset[()])
    invalid = sorted({status for status in statuses if status not in PARTICLE_STATUS_VALUES})
    if invalid:
        allowed = ", ".join(sorted(PARTICLE_STATUS_VALUES))
        found = ", ".join(invalid)
        raise ValueError(f"/particles/status has unsupported value(s): {found}; allowed: {allowed}")


def _validate_flux_groups(handle: object) -> None:
    for name in ["dust_density", "dust_flux", "dust_charge_flux", "dust_volume_flux"]:
        _require_group(handle, name)
    density = handle["dust_density"]
    flux = handle["dust_flux"]
    charge_flux = handle["dust_charge_flux"]
    volume_flux = handle["dust_volume_flux"]
    for name in ["n_d", "rho_q", "solid_volume_fraction"]:
        _require_dataset(density, name)
    shape = density["n_d"].shape
    if len(shape) < 2:
        raise ValueError("/dust_density/n_d must have at least two dimensions")
    for name in ["rho_q", "solid_volume_fraction"]:
        if density[name].shape != shape:
            raise ValueError(f"/dust_density/{name} must have shape {shape}")
    for group, names in [
        (flux, ["Gamma_x", "Gamma_y", "Gamma_z"]),
        (charge_flux, ["Jx", "Jy", "Jz"]),
        (volume_flux, ["Vx", "Vy", "Vz"]),
    ]:
        for name in names:
            _require_dataset(group, name)
            if group[name].shape != shape:
                raise ValueError(f"{group.name}/{name} must have shape {shape}")


def _validate_grid_accumulation(handle: object) -> None:
    _require_group(handle, "grid_accumulation")
    group = handle["grid_accumulation"]
    base_shape = _grid_accumulation_base_shape(handle)
    for name in GRID_ACCUMULATION_DATASETS:
        _require_dataset(group, name)
        if group[name].shape != base_shape:
            raise ValueError(f"/grid_accumulation/{name} must have shape {base_shape}")


def _validate_output_grid(handle: object) -> None:
    if "grid" not in handle:
        return
    grid = handle["grid"]
    base_shape = _grid_accumulation_base_shape(handle)
    for axis, expected in zip(["x", "y", "z"], base_shape[:3], strict=True):
        _require_dataset(grid, axis)
        if grid[axis].shape != (expected,):
            raise ValueError(f"/grid/{axis} must have shape ({expected},)")


def _grid_accumulation_base_shape(handle: object) -> tuple[int, ...]:
    if "dust_density" in handle:
        _require_dataset(handle["dust_density"], "n_d")
        return handle["dust_density"]["n_d"].shape
    _require_group(handle, "grid_accumulation")
    group = handle["grid_accumulation"]
    first_name = GRID_ACCUMULATION_DATASETS[0]
    _require_dataset(group, first_name)
    return group[first_name].shape


def _validate_record_groups(handle: object, *, flux: bool) -> None:
    if "records" not in handle:
        return
    records = handle["records"]
    _validate_streamed_record_groups(handle, records, flux=flux)


def _validate_streamed_record_groups(handle: object, records: object, *, flux: bool) -> None:
    record_names = sorted(name for name in records if name.startswith("record_"))
    if not record_names:
        raise KeyError("missing required streamed record group: /records/record_######")
    flux_shape = None
    if flux:
        _require_group(handle, "dust_density")
        _require_dataset(handle["dust_density"], "n_d")
        flux_shape = handle["dust_density"]["n_d"].shape
    grid_shape = _grid_accumulation_base_shape(handle) if "grid_accumulation" in handle else None
    for record_name in record_names:
        record = records[record_name]
        _require_dataset(record, "step")
        if record["step"].shape != (1,):
            raise ValueError(f"/records/{record_name}/step must have shape (1,)")
        if flux:
            for group_name, names in [
                ("dust_density", ["n_d", "rho_q", "solid_volume_fraction"]),
                ("dust_flux", ["Gamma_x", "Gamma_y", "Gamma_z"]),
                ("dust_charge_flux", ["Jx", "Jy", "Jz"]),
                ("dust_volume_flux", ["Vx", "Vy", "Vz"]),
            ]:
                _require_group(record, group_name)
                group = record[group_name]
                for name in names:
                    _require_dataset(group, name)
                    if group[name].shape != flux_shape:
                        raise ValueError(f"/records/{record_name}/{group_name}/{name} must have shape {flux_shape}")
        if grid_shape is not None:
            _require_group(record, "grid_accumulation")
            grid = record["grid_accumulation"]
            for name in GRID_ACCUMULATION_DATASETS:
                _require_dataset(grid, name)
                if grid[name].shape != grid_shape:
                    raise ValueError(f"/records/{record_name}/grid_accumulation/{name} must have shape {grid_shape}")


def _validate_diagnostics(handle: object) -> None:
    _require_group(handle, "diagnostics")
    group = handle["diagnostics"]
    for name in [
        "total_emission_rate",
        "total_impact_rate",
        "total_escape_rate",
        "active_rate",
        "particle_conservation_error",
        "mean_flight_time",
        "mean_flight_distance",
        "mean_charge",
        "mean_velocity",
        "escape_boundary_name",
        "escape_boundary_count",
        "escape_boundary_charge",
    ]:
        _require_dataset(group, name)
    boundary_shape = group["escape_boundary_name"].shape
    if group["escape_boundary_count"].shape != boundary_shape:
        raise ValueError("/diagnostics/escape_boundary_count must match escape_boundary_name shape")
    if group["escape_boundary_charge"].shape != boundary_shape:
        raise ValueError("/diagnostics/escape_boundary_charge must match escape_boundary_name shape")


__all__ = ["GRID_ACCUMULATION_DATASETS", "validate_dust_output_schema"]
