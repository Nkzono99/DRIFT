from __future__ import annotations

from pathlib import Path
from typing import Union

import numpy as np

from drift.accumulation.flux_grid import DustFluxGrid
from drift.accumulation.surface_map import SurfaceAccumulation
from drift.analysis.diagnostics import ESCAPE_BOUNDARY_NAMES, RunDiagnostics
from drift.io.metadata import (
    DUST_DIAGNOSTICS_UNITS,
    DUST_FLUX_UNITS,
    DUST_OUTPUT_UNITS,
    DUST_TRAJECTORY_UNITS,
    SURFACE_ACCUMULATION_UNITS,
    annotate_units,
    write_product_metadata,
)
from drift.trajectory.integrator import TrajectoryResult


def _require_h5py():
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required for DRIFT HDF5 products") from exc
    return h5py


def write_dust_output(
    path: Union[str, Path],
    *,
    trajectories: list[TrajectoryResult],
    accumulation: SurfaceAccumulation,
    diagnostics: RunDiagnostics,
    flux_grid: DustFluxGrid,
) -> None:
    h5py = _require_h5py()
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="dust_output.h5")
        _write_particles(handle.create_group("particles"), trajectories)
        _write_trajectory(handle.create_group("trajectory"), trajectories)
        _write_accumulation(handle.create_group("surface_accumulation"), accumulation)
        _write_flux(handle, flux_grid)
        _write_diagnostics(handle.create_group("diagnostics"), diagnostics)
        annotate_units(handle, DUST_OUTPUT_UNITS)


def write_split_outputs(
    directory: Union[str, Path],
    *,
    trajectories: list[TrajectoryResult],
    accumulation: SurfaceAccumulation,
    diagnostics: RunDiagnostics,
    flux_grid: DustFluxGrid,
) -> dict[str, Path]:
    h5py = _require_h5py()
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    paths = {
        "trajectories": directory / "dust_trajectories.h5",
        "flux": directory / "dust_flux.h5",
        "accumulation": directory / "accumulation_map.h5",
        "diagnostics": directory / "drift_diagnostics.h5",
    }

    with h5py.File(paths["trajectories"], "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="dust_trajectories.h5")
        _write_particles(handle.create_group("particles"), trajectories)
        _write_trajectory(handle.create_group("trajectory"), trajectories)
        annotate_units(handle, DUST_TRAJECTORY_UNITS)
    with h5py.File(paths["flux"], "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="dust_flux.h5")
        _write_flux(handle, flux_grid)
        annotate_units(handle, DUST_FLUX_UNITS)
    with h5py.File(paths["accumulation"], "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="accumulation_map.h5")
        _write_accumulation(handle.create_group("surface_accumulation"), accumulation)
        annotate_units(handle, SURFACE_ACCUMULATION_UNITS)
    with h5py.File(paths["diagnostics"], "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="drift_diagnostics.h5")
        _write_diagnostics(handle.create_group("diagnostics"), diagnostics)
        annotate_units(handle, DUST_DIAGNOSTICS_UNITS)

    return paths


def _write_particles(group: object, trajectories: list[TrajectoryResult]) -> None:
    string_dtype = _require_h5py().string_dtype(encoding="utf-8")
    group.create_dataset("particle_id", data=np.asarray([r.particle_id for r in trajectories], dtype=np.int64))
    group.create_dataset("weight", data=np.asarray([r.weight for r in trajectories], dtype=np.float64))
    group.create_dataset("size", data=np.asarray([r.radius for r in trajectories], dtype=np.float64))
    group.create_dataset("mass", data=np.asarray([r.mass for r in trajectories], dtype=np.float64))
    group.create_dataset("source_face", data=np.asarray([r.source_face for r in trajectories], dtype=np.int64))
    group.create_dataset("source_time", data=np.zeros(len(trajectories), dtype=np.float64))
    group.create_dataset("status", data=np.asarray([r.status for r in trajectories], dtype=object), dtype=string_dtype)


def _padded(trajectories: list[TrajectoryResult], getter, *, trailing_shape: tuple[int, ...] = ()) -> np.ndarray:
    n = len(trajectories)
    max_records = max((getter(result).shape[0] for result in trajectories), default=0)
    out = np.full((n, max_records) + trailing_shape, np.nan, dtype=np.float64)
    for index, result in enumerate(trajectories):
        value = getter(result)
        out[index, : value.shape[0], ...] = value
    return out


def _write_trajectory(group: object, trajectories: list[TrajectoryResult]) -> None:
    group.create_dataset("record_count", data=np.asarray([r.time.size for r in trajectories], dtype=np.int64))
    group.create_dataset("t", data=_padded(trajectories, lambda r: r.time))
    position = _padded(trajectories, lambda r: r.position, trailing_shape=(3,))
    velocity = _padded(trajectories, lambda r: r.velocity, trailing_shape=(3,))
    group.create_dataset("x", data=position[:, :, 0])
    group.create_dataset("y", data=position[:, :, 1])
    group.create_dataset("z", data=position[:, :, 2])
    group.create_dataset("vx", data=velocity[:, :, 0])
    group.create_dataset("vy", data=velocity[:, :, 1])
    group.create_dataset("vz", data=velocity[:, :, 2])
    group.create_dataset("Q", data=_padded(trajectories, lambda r: r.charge))
    group.create_dataset("psi", data=_padded(trajectories, lambda r: r.psi))
    cell = np.full((len(trajectories), position.shape[1]), -1, dtype=np.int64)
    for index, result in enumerate(trajectories):
        cell[index, : result.cell_id.size] = result.cell_id
    group.create_dataset("cell_id", data=cell)


def _write_accumulation(group: object, accumulation: SurfaceAccumulation) -> None:
    group.create_dataset("impact_flux", data=accumulation.impact_flux)
    group.create_dataset("sticking_flux", data=accumulation.sticking_flux)
    group.create_dataset("mean_impact_velocity", data=accumulation.mean_impact_velocity)
    group.create_dataset("mean_impact_charge", data=accumulation.mean_impact_charge)
    group.create_dataset("source_to_sink_matrix", data=accumulation.source_to_sink_matrix)
    _write_optional(group, "impact_count", accumulation.impact_count)
    _write_optional(group, "sticking_count", accumulation.sticking_count)
    _write_optional(group, "impact_charge", accumulation.impact_charge)
    _write_optional(group, "sticking_charge", accumulation.sticking_charge)
    _write_optional(group, "impact_charge_flux", accumulation.impact_charge_flux)
    _write_optional(group, "sticking_charge_flux", accumulation.sticking_charge_flux)
    _write_optional(group, "generated_count", accumulation.generated_count)
    _write_optional(group, "generated_flux", accumulation.generated_flux)
    _write_optional(group, "generated_charge", accumulation.generated_charge)
    _write_optional(group, "generated_charge_flux", accumulation.generated_charge_flux)
    _write_optional(group, "generated_volume", accumulation.generated_volume)
    _write_optional(group, "generated_volume_flux", accumulation.generated_volume_flux)
    _write_optional(group, "impact_volume", accumulation.impact_volume)
    _write_optional(group, "impact_volume_flux", accumulation.impact_volume_flux)
    _write_optional(group, "sticking_volume", accumulation.sticking_volume)
    _write_optional(group, "sticking_volume_flux", accumulation.sticking_volume_flux)


def _write_flux(handle: object, flux_grid: DustFluxGrid) -> None:
    density = handle.create_group("dust_density")
    density.create_dataset("n_d", data=flux_grid.density)
    _write_optional(density, "rho_q", flux_grid.charge_density)
    _write_optional(density, "solid_volume_fraction", flux_grid.solid_volume_density)
    flux = handle.create_group("dust_flux")
    flux.create_dataset("Gamma_x", data=flux_grid.gamma_x)
    flux.create_dataset("Gamma_y", data=flux_grid.gamma_y)
    flux.create_dataset("Gamma_z", data=flux_grid.gamma_z)
    charge_flux = handle.create_group("dust_charge_flux")
    _write_optional(charge_flux, "Jx", flux_grid.charge_gamma_x)
    _write_optional(charge_flux, "Jy", flux_grid.charge_gamma_y)
    _write_optional(charge_flux, "Jz", flux_grid.charge_gamma_z)
    volume_flux = handle.create_group("dust_volume_flux")
    _write_optional(volume_flux, "Vx", flux_grid.solid_volume_gamma_x)
    _write_optional(volume_flux, "Vy", flux_grid.solid_volume_gamma_y)
    _write_optional(volume_flux, "Vz", flux_grid.solid_volume_gamma_z)


def _write_diagnostics(group: object, diagnostics: RunDiagnostics) -> None:
    for name, value in diagnostics.__dict__.items():
        if isinstance(value, np.ndarray):
            group.create_dataset(name, data=value)
        else:
            group.create_dataset(name, data=float(value))
    string_dtype = _require_h5py().string_dtype(encoding="utf-8")
    group.create_dataset("escape_boundary_name", data=ESCAPE_BOUNDARY_NAMES, dtype=string_dtype)


def _write_optional(group: object, name: str, value: object) -> None:
    if value is not None:
        group.create_dataset(name, data=value)


__all__ = ["write_dust_output", "write_split_outputs"]
