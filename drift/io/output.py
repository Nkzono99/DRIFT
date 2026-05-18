from __future__ import annotations

from pathlib import Path
from typing import Union

import numpy as np

from drift.accumulation.flux_grid import DustFluxGrid
from drift.accumulation.surface_map import SurfaceAccumulation
from drift.analysis.diagnostics import RunDiagnostics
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
        _write_particles(handle.create_group("particles"), trajectories)
        _write_trajectory(handle.create_group("trajectory"), trajectories)
        _write_accumulation(handle.create_group("surface_accumulation"), accumulation)
        _write_flux(handle, flux_grid)
        _write_diagnostics(handle.create_group("diagnostics"), diagnostics)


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
        _write_particles(handle.create_group("particles"), trajectories)
        _write_trajectory(handle.create_group("trajectory"), trajectories)
    with h5py.File(paths["flux"], "w") as handle:
        _write_flux(handle, flux_grid)
    with h5py.File(paths["accumulation"], "w") as handle:
        _write_accumulation(handle.create_group("surface_accumulation"), accumulation)
    with h5py.File(paths["diagnostics"], "w") as handle:
        _write_diagnostics(handle.create_group("diagnostics"), diagnostics)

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


def _write_flux(handle: object, flux_grid: DustFluxGrid) -> None:
    density = handle.create_group("dust_density")
    density.create_dataset("n_d", data=flux_grid.density)
    flux = handle.create_group("dust_flux")
    flux.create_dataset("Gamma_x", data=flux_grid.gamma_x)
    flux.create_dataset("Gamma_y", data=flux_grid.gamma_y)
    flux.create_dataset("Gamma_z", data=flux_grid.gamma_z)


def _write_diagnostics(group: object, diagnostics: RunDiagnostics) -> None:
    for name, value in diagnostics.__dict__.items():
        group.create_dataset(name, data=float(value))


__all__ = ["write_dust_output", "write_split_outputs"]
