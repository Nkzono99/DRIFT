from __future__ import annotations

from pathlib import Path
from typing import Any

import h5py
import numpy as np

from drift.io.field_snapshot import FieldSnapshot
from drift.io.dust_output_schema import GRID_ACCUMULATION_DATASETS
from drift.io.metadata import write_product_metadata
from drift.surface.geometry import SurfaceMesh


def flat_surface() -> SurfaceMesh:
    return SurfaceMesh.from_arrays(
        vertices=np.array(
            [
                [-1.0, -1.0, 0.0],
                [1.0, -1.0, 0.0],
                [1.0, 1.0, 0.0],
                [-1.0, 1.0, 0.0],
            ],
            dtype=np.float64,
        ),
        faces=np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int64),
    )


def surface_field() -> FieldSnapshot:
    axis = np.linspace(-1.0, 1.0, 3)
    z = np.linspace(0.0, 2.0, 3)
    shape = (axis.size, axis.size, z.size)
    return FieldSnapshot.from_arrays(
        x=axis,
        y=axis,
        z=z,
        phi=np.zeros(shape, dtype=np.float64),
        electric_x=np.zeros(shape, dtype=np.float64),
        electric_y=np.zeros(shape, dtype=np.float64),
        electric_z=np.zeros(shape, dtype=np.float64),
        surface=flat_surface(),
    )


def write_synthetic_dust_output(path: Path, *, include_trajectory: bool = True) -> None:
    with h5py.File(path, "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="dust_output.h5")
        _write_synthetic_particles(handle)
        if include_trajectory:
            _write_synthetic_trajectory(handle)

        shape = (1, 1, 1, 1)
        _write_synthetic_output_grid(handle, shape)
        _write_synthetic_flux_groups(handle, shape)
        _write_synthetic_grid_accumulation(handle, shape)
        _write_synthetic_diagnostics(handle)


def _write_synthetic_particles(handle: Any) -> None:
    particles = handle.create_group("particles")
    particles.create_dataset("particle_id", data=np.asarray([1], dtype=np.int64))
    particles.create_dataset("weight", data=np.asarray([1.0], dtype=np.float64))
    particles.create_dataset("size", data=np.asarray([1.0e-6], dtype=np.float64))
    particles.create_dataset("mass", data=np.asarray([1.0], dtype=np.float64))
    particles.create_dataset("source_face", data=np.asarray([0], dtype=np.int64))
    particles.create_dataset("source_area", data=np.asarray([1.0], dtype=np.float64))
    particles.create_dataset("source_time", data=np.asarray([0.0], dtype=np.float64))
    particles.create_dataset("status", data=np.asarray([b"stuck"]))


def _write_synthetic_trajectory(handle: Any) -> None:
    trajectory = handle.create_group("trajectory")
    trajectory.create_dataset("record_count", data=np.asarray([2], dtype=np.int64))
    for name in ["t", "x", "y", "z", "vx", "vy", "vz", "Q", "psi"]:
        trajectory.create_dataset(name, data=np.zeros((1, 2), dtype=np.float64))
    trajectory.create_dataset("cell_id", data=np.zeros((1, 2), dtype=np.int64))


def _write_synthetic_flux_groups(handle: Any, shape: tuple[int, ...]) -> None:
    for group_name, names in {
        "dust_density": ["n_d", "rho_q", "solid_volume_fraction"],
        "dust_flux": ["Gamma_x", "Gamma_y", "Gamma_z"],
        "dust_charge_flux": ["Jx", "Jy", "Jz"],
        "dust_volume_flux": ["Vx", "Vy", "Vz"],
    }.items():
        group = handle.create_group(group_name)
        for name in names:
            group.create_dataset(name, data=np.zeros(shape, dtype=np.float64))


def _write_synthetic_output_grid(handle: Any, shape: tuple[int, ...]) -> None:
    grid = handle.create_group("grid")
    for axis, count in zip(["x", "y", "z"], shape[:3], strict=True):
        grid.create_dataset(axis, data=np.arange(count, dtype=np.float64))


def _write_synthetic_grid_accumulation(handle: Any, shape: tuple[int, ...]) -> None:
    grid = handle.create_group("grid_accumulation")
    for name in GRID_ACCUMULATION_DATASETS:
        grid.create_dataset(name, data=np.zeros(shape, dtype=np.float64))


def _write_synthetic_diagnostics(handle: Any) -> None:
    diagnostics = handle.create_group("diagnostics")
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
    ]:
        diagnostics.create_dataset(name, data=np.asarray(0.0, dtype=np.float64))
    diagnostics.create_dataset(
        "escape_boundary_name",
        data=np.asarray([b"x_min", b"x_max", b"y_min", b"y_max", b"z_min", b"z_max"], dtype="S8"),
    )
    diagnostics.create_dataset("escape_boundary_count", data=np.zeros(6, dtype=np.float64))
    diagnostics.create_dataset("escape_boundary_charge", data=np.zeros(6, dtype=np.float64))


__all__ = ["flat_surface", "surface_field", "write_synthetic_dust_output"]
