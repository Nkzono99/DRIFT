from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

from drift.io.field_snapshot import FieldSnapshot
from drift.trajectory.integrator import TrajectoryResult


@dataclass(frozen=True)
class DustFluxGrid:
    density: np.ndarray
    gamma_x: np.ndarray
    gamma_y: np.ndarray
    gamma_z: np.ndarray
    charge_density: Optional[np.ndarray] = None
    charge_gamma_x: Optional[np.ndarray] = None
    charge_gamma_y: Optional[np.ndarray] = None
    charge_gamma_z: Optional[np.ndarray] = None
    solid_volume_density: Optional[np.ndarray] = None
    solid_volume_gamma_x: Optional[np.ndarray] = None
    solid_volume_gamma_y: Optional[np.ndarray] = None
    solid_volume_gamma_z: Optional[np.ndarray] = None

    @classmethod
    def empty(cls, ncell: int, nsize: int) -> "DustFluxGrid":
        shape = (int(ncell), int(nsize))
        return cls(
            density=np.zeros(shape, dtype=np.float64),
            gamma_x=np.zeros(shape, dtype=np.float64),
            gamma_y=np.zeros(shape, dtype=np.float64),
            gamma_z=np.zeros(shape, dtype=np.float64),
            charge_density=np.zeros(shape, dtype=np.float64),
            charge_gamma_x=np.zeros(shape, dtype=np.float64),
            charge_gamma_y=np.zeros(shape, dtype=np.float64),
            charge_gamma_z=np.zeros(shape, dtype=np.float64),
            solid_volume_density=np.zeros(shape, dtype=np.float64),
            solid_volume_gamma_x=np.zeros(shape, dtype=np.float64),
            solid_volume_gamma_y=np.zeros(shape, dtype=np.float64),
            solid_volume_gamma_z=np.zeros(shape, dtype=np.float64),
        )


def accumulate_flux_grid(
    results: list[TrajectoryResult],
    *,
    field: FieldSnapshot,
    size_bins: np.ndarray,
) -> DustFluxGrid:
    grid = DustFluxGrid.empty(ncell=int(np.prod(field.shape)), nsize=int(size_bins.size))
    size_lookup = {int(value): index for index, value in enumerate(size_bins)}
    volume = _cell_volume(field)

    for result in results:
        if result.position.shape[0] < 2:
            continue
        size_index = size_lookup.get(int(result.size_bin), 0)
        for i in range(result.position.shape[0] - 1):
            p0 = result.position[i]
            p1 = result.position[i + 1]
            dt = float(result.time[i + 1] - result.time[i])
            if dt <= 0.0:
                continue
            midpoint = 0.5 * (p0 + p1)
            if not field.contains(midpoint):
                continue
            cell = field.nearest_grid_node_index(midpoint)
            displacement = p1 - p0
            charge = _segment_charge(result, i)
            solid_volume = _particle_solid_volume(result.radius)
            grid.density[cell, size_index] += result.weight * dt / volume
            grid.gamma_x[cell, size_index] += result.weight * displacement[0] / volume
            grid.gamma_y[cell, size_index] += result.weight * displacement[1] / volume
            grid.gamma_z[cell, size_index] += result.weight * displacement[2] / volume
            if grid.charge_density is not None:
                grid.charge_density[cell, size_index] += result.weight * charge * dt / volume
            if grid.charge_gamma_x is not None:
                grid.charge_gamma_x[cell, size_index] += result.weight * charge * displacement[0] / volume
            if grid.charge_gamma_y is not None:
                grid.charge_gamma_y[cell, size_index] += result.weight * charge * displacement[1] / volume
            if grid.charge_gamma_z is not None:
                grid.charge_gamma_z[cell, size_index] += result.weight * charge * displacement[2] / volume
            if grid.solid_volume_density is not None:
                grid.solid_volume_density[cell, size_index] += result.weight * solid_volume * dt / volume
            if grid.solid_volume_gamma_x is not None:
                grid.solid_volume_gamma_x[cell, size_index] += result.weight * solid_volume * displacement[0] / volume
            if grid.solid_volume_gamma_y is not None:
                grid.solid_volume_gamma_y[cell, size_index] += result.weight * solid_volume * displacement[1] / volume
            if grid.solid_volume_gamma_z is not None:
                grid.solid_volume_gamma_z[cell, size_index] += result.weight * solid_volume * displacement[2] / volume

    return grid


def _segment_charge(result: TrajectoryResult, index: int) -> float:
    if result.charge.size == 0:
        return 0.0
    if index + 1 < result.charge.size:
        return float(0.5 * (result.charge[index] + result.charge[index + 1]))
    return float(result.charge[min(index, result.charge.size - 1)])


def _particle_solid_volume(radius: float) -> float:
    return float((4.0 / 3.0) * np.pi * float(radius) ** 3)


def _cell_volume(field: FieldSnapshot) -> float:
    def spacing(axis: np.ndarray) -> float:
        if axis.size < 2:
            return 1.0
        diffs = np.diff(axis)
        positive = diffs[diffs > 0.0]
        if positive.size == 0:
            return 1.0
        return float(np.median(positive))

    return max(spacing(field.x) * spacing(field.y) * spacing(field.z), np.finfo(np.float64).tiny)


__all__ = ["DustFluxGrid", "accumulate_flux_grid"]
