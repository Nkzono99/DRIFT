from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

from drift.surface.geometry import SurfaceMesh
from drift.trajectory.integrator import STATUS_STUCK, TrajectoryResult


@dataclass(frozen=True)
class SurfaceAccumulation:
    impact_flux: np.ndarray
    sticking_flux: np.ndarray
    mean_impact_velocity: np.ndarray
    mean_impact_charge: np.ndarray
    source_to_sink_matrix: np.ndarray
    impact_count: Optional[np.ndarray] = None
    sticking_count: Optional[np.ndarray] = None
    impact_charge: Optional[np.ndarray] = None
    sticking_charge: Optional[np.ndarray] = None
    impact_charge_flux: Optional[np.ndarray] = None
    sticking_charge_flux: Optional[np.ndarray] = None
    generated_count: Optional[np.ndarray] = None
    generated_flux: Optional[np.ndarray] = None
    generated_charge: Optional[np.ndarray] = None
    generated_charge_flux: Optional[np.ndarray] = None
    generated_volume: Optional[np.ndarray] = None
    generated_volume_flux: Optional[np.ndarray] = None
    impact_volume: Optional[np.ndarray] = None
    impact_volume_flux: Optional[np.ndarray] = None
    sticking_volume: Optional[np.ndarray] = None
    sticking_volume_flux: Optional[np.ndarray] = None


def accumulate_surface_impacts(
    results: list[TrajectoryResult],
    *,
    surface: SurfaceMesh,
    size_bins: np.ndarray,
) -> SurfaceAccumulation:
    nfaces = surface.nfaces
    nsize = int(size_bins.size)
    impact_weight = np.zeros((nfaces, nsize), dtype=np.float64)
    impact_charge = np.zeros((nfaces, nsize), dtype=np.float64)
    impact_volume = np.zeros((nfaces, nsize), dtype=np.float64)
    generated_weight = np.zeros((nfaces, nsize), dtype=np.float64)
    generated_charge = np.zeros((nfaces, nsize), dtype=np.float64)
    generated_volume = np.zeros((nfaces, nsize), dtype=np.float64)
    speed_weight = np.zeros((nfaces, nsize), dtype=np.float64)
    charge_weight = np.zeros((nfaces, nsize), dtype=np.float64)
    source_to_sink = np.zeros((nfaces, nfaces), dtype=np.float64)

    size_lookup = {int(value): index for index, value in enumerate(size_bins)}

    for result in results:
        size_index = size_lookup.get(int(result.size_bin), 0)
        source = int(result.source_face)
        if 0 <= source < nfaces:
            weight = float(result.weight)
            volume = _particle_solid_volume(result.radius)
            generated_weight[source, size_index] += weight
            generated_charge[source, size_index] += weight * _initial_charge(result)
            generated_volume[source, size_index] += weight * volume

        if result.status != STATUS_STUCK or result.impact is None:
            continue
        sink = int(result.impact.face)
        if sink < 0 or sink >= nfaces:
            continue
        weight = float(result.weight)
        volume = _particle_solid_volume(result.radius)
        impact_weight[sink, size_index] += weight
        impact_charge[sink, size_index] += weight * float(result.impact.charge)
        impact_volume[sink, size_index] += weight * volume
        speed_weight[sink, size_index] += weight * float(np.linalg.norm(result.impact.velocity))
        charge_weight[sink, size_index] += weight * float(result.impact.charge)
        if 0 <= source < nfaces:
            source_to_sink[source, sink] += weight

    area = np.where(surface.face_area > 0.0, surface.face_area, 1.0)
    impact_flux = impact_weight / area[:, None]
    impact_charge_flux = impact_charge / area[:, None]
    impact_volume_flux = impact_volume / area[:, None]
    generated_flux = generated_weight / area[:, None]
    generated_charge_flux = generated_charge / area[:, None]
    generated_volume_flux = generated_volume / area[:, None]
    sticking_flux = impact_flux.copy()
    mean_velocity = np.divide(speed_weight, impact_weight, out=np.zeros_like(speed_weight), where=impact_weight > 0.0)
    mean_charge = np.divide(charge_weight, impact_weight, out=np.zeros_like(charge_weight), where=impact_weight > 0.0)

    return SurfaceAccumulation(
        impact_flux=impact_flux,
        sticking_flux=sticking_flux,
        mean_impact_velocity=mean_velocity,
        mean_impact_charge=mean_charge,
        source_to_sink_matrix=source_to_sink,
        impact_count=impact_weight,
        sticking_count=impact_weight.copy(),
        impact_charge=impact_charge,
        sticking_charge=impact_charge.copy(),
        impact_charge_flux=impact_charge_flux,
        sticking_charge_flux=impact_charge_flux.copy(),
        generated_count=generated_weight,
        generated_flux=generated_flux,
        generated_charge=generated_charge,
        generated_charge_flux=generated_charge_flux,
        generated_volume=generated_volume,
        generated_volume_flux=generated_volume_flux,
        impact_volume=impact_volume,
        impact_volume_flux=impact_volume_flux,
        sticking_volume=impact_volume.copy(),
        sticking_volume_flux=impact_volume_flux.copy(),
    )


def _initial_charge(result: TrajectoryResult) -> float:
    if result.charge.size == 0:
        return 0.0
    return float(result.charge[0])


def _particle_solid_volume(radius: float) -> float:
    return float((4.0 / 3.0) * np.pi * float(radius) ** 3)


__all__ = ["SurfaceAccumulation", "accumulate_surface_impacts"]
