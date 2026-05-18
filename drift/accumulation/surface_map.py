from __future__ import annotations

from dataclasses import dataclass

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


def accumulate_surface_impacts(
    results: list[TrajectoryResult],
    *,
    surface: SurfaceMesh,
    size_bins: np.ndarray,
) -> SurfaceAccumulation:
    nfaces = surface.nfaces
    nsize = int(size_bins.size)
    impact_weight = np.zeros((nfaces, nsize), dtype=np.float64)
    speed_weight = np.zeros((nfaces, nsize), dtype=np.float64)
    charge_weight = np.zeros((nfaces, nsize), dtype=np.float64)
    source_to_sink = np.zeros((nfaces, nfaces), dtype=np.float64)

    size_lookup = {int(value): index for index, value in enumerate(size_bins)}

    for result in results:
        if result.status != STATUS_STUCK or result.impact is None:
            continue
        sink = int(result.impact.face)
        if sink < 0 or sink >= nfaces:
            continue
        size_index = size_lookup.get(int(result.size_bin), 0)
        weight = float(result.weight)
        impact_weight[sink, size_index] += weight
        speed_weight[sink, size_index] += weight * float(np.linalg.norm(result.impact.velocity))
        charge_weight[sink, size_index] += weight * float(result.impact.charge)
        source = int(result.source_face)
        if 0 <= source < nfaces:
            source_to_sink[source, sink] += weight

    area = np.where(surface.face_area > 0.0, surface.face_area, 1.0)
    impact_flux = impact_weight / area[:, None]
    sticking_flux = impact_flux.copy()
    mean_velocity = np.divide(speed_weight, impact_weight, out=np.zeros_like(speed_weight), where=impact_weight > 0.0)
    mean_charge = np.divide(charge_weight, impact_weight, out=np.zeros_like(charge_weight), where=impact_weight > 0.0)

    return SurfaceAccumulation(
        impact_flux=impact_flux,
        sticking_flux=sticking_flux,
        mean_impact_velocity=mean_velocity,
        mean_impact_charge=mean_charge,
        source_to_sink_matrix=source_to_sink,
    )


__all__ = ["SurfaceAccumulation", "accumulate_surface_impacts"]
