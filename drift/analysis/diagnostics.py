from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

from drift.io.field_snapshot import FieldSnapshot
from drift.trajectory.integrator import STATUS_ESCAPED, STATUS_STUCK, STATUS_TERMINATED, TrajectoryResult


@dataclass(frozen=True)
class RunDiagnostics:
    total_emission_rate: float
    total_impact_rate: float
    total_escape_rate: float
    active_rate: float
    particle_conservation_error: float
    mean_flight_time: float
    mean_flight_distance: float
    mean_charge: float
    mean_velocity: float
    escape_boundary_count: np.ndarray
    escape_boundary_charge: np.ndarray


ESCAPE_BOUNDARY_NAMES = np.asarray(
    ["x_min", "x_max", "y_min", "y_max", "z_min", "z_max", "unknown"],
    dtype=object,
)


def compute_diagnostics(results: list[TrajectoryResult], *, field: Optional[FieldSnapshot] = None) -> RunDiagnostics:
    if not results:
        return RunDiagnostics(
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            np.zeros(ESCAPE_BOUNDARY_NAMES.size, dtype=np.float64),
            np.zeros(ESCAPE_BOUNDARY_NAMES.size, dtype=np.float64),
        )

    weights = np.asarray([result.weight for result in results], dtype=np.float64)
    total = float(np.sum(weights))
    impact = float(sum(result.weight for result in results if result.status == STATUS_STUCK))
    escaped = float(sum(result.weight for result in results if result.status == STATUS_ESCAPED))
    active = float(sum(result.weight for result in results if result.status == STATUS_TERMINATED))
    conservation = total - impact - escaped - active

    flight_time = np.asarray([result.flight_time for result in results], dtype=np.float64)
    flight_distance = np.asarray([result.flight_distance for result in results], dtype=np.float64)
    final_charge = np.asarray([result.charge[-1] if result.charge.size else 0.0 for result in results], dtype=np.float64)
    final_speed = np.asarray(
        [np.linalg.norm(result.velocity[-1]) if result.velocity.size else 0.0 for result in results],
        dtype=np.float64,
    )
    escape_boundary_count = np.zeros(ESCAPE_BOUNDARY_NAMES.size, dtype=np.float64)
    escape_boundary_charge = np.zeros(ESCAPE_BOUNDARY_NAMES.size, dtype=np.float64)
    for result in results:
        if result.status != STATUS_ESCAPED:
            continue
        boundary = _escape_boundary_index(result, field)
        escape_boundary_count[boundary] += float(result.weight)
        charge = float(result.charge[-1]) if result.charge.size else 0.0
        escape_boundary_charge[boundary] += float(result.weight) * charge

    return RunDiagnostics(
        total_emission_rate=total,
        total_impact_rate=impact,
        total_escape_rate=escaped,
        active_rate=active,
        particle_conservation_error=conservation,
        mean_flight_time=float(np.average(flight_time, weights=weights)),
        mean_flight_distance=float(np.average(flight_distance, weights=weights)),
        mean_charge=float(np.average(final_charge, weights=weights)),
        mean_velocity=float(np.average(final_speed, weights=weights)),
        escape_boundary_count=escape_boundary_count,
        escape_boundary_charge=escape_boundary_charge,
    )


def _escape_boundary_index(result: TrajectoryResult, field: Optional[FieldSnapshot]) -> int:
    if field is None or result.position.size == 0:
        return 6
    position = result.position[-1]
    lower, upper = field.bounds
    span = np.maximum(upper - lower, np.finfo(np.float64).tiny)
    violations = np.array(
        [
            (lower[0] - position[0]) / span[0],
            (position[0] - upper[0]) / span[0],
            (lower[1] - position[1]) / span[1],
            (position[1] - upper[1]) / span[1],
            (lower[2] - position[2]) / span[2],
            (position[2] - upper[2]) / span[2],
        ],
        dtype=np.float64,
    )
    if np.max(violations) <= 0.0:
        return 6
    return int(np.argmax(violations))


__all__ = ["ESCAPE_BOUNDARY_NAMES", "RunDiagnostics", "compute_diagnostics"]
