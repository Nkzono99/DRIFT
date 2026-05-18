from __future__ import annotations

from dataclasses import dataclass

import numpy as np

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


def compute_diagnostics(results: list[TrajectoryResult]) -> RunDiagnostics:
    if not results:
        return RunDiagnostics(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)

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
    )


__all__ = ["RunDiagnostics", "compute_diagnostics"]
