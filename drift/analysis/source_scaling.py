from __future__ import annotations

from typing import Any

import numpy as np


LINEAR_DIAGNOSTIC_NAMES = [
    "total_emission_rate",
    "total_impact_rate",
    "total_escape_rate",
    "active_rate",
    "particle_conservation_error",
]

INVARIANT_DIAGNOSTIC_NAMES = [
    "mean_flight_time",
    "mean_flight_distance",
    "mean_charge",
    "mean_velocity",
]

LINEAR_GRID_ACCUMULATION_NAMES = [
    "generated_count",
    "generated_charge",
    "generated_volume",
    "impact_count",
    "impact_charge",
    "impact_volume",
    "impact_speed_moment",
]


def source_scaling_rows(
    scales: float | list[float] | tuple[float, ...] | np.ndarray,
    *,
    diagnostics: dict[str, Any],
    escape_boundaries: np.ndarray,
    flux_totals: dict[str, float],
    grid_accumulation_totals: dict[str, float],
) -> np.ndarray:
    scale_values = _coerce_scales(scales)
    rows: list[tuple[float, str, float, str]] = []
    for scale in scale_values:
        for name in LINEAR_DIAGNOSTIC_NAMES:
            if name in diagnostics:
                value = _as_float(diagnostics[name]) * scale
                rows.append((scale, f"diagnostics/{name}", value, "linear"))
        for name in INVARIANT_DIAGNOSTIC_NAMES:
            if name in diagnostics:
                value = _as_float(diagnostics[name])
                rows.append((scale, f"diagnostics/{name}", value, "invariant"))
        for row in escape_boundaries:
            boundary = str(row["boundary"])
            rows.append((scale, f"diagnostics/escape_boundary_count/{boundary}", float(row["count"]) * scale, "linear"))
            rows.append((scale, f"diagnostics/escape_boundary_charge/{boundary}", float(row["charge"]) * scale, "linear"))
        for quantity, total in flux_totals.items():
            rows.append((scale, f"flux/{quantity}", total * scale, "linear"))
        for name in LINEAR_GRID_ACCUMULATION_NAMES:
            if name in grid_accumulation_totals:
                value = grid_accumulation_totals[name] * scale
                rows.append((scale, f"grid_accumulation/{name}", value, "linear"))
    return np.asarray(
        rows,
        dtype=[
            ("scale", np.float64),
            ("quantity", object),
            ("value", np.float64),
            ("scaling", object),
        ],
    )


def _coerce_scales(scales: float | list[float] | tuple[float, ...] | np.ndarray) -> list[float]:
    array = np.asarray(scales, dtype=np.float64).reshape(-1)
    if array.size == 0:
        raise ValueError("at least one source scale is required")
    return [float(value) for value in array]


def _as_float(value: Any) -> float:
    return float(np.asarray(value, dtype=np.float64))


__all__ = [
    "INVARIANT_DIAGNOSTIC_NAMES",
    "LINEAR_DIAGNOSTIC_NAMES",
    "LINEAR_GRID_ACCUMULATION_NAMES",
    "source_scaling_rows",
]
