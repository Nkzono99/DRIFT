from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from drift.prepare.config_values import optional_float
from drift.prepare.config_values import optional_int


@dataclass(frozen=True)
class ResolvedBeachSettings:
    representative_count: int | None
    assignment_neighbors: int
    assignment_sigma: float | None
    velocity_metric: str
    velocity_weight: float | None
    feature_weight: float | None
    velocity_radial_bins: int | None
    command_template: str | None
    workdir: str | None


def resolve_beach_settings(
    *,
    beach_cases: dict[str, Any],
    representative_count: int | None,
    command_template: str | None,
    workdir: str | None,
) -> ResolvedBeachSettings:
    if representative_count is None:
        representative_count = optional_int(beach_cases.get("representative_count"))
    assignment_neighbors = optional_int(beach_cases.get("assignment_neighbors"))
    if assignment_neighbors is None:
        assignment_neighbors = 3
    if command_template is None and beach_cases.get("command_template") is not None:
        command_template = str(beach_cases.get("command_template"))
    if workdir is None and beach_cases.get("workdir") is not None:
        workdir = str(beach_cases.get("workdir"))
    return ResolvedBeachSettings(
        representative_count=representative_count,
        assignment_neighbors=assignment_neighbors,
        assignment_sigma=optional_float(beach_cases.get("assignment_sigma")),
        velocity_metric=str(beach_cases.get("velocity_distance_metric", "hellinger")),
        velocity_weight=optional_float(beach_cases.get("velocity_weight")),
        feature_weight=optional_float(beach_cases.get("feature_weight")),
        velocity_radial_bins=optional_int(beach_cases.get("velocity_radial_bins")),
        command_template=command_template,
        workdir=workdir,
    )


__all__ = ["ResolvedBeachSettings", "resolve_beach_settings"]
