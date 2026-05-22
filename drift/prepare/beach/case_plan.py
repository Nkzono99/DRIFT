from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from drift.io.field_snapshot import FieldSnapshot

from .assignment import (
    beach_assignment_stats,
    build_beach_assignment_rows,
    select_beach_representatives,
)
from .features import surface_feature_matrix
from .plan_io import ASSIGNMENT_HEADER
from .plan_io import PLAN_HEADER
from .plan_io import write_assignment_csv
from .plan_io import write_plan_csv
from .velocity_features import read_axisymmetric_velocity_features


@dataclass(frozen=True)
class BeachCasePlanSummary:
    representative_count: int
    face_count: int
    plan_path: Path
    assignment_path: Path


def build_beach_case_plan(
    *,
    field_path: str,
    output_path: str,
    assignment_path: str | None = None,
    representative_count: int,
    currents_path: str | None = None,
    velocity_distribution_path: str | None = None,
    velocity_distance_metric: str = "hellinger",
    velocity_weight: float | None = None,
    feature_weight: float | None = None,
    velocity_radial_bins: int | None = None,
    neighbors: int = 3,
    sigma: float | None = None,
) -> BeachCasePlanSummary:
    field = FieldSnapshot.read(field_path)
    surface = field.surface
    if surface.nfaces == 0:
        raise ValueError("field_snapshot surface is required to build BEACH case plan")
    requested = int(representative_count)
    if requested <= 0:
        raise ValueError("representative_count must be positive")
    n_reps = min(requested, surface.nfaces)
    max_neighbors = max(1, min(int(neighbors), n_reps))

    features, rows, priority = surface_feature_matrix(field, currents_path)
    velocity_features = read_axisymmetric_velocity_features(
        velocity_distribution_path,
        face_count=surface.nfaces,
        radial_bins=velocity_radial_bins,
    )
    if feature_weight is None:
        resolved_feature_weight = 0.25 if velocity_features is not None else 1.0
    else:
        resolved_feature_weight = float(feature_weight)
    resolved_velocity_weight = 1.0 if velocity_weight is None else float(velocity_weight)
    representative_indices = select_beach_representatives(
        features,
        priority,
        n_reps,
        velocity_features=velocity_features,
        feature_weight=resolved_feature_weight,
        velocity_weight=resolved_velocity_weight,
        velocity_metric=velocity_distance_metric,
    )
    assignment_rows = build_beach_assignment_rows(
        features=features,
        representative_indices=representative_indices,
        velocity_features=velocity_features,
        feature_weight=resolved_feature_weight,
        velocity_weight=resolved_velocity_weight,
        velocity_metric=velocity_distance_metric,
        neighbors=max_neighbors,
        sigma=sigma,
    )

    plan = Path(output_path)
    assignment = Path(assignment_path) if assignment_path is not None else plan.with_name("release_kernel_assignment.csv")
    plan.parent.mkdir(parents=True, exist_ok=True)
    assignment.parent.mkdir(parents=True, exist_ok=True)

    assignment_stats = beach_assignment_stats(assignment_rows, n_reps)
    write_plan_csv(
        plan,
        representative_indices=representative_indices,
        rows=rows,
        priority=priority,
        assignment_stats=assignment_stats,
    )
    write_assignment_csv(assignment, assignment_rows)

    return BeachCasePlanSummary(
        representative_count=n_reps,
        face_count=surface.nfaces,
        plan_path=plan,
        assignment_path=assignment,
    )


def main(args: Any) -> int:
    summary = build_beach_case_plan(
        field_path=args.field,
        output_path=args.output,
        assignment_path=args.assignment,
        representative_count=args.representative_count,
        currents_path=args.currents,
        velocity_distribution_path=args.velocity_distribution,
        velocity_distance_metric=args.velocity_distance_metric,
        velocity_weight=args.velocity_weight,
        feature_weight=args.feature_weight,
        velocity_radial_bins=args.velocity_radial_bins,
        neighbors=args.neighbors,
        sigma=args.sigma,
    )
    print(f"wrote {summary.plan_path}")
    print(f"wrote {summary.assignment_path}")
    return 0


__all__ = [
    "ASSIGNMENT_HEADER",
    "PLAN_HEADER",
    "BeachCasePlanSummary",
    "build_beach_case_plan",
    "main",
]
