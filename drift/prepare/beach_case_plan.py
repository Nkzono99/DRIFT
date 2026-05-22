from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from drift.io.field_snapshot import FieldSnapshot
from drift.prepare.csv_table import read_csv_rows
from drift.prepare.beach_case_assignment import (
    beach_assignment_stats,
    build_beach_assignment_rows,
    select_beach_representatives,
)
from drift.prepare.beach_velocity_features import read_axisymmetric_velocity_features


PLAN_HEADER = [
    "case_id",
    "representative_face",
    "target_id",
    "x",
    "y",
    "z",
    "nx",
    "ny",
    "nz",
    "face_area",
    "phi",
    "Ex",
    "Ey",
    "Ez",
    "E_normal",
    "E_tangent",
    "surface_phi",
    "surface_charge_density",
    "illumination_flag",
    "solar_incidence_angle",
    "priority",
    "assigned_face_count",
    "assignment_weight_sum",
    "nearest_distance_max",
]

ASSIGNMENT_HEADER = [
    "face_id",
    "case_id",
    "representative_face",
    "rank",
    "distance",
    "weight",
]

PLAN_FLOAT_FIELDS = (
    "x",
    "y",
    "z",
    "nx",
    "ny",
    "nz",
    "face_area",
    "phi",
    "Ex",
    "Ey",
    "Ez",
    "E_normal",
    "E_tangent",
    "surface_phi",
    "surface_charge_density",
)

CURRENT_SUMMARY_REQUIRED_COLUMNS = ("target_kind", "target_id")
CURRENT_SUMMARY_ALLOWED_COLUMNS = (
    "node",
    "target_kind",
    "target_id",
    "psi",
    "j_e",
    "j_i",
    "j_photo",
    "j_total",
    "tau_Q",
    "psi_eq",
    "equilibrium_status",
    "statistical_error",
    "job_id",
)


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

    features, rows, priority = _surface_feature_matrix(field, currents_path)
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
    _write_plan_csv(
        plan,
        representative_indices=representative_indices,
        rows=rows,
        priority=priority,
        assignment_stats=assignment_stats,
    )
    _write_assignment_csv(assignment, assignment_rows)

    return BeachCasePlanSummary(
        representative_count=n_reps,
        face_count=surface.nfaces,
        plan_path=plan,
        assignment_path=assignment,
    )


def _surface_feature_matrix(
    field: FieldSnapshot,
    currents_path: str | None,
) -> tuple[np.ndarray, list[dict[str, float]], np.ndarray]:
    surface = field.surface
    current_summary = _read_current_summary(currents_path)
    rows: list[dict[str, float]] = []
    raw_features: list[list[float]] = []
    priority = np.zeros(surface.nfaces, dtype=np.float64)
    for face in range(surface.nfaces):
        center = np.asarray(surface.face_center[face], dtype=np.float64)
        normal = _unit(surface.face_normal[face])
        electric = np.asarray(field.electric_field_at(center), dtype=np.float64)
        e_normal = float(np.dot(electric, normal))
        e_tangent = float(np.linalg.norm(electric - e_normal * normal))
        area = max(float(surface.face_area[face]), 0.0)
        currents = current_summary.get(face, {})
        current_scale = float(currents.get("current_scale", 0.0))
        face_priority = max(area, np.finfo(np.float64).tiny) * (1.0 + current_scale)
        priority[face] = face_priority
        row = {
            "x": float(center[0]),
            "y": float(center[1]),
            "z": float(center[2]),
            "nx": float(normal[0]),
            "ny": float(normal[1]),
            "nz": float(normal[2]),
            "face_area": area,
            "phi": float(field.phi_at(center)),
            "Ex": float(electric[0]),
            "Ey": float(electric[1]),
            "Ez": float(electric[2]),
            "E_normal": e_normal,
            "E_tangent": e_tangent,
            "surface_phi": float(surface.surface_phi[face]),
            "surface_charge_density": float(surface.surface_charge_density[face]),
            "illumination_flag": float(surface.illumination_flag[face]),
            "solar_incidence_angle": float(surface.solar_incidence_angle[face]),
            "current_scale": current_scale,
            "psi_eq": float(currents.get("psi_eq", 0.0)),
            "tau_Q": float(currents.get("tau_Q", 0.0)),
            "statistical_error": float(currents.get("statistical_error", 0.0)),
        }
        rows.append(row)
        raw_features.append(
            [
                row["phi"],
                row["E_normal"],
                row["E_tangent"],
                row["surface_phi"],
                row["surface_charge_density"],
                row["illumination_flag"],
                row["solar_incidence_angle"],
                np.log1p(row["face_area"]),
                row["nx"],
                row["ny"],
                row["nz"],
                row["current_scale"],
                row["psi_eq"],
                row["tau_Q"],
                row["statistical_error"],
            ]
        )
    features = _standardize(np.asarray(raw_features, dtype=np.float64))
    return features, rows, priority


def _write_plan_csv(
    path: Path,
    *,
    representative_indices: np.ndarray,
    rows: list[dict[str, float]],
    priority: np.ndarray,
    assignment_stats: dict[int, tuple[int, float, float]],
) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(PLAN_HEADER)
        for case_id, face in enumerate(representative_indices):
            writer.writerow(_plan_csv_row(case_id, int(face), rows[int(face)], priority, assignment_stats[case_id]))


def _write_assignment_csv(path: Path, rows: list[dict[str, float]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(ASSIGNMENT_HEADER)
        for row in rows:
            writer.writerow(
                [
                    int(row["face_id"]),
                    int(row["case_id"]),
                    int(row["representative_face"]),
                    int(row["rank"]),
                    _float(row["distance"]),
                    _float(row["weight"]),
                ]
            )


def _plan_csv_row(
    case_id: int,
    face: int,
    row: dict[str, float],
    priority: np.ndarray,
    stats: tuple[int, float, float],
) -> list[object]:
    count, weight_sum, max_distance = stats
    return [
        int(case_id),
        int(face),
        int(face),
        *[_float(row[name]) for name in PLAN_FLOAT_FIELDS],
        int(row["illumination_flag"]),
        _float(row["solar_incidence_angle"]),
        _float(priority[int(face)]),
        int(count),
        _float(weight_sum),
        _float(max_distance),
    ]


def _read_current_summary(path: str | None) -> dict[int, dict[str, float]]:
    if path is None or str(path).strip() == "":
        return {}
    current_path = Path(path)
    if not current_path.exists():
        return {}
    groups: dict[int, dict[str, list[float]]] = {}
    rows = read_csv_rows(
        current_path,
        label="surface current summary",
        required=CURRENT_SUMMARY_REQUIRED_COLUMNS,
        allowed=CURRENT_SUMMARY_ALLOWED_COLUMNS,
        require_rows=False,
    )
    for row in rows:
        if row.get("target_kind", "surface") not in {"", "surface"}:
            continue
        face_text = row.get("target_id")
        if face_text is None or str(face_text).strip() == "":
            continue
        try:
            face = int(float(face_text))
        except ValueError:
            continue
        bucket = groups.setdefault(
            face,
            {
                "j_e": [],
                "j_i": [],
                "psi_eq": [],
                "tau_Q": [],
                "statistical_error": [],
            },
        )
        for key in bucket:
            value = _optional_float(row.get(key))
            if value is not None and np.isfinite(value):
                bucket[key].append(float(value))

    summary: dict[int, dict[str, float]] = {}
    for face, values in groups.items():
        j_e = np.asarray(values["j_e"], dtype=np.float64)
        j_i = np.asarray(values["j_i"], dtype=np.float64)
        current_scale = 0.0
        if j_e.size or j_i.size:
            current_scale = _mean_abs_or_zero(j_e) + _mean_abs_or_zero(j_i)
        summary[face] = {
            "current_scale": current_scale,
            "psi_eq": _mean_or_zero(values["psi_eq"]),
            "tau_Q": _mean_or_zero(values["tau_Q"]),
            "statistical_error": _mean_or_zero(values["statistical_error"]),
        }
    return summary


def _standardize(values: np.ndarray) -> np.ndarray:
    clean = np.nan_to_num(values, nan=0.0, posinf=0.0, neginf=0.0)
    center = np.mean(clean, axis=0)
    scale = np.std(clean, axis=0)
    scale[scale <= 0.0] = 1.0
    return (clean - center[None, :]) / scale[None, :]


def _unit(vector: np.ndarray) -> np.ndarray:
    values = np.asarray(vector, dtype=np.float64)
    norm = float(np.linalg.norm(values))
    if norm <= 0.0:
        return np.array([0.0, 0.0, 1.0], dtype=np.float64)
    return values / norm


def _optional_float(value: object) -> float | None:
    if value is None or str(value).strip() == "":
        return None
    try:
        return float(value)
    except ValueError:
        return None


def _mean_or_zero(values: list[float]) -> float:
    if not values:
        return 0.0
    return float(np.mean(np.asarray(values, dtype=np.float64)))


def _mean_abs_or_zero(values: np.ndarray) -> float:
    if values.size == 0:
        return 0.0
    return float(np.mean(np.abs(values)))


def _float(value: object) -> str:
    return f"{float(value):.16e}"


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
