from __future__ import annotations

import csv
from pathlib import Path

import numpy as np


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


def write_plan_csv(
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


def write_assignment_csv(path: Path, rows: list[dict[str, float]]) -> None:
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


def _float(value: object) -> str:
    return f"{float(value):.16e}"


__all__ = [
    "ASSIGNMENT_HEADER",
    "PLAN_HEADER",
    "write_assignment_csv",
    "write_plan_csv",
]
