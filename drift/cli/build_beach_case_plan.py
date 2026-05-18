from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from drift.io.field_snapshot import FieldSnapshot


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
    representative_indices = _select_representatives(features, priority, n_reps)
    distances = _pairwise_distances(features, features[representative_indices])
    assignment_rows = _assignment_rows(
        distances=distances,
        representative_indices=representative_indices,
        neighbors=max_neighbors,
        sigma=sigma,
    )

    plan = Path(output_path)
    assignment = Path(assignment_path) if assignment_path is not None else plan.with_name("release_kernel_assignment.csv")
    plan.parent.mkdir(parents=True, exist_ok=True)
    assignment.parent.mkdir(parents=True, exist_ok=True)

    assignment_stats = _assignment_stats(assignment_rows, n_reps)
    with plan.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(PLAN_HEADER)
        for case_id, face in enumerate(representative_indices):
            row = rows[int(face)]
            count, weight_sum, max_distance = assignment_stats[case_id]
            writer.writerow(
                [
                    case_id,
                    int(face),
                    int(face),
                    _float(row["x"]),
                    _float(row["y"]),
                    _float(row["z"]),
                    _float(row["nx"]),
                    _float(row["ny"]),
                    _float(row["nz"]),
                    _float(row["face_area"]),
                    _float(row["phi"]),
                    _float(row["Ex"]),
                    _float(row["Ey"]),
                    _float(row["Ez"]),
                    _float(row["E_normal"]),
                    _float(row["E_tangent"]),
                    _float(row["surface_phi"]),
                    _float(row["surface_charge_density"]),
                    int(row["illumination_flag"]),
                    _float(row["solar_incidence_angle"]),
                    _float(priority[int(face)]),
                    int(count),
                    _float(weight_sum),
                    _float(max_distance),
                ]
            )

    with assignment.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(ASSIGNMENT_HEADER)
        for row in assignment_rows:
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


def _read_current_summary(path: str | None) -> dict[int, dict[str, float]]:
    if path is None or str(path).strip() == "":
        return {}
    current_path = Path(path)
    if not current_path.exists():
        return {}
    groups: dict[int, dict[str, list[float]]] = {}
    with current_path.open("r", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None:
            return {}
        for row in reader:
            if row.get("target_kind", "surface") not in {"", "surface"}:
                continue
            face_text = row.get("target_id") or row.get("face_id") or row.get("node")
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


def _select_representatives(features: np.ndarray, priority: np.ndarray, count: int) -> np.ndarray:
    n_faces = features.shape[0]
    selected: list[int] = []
    priority_norm = _normalize_priority(priority)
    first = int(np.argmax(priority_norm))
    selected.append(first)
    min_distance = _distance_to(features, features[first])
    while len(selected) < count:
        score = min_distance * (0.25 + 0.75 * priority_norm)
        score[selected] = -1.0
        candidate = int(np.argmax(score))
        if score[candidate] <= 0.0:
            remaining = [idx for idx in np.argsort(priority_norm)[::-1] if int(idx) not in selected]
            candidate = int(remaining[0])
        selected.append(candidate)
        min_distance = np.minimum(min_distance, _distance_to(features, features[candidate]))
    return np.asarray(selected, dtype=np.int64)


def _assignment_rows(
    *,
    distances: np.ndarray,
    representative_indices: np.ndarray,
    neighbors: int,
    sigma: float | None,
) -> list[dict[str, float]]:
    rows: list[dict[str, float]] = []
    finite = distances[np.isfinite(distances)]
    if sigma is None or float(sigma) <= 0.0:
        positive = finite[finite > 0.0]
        scale = float(np.median(positive)) if positive.size else 0.0
    else:
        scale = float(sigma)
    for face in range(distances.shape[0]):
        order = np.argsort(distances[face])[:neighbors]
        local_distances = distances[face, order]
        if scale > 0.0:
            raw_weights = np.exp(-((local_distances / scale) ** 2))
            total = float(np.sum(raw_weights))
            weights = raw_weights / total if total > 0.0 else np.eye(1, neighbors, 0).ravel()
        else:
            weights = np.zeros(order.size, dtype=np.float64)
            weights[0] = 1.0
        for rank, rep_slot in enumerate(order):
            rows.append(
                {
                    "face_id": float(face),
                    "case_id": float(rep_slot),
                    "representative_face": float(representative_indices[int(rep_slot)]),
                    "rank": float(rank),
                    "distance": float(local_distances[rank]),
                    "weight": float(weights[rank]),
                }
            )
    return rows


def _assignment_stats(rows: list[dict[str, float]], representative_count: int) -> dict[int, tuple[int, float, float]]:
    stats: dict[int, list[float]] = {case_id: [0.0, 0.0, 0.0] for case_id in range(representative_count)}
    for row in rows:
        if int(row["rank"]) != 0:
            continue
        case_id = int(row["case_id"])
        stats[case_id][0] += 1.0
        stats[case_id][1] += float(row["weight"])
        stats[case_id][2] = max(stats[case_id][2], float(row["distance"]))
    return {case_id: (int(values[0]), values[1], values[2]) for case_id, values in stats.items()}


def _pairwise_distances(left: np.ndarray, right: np.ndarray) -> np.ndarray:
    diff = left[:, None, :] - right[None, :, :]
    return np.sqrt(np.sum(diff * diff, axis=2))


def _distance_to(features: np.ndarray, vector: np.ndarray) -> np.ndarray:
    diff = features - vector[None, :]
    return np.sqrt(np.sum(diff * diff, axis=1))


def _standardize(values: np.ndarray) -> np.ndarray:
    clean = np.nan_to_num(values, nan=0.0, posinf=0.0, neginf=0.0)
    center = np.mean(clean, axis=0)
    scale = np.std(clean, axis=0)
    scale[scale <= 0.0] = 1.0
    return (clean - center[None, :]) / scale[None, :]


def _normalize_priority(priority: np.ndarray) -> np.ndarray:
    clean = np.nan_to_num(priority, nan=0.0, posinf=0.0, neginf=0.0)
    if clean.size == 0:
        return clean
    minimum = float(np.min(clean))
    maximum = float(np.max(clean))
    if maximum <= minimum:
        return np.ones_like(clean)
    return (clean - minimum) / (maximum - minimum)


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
