from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import h5py
import numpy as np

from drift.io.field_snapshot import FieldSnapshot
from drift.prepare.csv_table import read_csv_rows
from drift.prepare.representatives import select_priority_farthest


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
    velocity_features = _read_axisymmetric_velocity_features(
        velocity_distribution_path,
        face_count=surface.nfaces,
        radial_bins=velocity_radial_bins,
    )
    if feature_weight is None:
        resolved_feature_weight = 0.25 if velocity_features is not None else 1.0
    else:
        resolved_feature_weight = float(feature_weight)
    resolved_velocity_weight = 1.0 if velocity_weight is None else float(velocity_weight)
    representative_indices = _select_representatives(
        features,
        priority,
        n_reps,
        velocity_features=velocity_features,
        feature_weight=resolved_feature_weight,
        velocity_weight=resolved_velocity_weight,
        velocity_metric=velocity_distance_metric,
    )
    assignment_rows = _assignment_rows_chunked(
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

    assignment_stats = _assignment_stats(assignment_rows, n_reps)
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


def _read_axisymmetric_velocity_features(
    path: str | None,
    *,
    face_count: int,
    radial_bins: int | None,
) -> np.ndarray | None:
    if path is None or str(path).strip() == "":
        return None
    velocity_path = Path(path)
    if not velocity_path.exists():
        raise FileNotFoundError(f"surface velocity distribution not found: {velocity_path}")

    with h5py.File(velocity_path, "r") as handle:
        group = handle["surface_velocity_distribution"] if "surface_velocity_distribution" in handle else handle
        if "axisymmetric_pdf" in group:
            pdf = np.asarray(group["axisymmetric_pdf"], dtype=np.float64)
        elif "pdf" in group:
            pdf = _axisymmetrize_pdf(np.asarray(group["pdf"], dtype=np.float64), group, radial_bins)
        else:
            raise KeyError("surface velocity distribution requires pdf or axisymmetric_pdf")
        face_id = (
            np.asarray(group["face_id"], dtype=np.int64)
            if "face_id" in group
            else np.arange(pdf.shape[0], dtype=np.int64)
        )
    if pdf.shape[0] != face_id.size:
        raise ValueError("surface velocity distribution face_id length must match pdf first dimension")
    if np.any(face_id < 0) or np.any(face_id >= face_count):
        raise ValueError("surface velocity distribution face_id is outside the field surface face range")
    features = np.zeros((face_count, int(np.prod(pdf.shape[1:]))), dtype=np.float64)
    seen = np.zeros(face_count, dtype=bool)
    flat = pdf.reshape(pdf.shape[0], -1)
    for row, face in enumerate(face_id):
        features[int(face)] = flat[row]
        seen[int(face)] = True
    if not np.all(seen):
        missing = np.where(~seen)[0]
        raise ValueError(f"surface velocity distribution is missing {missing.size} face(s), first={int(missing[0])}")
    return _normalize_pdf_rows(features)


def _axisymmetrize_pdf(pdf: np.ndarray, group: object, radial_bins: int | None) -> np.ndarray:
    if pdf.ndim == 2:
        return pdf
    if pdf.ndim == 3:
        return pdf
    if pdf.ndim != 4:
        raise ValueError("velocity pdf must have shape (face, bin...), with 2 to 4 dimensions")
    coordinate = str(group.attrs.get("coordinate_system", "")).lower()
    has_phi_axis = any(name in group for name in ("phi_bin_edges", "azimuth_bin_edges"))
    if "polar" in coordinate or "phi" in coordinate or has_phi_axis:
        return np.sum(pdf, axis=-1)
    return _cartesian_tangent_pdf_to_axisymmetric(pdf, group, radial_bins)


def _cartesian_tangent_pdf_to_axisymmetric(pdf: np.ndarray, group: object, radial_bins: int | None) -> np.ndarray:
    _, _, n_t1, n_t2 = pdf.shape
    t1 = _bin_centers_from_group(group, ("vt1_bin_edges", "v_t1_bin_edges", "tangent1_bin_edges"), n_t1)
    t2 = _bin_centers_from_group(group, ("vt2_bin_edges", "v_t2_bin_edges", "tangent2_bin_edges"), n_t2)
    radius = np.sqrt(t1[:, None] ** 2 + t2[None, :] ** 2)
    bin_count = int(radial_bins) if radial_bins is not None and int(radial_bins) > 0 else max(1, min(n_t1, n_t2))
    upper = float(np.max(radius))
    if upper <= 0.0:
        edges = np.linspace(0.0, 1.0, bin_count + 1)
    else:
        edges = np.linspace(0.0, np.nextafter(upper, np.inf), bin_count + 1)
    output = np.zeros((pdf.shape[0], pdf.shape[1], bin_count), dtype=np.float64)
    flat_pdf = pdf.reshape(pdf.shape[0], pdf.shape[1], n_t1 * n_t2)
    flat_radius = radius.reshape(n_t1 * n_t2)
    for bin_index in range(bin_count):
        mask = (flat_radius >= edges[bin_index]) & (flat_radius < edges[bin_index + 1])
        if np.any(mask):
            output[:, :, bin_index] = np.sum(flat_pdf[:, :, mask], axis=2)
    return output


def _bin_centers_from_group(group: object, names: tuple[str, ...], count: int) -> np.ndarray:
    for name in names:
        if name in group:
            edges = np.asarray(group[name], dtype=np.float64)
            if edges.shape == (count + 1,):
                return 0.5 * (edges[:-1] + edges[1:])
            if edges.shape == (count,):
                return edges
            raise ValueError(f"{name} must have length {count} or {count + 1}")
    return np.arange(count, dtype=np.float64) - 0.5 * (count - 1)


def _normalize_pdf_rows(values: np.ndarray) -> np.ndarray:
    clean = np.nan_to_num(values, nan=0.0, posinf=0.0, neginf=0.0)
    clean = np.maximum(clean, 0.0)
    total = np.sum(clean, axis=1)
    if np.any(total <= 0.0):
        bad = int(np.where(total <= 0.0)[0][0])
        raise ValueError(f"velocity distribution for face {bad} has zero probability mass")
    return clean / total[:, None]


def _select_representatives(
    features: np.ndarray,
    priority: np.ndarray,
    count: int,
    *,
    velocity_features: np.ndarray | None,
    feature_weight: float,
    velocity_weight: float,
    velocity_metric: str,
) -> np.ndarray:
    return select_priority_farthest(
        total=features.shape[0],
        count=count,
        priority=priority,
        distance_to=lambda index: _combined_distance_to(
            features,
            features[int(index)],
            velocity_features=velocity_features,
            velocity_vector=None if velocity_features is None else velocity_features[int(index)],
            feature_weight=feature_weight,
            velocity_weight=velocity_weight,
            velocity_metric=velocity_metric,
        ),
    )


def _assignment_rows_chunked(
    *,
    features: np.ndarray,
    representative_indices: np.ndarray,
    velocity_features: np.ndarray | None,
    feature_weight: float,
    velocity_weight: float,
    velocity_metric: str,
    neighbors: int,
    sigma: float | None,
) -> list[dict[str, float]]:
    face_count = features.shape[0]
    neighbor_count = max(1, min(int(neighbors), representative_indices.size))
    top_indices = np.zeros((face_count, neighbor_count), dtype=np.int64)
    top_distances = np.zeros((face_count, neighbor_count), dtype=np.float64)
    rep_features = features[representative_indices]
    rep_velocity = None if velocity_features is None else velocity_features[representative_indices]
    chunk_size = 1024
    for start in range(0, face_count, chunk_size):
        stop = min(start + chunk_size, face_count)
        distances = _combined_pairwise_distances(
            features[start:stop],
            rep_features,
            left_velocity=None if velocity_features is None else velocity_features[start:stop],
            right_velocity=rep_velocity,
            feature_weight=feature_weight,
            velocity_weight=velocity_weight,
            velocity_metric=velocity_metric,
        )
        if neighbor_count < distances.shape[1]:
            order = np.argpartition(distances, neighbor_count - 1, axis=1)[:, :neighbor_count]
        else:
            order = np.tile(np.arange(distances.shape[1], dtype=np.int64), (distances.shape[0], 1))
        local = np.take_along_axis(distances, order, axis=1)
        sort_order = np.argsort(local, axis=1)
        order = np.take_along_axis(order, sort_order, axis=1)
        local = np.take_along_axis(local, sort_order, axis=1)
        top_indices[start:stop] = order
        top_distances[start:stop] = local

    if sigma is None or float(sigma) <= 0.0:
        finite = top_distances[np.isfinite(top_distances)]
        positive = finite[finite > 0.0]
        scale = float(np.median(positive)) if positive.size else 0.0
    else:
        scale = float(sigma)
    rows: list[dict[str, float]] = []
    for face in range(face_count):
        order = top_indices[face]
        local_distances = top_distances[face]
        if scale > 0.0:
            raw_weights = np.exp(-((local_distances / scale) ** 2))
            total = float(np.sum(raw_weights))
            weights = raw_weights / total if total > 0.0 else np.eye(1, neighbor_count, 0).ravel()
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


def _combined_pairwise_distances(
    left_features: np.ndarray,
    right_features: np.ndarray,
    *,
    left_velocity: np.ndarray | None,
    right_velocity: np.ndarray | None,
    feature_weight: float,
    velocity_weight: float,
    velocity_metric: str,
) -> np.ndarray:
    parts: list[np.ndarray] = []
    if feature_weight > 0.0:
        diff = left_features[:, None, :] - right_features[None, :, :]
        parts.append((feature_weight * np.sqrt(np.sum(diff * diff, axis=2))) ** 2)
    if left_velocity is not None and right_velocity is not None and velocity_weight > 0.0:
        parts.append(
            (velocity_weight * _distribution_pairwise_distances(left_velocity, right_velocity, velocity_metric)) ** 2
        )
    return _root_sum_square_distance_parts(parts, shape=(left_features.shape[0], right_features.shape[0]))


def _combined_distance_to(
    features: np.ndarray,
    vector: np.ndarray,
    *,
    velocity_features: np.ndarray | None,
    velocity_vector: np.ndarray | None,
    feature_weight: float,
    velocity_weight: float,
    velocity_metric: str,
) -> np.ndarray:
    parts: list[np.ndarray] = []
    if feature_weight > 0.0:
        diff = features - vector[None, :]
        parts.append((feature_weight * np.sqrt(np.sum(diff * diff, axis=1))) ** 2)
    if velocity_features is not None and velocity_vector is not None and velocity_weight > 0.0:
        parts.append(
            (velocity_weight * _distribution_distance_to(velocity_features, velocity_vector, velocity_metric)) ** 2
        )
    return _root_sum_square_distance_parts(parts, shape=(features.shape[0],))


def _root_sum_square_distance_parts(parts: list[np.ndarray], *, shape: tuple[int, ...]) -> np.ndarray:
    if not parts:
        return np.zeros(shape, dtype=np.float64)
    total = np.zeros(shape, dtype=np.float64)
    for part in parts:
        total += part
    return np.sqrt(total)


def _distribution_pairwise_distances(left: np.ndarray, right: np.ndarray, metric: str) -> np.ndarray:
    return np.vstack([_distribution_distance_to(left, row, metric) for row in right]).T


def _distribution_distance_to(values: np.ndarray, vector: np.ndarray, metric: str) -> np.ndarray:
    name = str(metric).lower()
    if name == "hellinger":
        diff = np.sqrt(values) - np.sqrt(vector[None, :])
        return np.sqrt(0.5 * np.sum(diff * diff, axis=1))
    if name in {"jensen_shannon", "js"}:
        midpoint = 0.5 * (values + vector[None, :])
        return np.sqrt(0.5 * _kl_divergence(values, midpoint) + 0.5 * _kl_divergence(vector[None, :], midpoint))
    if name in {"l2", "euclidean"}:
        diff = values - vector[None, :]
        return np.sqrt(np.sum(diff * diff, axis=1))
    raise ValueError("velocity distance metric must be hellinger, jensen_shannon, or l2")


def _kl_divergence(left: np.ndarray, right: np.ndarray) -> np.ndarray:
    safe_left = np.where(left > 0.0, left, 1.0)
    safe_right = np.maximum(right, np.finfo(np.float64).tiny)
    terms = np.where(left > 0.0, left * np.log(safe_left / safe_right), 0.0)
    return np.sum(terms, axis=1)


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
