from __future__ import annotations

from pathlib import Path

import numpy as np

from drift.io.field_snapshot import FieldSnapshot
from drift.prepare.csv_table import read_csv_rows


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
    "solver_status",
    "statistical_error",
    "job_id",
)


def surface_feature_matrix(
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


__all__ = [
    "CURRENT_SUMMARY_ALLOWED_COLUMNS",
    "CURRENT_SUMMARY_REQUIRED_COLUMNS",
    "surface_feature_matrix",
]
