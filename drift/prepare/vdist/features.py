from __future__ import annotations

import numpy as np

from drift.io.field_snapshot import FieldSnapshot


def grid_features_for_target_ids(field: FieldSnapshot, target_ids: np.ndarray) -> np.ndarray:
    ids = np.asarray(target_ids, dtype=np.int64)
    nx, ny, _nz = field.shape
    i = ids % nx
    j = (ids // nx) % ny
    k = ids // (nx * ny)
    position = np.column_stack([field.x[i], field.y[j], field.z[k]])
    electric = field.electric_field_at_many(position)
    ex = electric[:, 0]
    ey = electric[:, 1]
    ez = electric[:, 2]
    e_abs = np.sqrt(ex * ex + ey * ey + ez * ez)
    rho = _optional_grid_values(field.space_charge_density, i, j, k)
    acc = _optional_grid_values(field.accumulated_charge_density, i, j, k)
    return np.column_stack(
        [
            field.x[i],
            field.y[j],
            field.z[k],
            field.phi[i, j, k],
            ex,
            ey,
            ez,
            e_abs,
            rho + acc,
        ]
    ).astype(np.float64, copy=False)


def surface_features_for_target_ids(field: FieldSnapshot, target_ids: np.ndarray) -> np.ndarray:
    ids = np.asarray(target_ids, dtype=np.int64)
    surface = field.surface
    centers = np.asarray(surface.face_center[ids], dtype=np.float64)
    normals = unit_rows(np.asarray(surface.face_normal[ids], dtype=np.float64))
    electric = field.electric_field_at_many(centers)
    e_normal = np.sum(electric * normals, axis=1)
    e_abs = np.sqrt(np.sum(electric * electric, axis=1))
    e_tangent = np.sqrt(np.maximum(e_abs * e_abs - e_normal * e_normal, 0.0))
    phi = field.phi_at_many(centers)
    area = np.asarray(surface.face_area[ids], dtype=np.float64)
    return np.column_stack(
        [
            centers[:, 0],
            centers[:, 1],
            centers[:, 2],
            normals[:, 0],
            normals[:, 1],
            normals[:, 2],
            phi,
            e_normal,
            e_tangent,
            np.asarray(surface.surface_phi[ids], dtype=np.float64),
            np.asarray(surface.surface_charge_density[ids], dtype=np.float64),
            np.asarray(surface.illumination_flag[ids], dtype=np.float64),
            np.asarray(surface.solar_incidence_angle[ids], dtype=np.float64),
            np.log1p(np.maximum(area, 0.0)),
        ]
    ).astype(np.float64, copy=False)


def unit_rows(values: np.ndarray) -> np.ndarray:
    norm = np.linalg.norm(values, axis=1)
    safe = np.where(norm > 0.0, norm, 1.0)
    return values / safe[:, None]


def _optional_grid_values(values: np.ndarray | None, i: np.ndarray, j: np.ndarray, k: np.ndarray) -> np.ndarray:
    if values is None:
        return np.zeros(i.shape, dtype=np.float64)
    return np.asarray(values[i, j, k], dtype=np.float64)


__all__ = [
    "grid_features_for_target_ids",
    "surface_features_for_target_ids",
    "unit_rows",
]
