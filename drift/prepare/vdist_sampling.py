from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from drift.io.charging_lut import ChargingLUT
from drift.io.field_snapshot import FieldSnapshot
from drift.prepare.representatives import FeatureNormalizer, inverse_distance_weights, weighted_rows


def select_grid_target_ids(
    field: FieldSnapshot,
    *,
    max_targets: int | None,
    method: str = "feature_stratified",
) -> np.ndarray:
    total = int(np.prod(field.shape))
    if max_targets is None or int(max_targets) <= 0 or int(max_targets) >= total:
        return np.arange(total, dtype=np.int64)
    requested = max(1, int(max_targets))
    if method not in {"feature_stratified", "all"}:
        raise ValueError("vdist grid selection must be 'feature_stratified' or 'all'")
    if method == "all":
        return np.arange(total, dtype=np.int64)

    candidate_count = min(total, max(4096, min(200000, requested * 32)))
    candidates = np.unique(np.linspace(0, total - 1, candidate_count, dtype=np.int64))
    features = grid_features_for_target_ids(field, candidates)
    normalizer = FeatureNormalizer.from_features(features)
    normalized = normalizer.transform(features)

    selected: set[int] = set()
    for column in range(normalized.shape[1]):
        selected.add(int(candidates[int(np.argmin(normalized[:, column]))]))
        selected.add(int(candidates[int(np.argmax(normalized[:, column]))]))

    weights = np.asarray([1.0, 1.7, -2.3, 3.1, -4.3, 5.9, -6.7, 7.3, -8.1], dtype=np.float64)
    score = normalized @ weights[: normalized.shape[1]]
    order = np.argsort(score)
    slots = np.linspace(0, order.size - 1, requested, dtype=np.int64)
    for slot in slots:
        selected.add(int(candidates[int(order[int(slot)])]))
        if len(selected) >= requested:
            break
    if len(selected) < requested:
        for candidate in candidates:
            selected.add(int(candidate))
            if len(selected) >= requested:
                break
    return np.asarray(sorted(selected)[:requested], dtype=np.int64)


def select_surface_target_ids(
    field: FieldSnapshot,
    *,
    max_targets: int | None,
    method: str = "feature_stratified",
) -> np.ndarray:
    total = int(field.surface.nfaces)
    if max_targets is None or int(max_targets) <= 0 or int(max_targets) >= total:
        return np.arange(total, dtype=np.int64)
    requested = max(1, int(max_targets))
    if method not in {"feature_stratified", "all"}:
        raise ValueError("vdist surface selection must be 'feature_stratified' or 'all'")
    if method == "all":
        return np.arange(total, dtype=np.int64)

    candidate_count = min(total, max(4096, min(200000, requested * 32)))
    candidates = np.unique(np.linspace(0, total - 1, candidate_count, dtype=np.int64))
    features = surface_features_for_target_ids(field, candidates)
    normalizer = FeatureNormalizer.from_features(features)
    normalized = normalizer.transform(features)

    selected: set[int] = set()
    for column in range(normalized.shape[1]):
        selected.add(int(candidates[int(np.argmin(normalized[:, column]))]))
        selected.add(int(candidates[int(np.argmax(normalized[:, column]))]))

    area = np.asarray(field.surface.face_area[candidates], dtype=np.float64)
    area = np.nan_to_num(area, nan=0.0, posinf=0.0, neginf=0.0)
    area_score = area / float(np.max(area)) if area.size and np.max(area) > 0.0 else np.zeros(area.shape)
    base_weights = np.asarray([1.0, 1.7, -2.3, 3.1, -4.3, 5.9, -6.7, 7.3, -8.1, 9.7, -10.3], dtype=np.float64)
    weights = np.resize(base_weights, normalized.shape[1])
    score = normalized @ weights + 0.5 * area_score
    order = np.argsort(score)
    slots = np.linspace(0, order.size - 1, requested, dtype=np.int64)
    for slot in slots:
        selected.add(int(candidates[int(order[int(slot)])]))
        if len(selected) >= requested:
            break
    if len(selected) < requested:
        for candidate in candidates:
            selected.add(int(candidate))
            if len(selected) >= requested:
                break
    return np.asarray(sorted(selected)[:requested], dtype=np.int64)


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
    normals = _unit_rows(np.asarray(surface.face_normal[ids], dtype=np.float64))
    electric = field.electric_field_at_many(centers)
    e_normal = np.sum(electric * normals, axis=1)
    e_abs = np.sqrt(np.sum(electric * electric, axis=1))
    e_tangent = np.sqrt(np.maximum(e_abs * e_abs - e_normal * e_normal, 0.0))
    phi = np.asarray([field.phi_at(center) for center in centers], dtype=np.float64)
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


def interpolate_grid_charging_lut(
    *,
    field_path: str | Path,
    sparse_lut: ChargingLUT,
    target_id: np.ndarray,
    neighbors: int = 4,
    power: float = 2.0,
    chunk_size: int = 8192,
) -> ChargingLUT:
    field = FieldSnapshot.read(field_path)
    total = int(np.prod(field.shape))
    ids = np.asarray(target_id, dtype=np.int64)
    if ids.size == total and np.array_equal(np.sort(ids), np.arange(total, dtype=np.int64)):
        return sparse_lut
    if ids.size != sparse_lut.node_count:
        raise ValueError("target_id count must match sparse charging LUT node count")
    normalizer = FeatureNormalizer.from_features(grid_features_for_target_ids(field, ids))
    representative = normalizer.transform(grid_features_for_target_ids(field, ids))
    tree = cKDTree(representative)
    k = max(1, min(int(neighbors), ids.size))
    shape = (total, sparse_lut.psi_grid.size)
    j_e = np.empty(shape, dtype=np.float64)
    j_i = np.empty(shape, dtype=np.float64)
    j_photo = None if sparse_lut.photoelectron_current_density is None else np.empty(shape, dtype=np.float64)
    j_total = np.empty(shape, dtype=np.float64)
    tau_q = None if sparse_lut.tau_q is None else np.empty((total, *sparse_lut.tau_q.shape[1:]), dtype=np.float64)
    psi_eq = None if sparse_lut.psi_eq is None else np.empty((total, *sparse_lut.psi_eq.shape[1:]), dtype=np.float64)
    status = None if sparse_lut.equilibrium_status is None else np.empty(total, dtype=np.int32)
    error = None if sparse_lut.statistical_error is None else np.empty(shape, dtype=np.float64)

    for start in range(0, total, int(chunk_size)):
        stop = min(start + int(chunk_size), total)
        chunk_ids = np.arange(start, stop, dtype=np.int64)
        features = normalizer.transform(grid_features_for_target_ids(field, chunk_ids))
        distance, index = tree.query(features, k=k)
        if k == 1:
            index = index[:, None]
            distance = distance[:, None]
        weight = inverse_distance_weights(distance, power=power)
        j_e[start:stop] = weighted_rows(weight, sparse_lut.electron_current_density[index])
        j_i[start:stop] = weighted_rows(weight, sparse_lut.ion_current_density[index])
        if j_photo is not None and sparse_lut.photoelectron_current_density is not None:
            j_photo[start:stop] = weighted_rows(weight, sparse_lut.photoelectron_current_density[index])
        source_total = sparse_lut.total_current_density
        if source_total is None:
            source_total = sparse_lut.electron_current_density + sparse_lut.ion_current_density
            if sparse_lut.photoelectron_current_density is not None:
                source_total = source_total + sparse_lut.photoelectron_current_density
        j_total[start:stop] = weighted_rows(weight, source_total[index])
        if tau_q is not None and sparse_lut.tau_q is not None:
            tau_q[start:stop] = weighted_rows(weight, sparse_lut.tau_q[index])
        if psi_eq is not None and sparse_lut.psi_eq is not None:
            psi_eq[start:stop] = weighted_rows(weight, sparse_lut.psi_eq[index])
        if error is not None and sparse_lut.statistical_error is not None:
            error[start:stop] = weighted_rows(weight, sparse_lut.statistical_error[index])
        if status is not None and sparse_lut.equilibrium_status is not None:
            nearest = index[:, 0]
            status[start:stop] = sparse_lut.equilibrium_status[nearest]

    return ChargingLUT.from_arrays(
        psi_grid=sparse_lut.psi_grid,
        j_e=j_e,
        j_i=j_i,
        j_photo=j_photo,
        j_total=j_total,
        tau_q=tau_q,
        psi_eq=psi_eq,
        equilibrium_status=status,
        statistical_error=error,
    )


def interpolate_surface_charging_lut(
    *,
    field_path: str | Path,
    sparse_lut: ChargingLUT,
    target_id: np.ndarray,
    neighbors: int = 4,
    power: float = 2.0,
    chunk_size: int = 8192,
) -> ChargingLUT:
    field = FieldSnapshot.read(field_path)
    total = int(field.surface.nfaces)
    ids = np.asarray(target_id, dtype=np.int64)
    if ids.size == total and np.array_equal(np.sort(ids), np.arange(total, dtype=np.int64)):
        return sparse_lut
    if ids.size != sparse_lut.node_count:
        raise ValueError("target_id count must match sparse charging LUT node count")
    if np.any(ids < 0) or np.any(ids >= total):
        raise ValueError("surface vdist target_id is outside the field surface face range")
    normalizer = FeatureNormalizer.from_features(surface_features_for_target_ids(field, ids))
    representative = normalizer.transform(surface_features_for_target_ids(field, ids))
    tree = cKDTree(representative)
    k = max(1, min(int(neighbors), ids.size))
    shape = (total, sparse_lut.psi_grid.size)
    j_e = np.empty(shape, dtype=np.float64)
    j_i = np.empty(shape, dtype=np.float64)
    j_photo = None if sparse_lut.photoelectron_current_density is None else np.empty(shape, dtype=np.float64)
    j_total = np.empty(shape, dtype=np.float64)
    tau_q = None if sparse_lut.tau_q is None else np.empty((total, *sparse_lut.tau_q.shape[1:]), dtype=np.float64)
    psi_eq = None if sparse_lut.psi_eq is None else np.empty((total, *sparse_lut.psi_eq.shape[1:]), dtype=np.float64)
    status = None if sparse_lut.equilibrium_status is None else np.empty(total, dtype=np.int32)
    error = None if sparse_lut.statistical_error is None else np.empty(shape, dtype=np.float64)

    source_total = sparse_lut.total_current_density
    if source_total is None:
        source_total = sparse_lut.electron_current_density + sparse_lut.ion_current_density
        if sparse_lut.photoelectron_current_density is not None:
            source_total = source_total + sparse_lut.photoelectron_current_density
    for start in range(0, total, int(chunk_size)):
        stop = min(start + int(chunk_size), total)
        chunk_ids = np.arange(start, stop, dtype=np.int64)
        features = normalizer.transform(surface_features_for_target_ids(field, chunk_ids))
        distance, index = tree.query(features, k=k)
        if k == 1:
            index = index[:, None]
            distance = distance[:, None]
        weight = inverse_distance_weights(distance, power=power)
        j_e[start:stop] = weighted_rows(weight, sparse_lut.electron_current_density[index])
        j_i[start:stop] = weighted_rows(weight, sparse_lut.ion_current_density[index])
        if j_photo is not None and sparse_lut.photoelectron_current_density is not None:
            j_photo[start:stop] = weighted_rows(weight, sparse_lut.photoelectron_current_density[index])
        j_total[start:stop] = weighted_rows(weight, source_total[index])
        if tau_q is not None and sparse_lut.tau_q is not None:
            tau_q[start:stop] = weighted_rows(weight, sparse_lut.tau_q[index])
        if psi_eq is not None and sparse_lut.psi_eq is not None:
            psi_eq[start:stop] = weighted_rows(weight, sparse_lut.psi_eq[index])
        if error is not None and sparse_lut.statistical_error is not None:
            error[start:stop] = weighted_rows(weight, sparse_lut.statistical_error[index])
        if status is not None and sparse_lut.equilibrium_status is not None:
            nearest = index[:, 0]
            status[start:stop] = sparse_lut.equilibrium_status[nearest]

    return ChargingLUT.from_arrays(
        psi_grid=sparse_lut.psi_grid,
        j_e=j_e,
        j_i=j_i,
        j_photo=j_photo,
        j_total=j_total,
        tau_q=tau_q,
        psi_eq=psi_eq,
        equilibrium_status=status,
        statistical_error=error,
    )


def _unit_rows(values: np.ndarray) -> np.ndarray:
    norm = np.linalg.norm(values, axis=1)
    safe = np.where(norm > 0.0, norm, 1.0)
    return values / safe[:, None]


def _optional_grid_values(values: np.ndarray | None, i: np.ndarray, j: np.ndarray, k: np.ndarray) -> np.ndarray:
    if values is None:
        return np.zeros(i.shape, dtype=np.float64)
    return np.asarray(values[i, j, k], dtype=np.float64)


__all__ = [
    "grid_features_for_target_ids",
    "interpolate_grid_charging_lut",
    "interpolate_surface_charging_lut",
    "select_grid_target_ids",
    "select_surface_target_ids",
    "surface_features_for_target_ids",
]
