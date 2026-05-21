from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from drift.io.charging_lut import ChargingLUT
from drift.io.field_snapshot import FieldSnapshot


@dataclass(frozen=True)
class GridFeatureNormalizer:
    mean: np.ndarray
    scale: np.ndarray

    @classmethod
    def from_features(cls, features: np.ndarray) -> "GridFeatureNormalizer":
        mean = np.mean(features, axis=0)
        scale = np.std(features, axis=0)
        scale[scale <= 0.0] = 1.0
        return cls(mean=mean, scale=scale)

    def transform(self, features: np.ndarray) -> np.ndarray:
        return (features - self.mean) / self.scale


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
    normalizer = GridFeatureNormalizer.from_features(features)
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


def grid_features_for_target_ids(field: FieldSnapshot, target_ids: np.ndarray) -> np.ndarray:
    ids = np.asarray(target_ids, dtype=np.int64)
    nx, ny, _nz = field.shape
    i = ids % nx
    j = (ids // nx) % ny
    k = ids // (nx * ny)
    ex = field.electric_x[i, j, k]
    ey = field.electric_y[i, j, k]
    ez = field.electric_z[i, j, k]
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
    normalizer = GridFeatureNormalizer.from_features(grid_features_for_target_ids(field, ids))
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
        weight = 1.0 / np.maximum(distance, 1.0e-12) ** float(power)
        weight /= np.sum(weight, axis=1)[:, None]
        j_e[start:stop] = _weighted_rows(weight, sparse_lut.electron_current_density[index])
        j_i[start:stop] = _weighted_rows(weight, sparse_lut.ion_current_density[index])
        if j_photo is not None and sparse_lut.photoelectron_current_density is not None:
            j_photo[start:stop] = _weighted_rows(weight, sparse_lut.photoelectron_current_density[index])
        source_total = sparse_lut.total_current_density
        if source_total is None:
            source_total = sparse_lut.electron_current_density + sparse_lut.ion_current_density
            if sparse_lut.photoelectron_current_density is not None:
                source_total = source_total + sparse_lut.photoelectron_current_density
        j_total[start:stop] = _weighted_rows(weight, source_total[index])
        if tau_q is not None and sparse_lut.tau_q is not None:
            tau_q[start:stop] = _weighted_rows(weight, sparse_lut.tau_q[index])
        if psi_eq is not None and sparse_lut.psi_eq is not None:
            psi_eq[start:stop] = _weighted_rows(weight, sparse_lut.psi_eq[index])
        if error is not None and sparse_lut.statistical_error is not None:
            error[start:stop] = _weighted_rows(weight, sparse_lut.statistical_error[index])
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


def _optional_grid_values(values: np.ndarray | None, i: np.ndarray, j: np.ndarray, k: np.ndarray) -> np.ndarray:
    if values is None:
        return np.zeros(i.shape, dtype=np.float64)
    return np.asarray(values[i, j, k], dtype=np.float64)


def _weighted_rows(weight: np.ndarray, values: np.ndarray) -> np.ndarray:
    if values.ndim == 2:
        return np.sum(weight * values, axis=1)
    return np.einsum("ij,ijk->ik", weight, values)


__all__ = ["grid_features_for_target_ids", "interpolate_grid_charging_lut", "select_grid_target_ids"]
