from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from drift.charging.current_balance import equilibrium_from_current_density
from drift.io.charging_lut import ChargingLUT
from drift.io.field_snapshot import FieldSnapshot
from drift.prepare.representatives import FeatureNormalizer, inverse_distance_weights, weighted_rows
from drift.prepare.vdist.features import grid_features_for_target_ids
from drift.prepare.vdist.features import surface_features_for_target_ids


@dataclass
class _LutInterpolationArrays:
    j_e: np.ndarray
    j_i: np.ndarray
    j_photo: np.ndarray | None
    j_total: np.ndarray
    tau_q: np.ndarray | None
    psi_eq: np.ndarray | None
    equilibrium_status: np.ndarray | None
    solver_status: np.ndarray | None
    statistical_error: np.ndarray | None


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
    return _interpolate_sparse_charging_lut(
        field=field,
        sparse_lut=sparse_lut,
        target_id=ids,
        total=total,
        feature_fn=grid_features_for_target_ids,
        neighbors=neighbors,
        power=power,
        chunk_size=chunk_size,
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
    return _interpolate_sparse_charging_lut(
        field=field,
        sparse_lut=sparse_lut,
        target_id=ids,
        total=total,
        feature_fn=surface_features_for_target_ids,
        neighbors=neighbors,
        power=power,
        chunk_size=chunk_size,
    )


def _interpolate_sparse_charging_lut(
    *,
    field: FieldSnapshot,
    sparse_lut: ChargingLUT,
    target_id: np.ndarray,
    total: int,
    feature_fn: Callable[[FieldSnapshot, np.ndarray], np.ndarray],
    neighbors: int,
    power: float,
    chunk_size: int,
) -> ChargingLUT:
    ids = np.asarray(target_id, dtype=np.int64)
    representative_features = feature_fn(field, ids)
    normalizer = FeatureNormalizer.from_features(representative_features)
    representative = normalizer.transform(representative_features)
    tree = cKDTree(representative)
    k = max(1, min(int(neighbors), ids.size))
    arrays = _allocate_lut_arrays(sparse_lut, total)
    source_total = _source_total_current_density(sparse_lut)
    stride = max(1, int(chunk_size))
    for start in range(0, total, stride):
        stop = min(start + stride, total)
        chunk_ids = np.arange(start, stop, dtype=np.int64)
        features = normalizer.transform(feature_fn(field, chunk_ids))
        distance, index = tree.query(features, k=k)
        if k == 1:
            index = index[:, None]
            distance = distance[:, None]
        weight = inverse_distance_weights(distance, power=power)
        _fill_lut_chunk(arrays, sparse_lut, source_total, slice(start, stop), index, weight)
    return _lut_from_interpolated_arrays(sparse_lut, arrays)


def _allocate_lut_arrays(sparse_lut: ChargingLUT, total: int) -> _LutInterpolationArrays:
    shape = (total, sparse_lut.psi_grid.size)
    return _LutInterpolationArrays(
        j_e=np.empty(shape, dtype=np.float64),
        j_i=np.empty(shape, dtype=np.float64),
        j_photo=None if sparse_lut.photoelectron_current_density is None else np.empty(shape, dtype=np.float64),
        j_total=np.empty(shape, dtype=np.float64),
        tau_q=None if sparse_lut.tau_q is None else np.empty((total, *sparse_lut.tau_q.shape[1:]), dtype=np.float64),
        psi_eq=None if sparse_lut.psi_eq is None else np.empty((total, *sparse_lut.psi_eq.shape[1:]), dtype=np.float64),
        equilibrium_status=None if sparse_lut.equilibrium_status is None else np.empty(total, dtype=np.int32),
        solver_status=None if sparse_lut.solver_status is None else np.empty(shape, dtype=np.int32),
        statistical_error=None if sparse_lut.statistical_error is None else np.empty(shape, dtype=np.float64),
    )


def _fill_lut_chunk(
    arrays: _LutInterpolationArrays,
    sparse_lut: ChargingLUT,
    source_total: np.ndarray,
    target: slice,
    index: np.ndarray,
    weight: np.ndarray,
) -> None:
    arrays.j_e[target] = weighted_rows(weight, sparse_lut.electron_current_density[index])
    arrays.j_i[target] = weighted_rows(weight, sparse_lut.ion_current_density[index])
    if arrays.j_photo is not None and sparse_lut.photoelectron_current_density is not None:
        arrays.j_photo[target] = weighted_rows(weight, sparse_lut.photoelectron_current_density[index])
    arrays.j_total[target] = weighted_rows(weight, source_total[index])
    if arrays.tau_q is not None and sparse_lut.tau_q is not None:
        arrays.tau_q[target] = weighted_rows(weight, sparse_lut.tau_q[index])
    if arrays.psi_eq is not None and sparse_lut.psi_eq is not None:
        arrays.psi_eq[target] = weighted_rows(weight, sparse_lut.psi_eq[index])
    if arrays.statistical_error is not None and sparse_lut.statistical_error is not None:
        arrays.statistical_error[target] = weighted_rows(weight, sparse_lut.statistical_error[index])
    if arrays.equilibrium_status is not None and sparse_lut.equilibrium_status is not None:
        arrays.equilibrium_status[target] = sparse_lut.equilibrium_status[index[:, 0]]
    if arrays.solver_status is not None and sparse_lut.solver_status is not None:
        arrays.solver_status[target] = sparse_lut.solver_status[index[:, 0]]


def _lut_from_interpolated_arrays(sparse_lut: ChargingLUT, arrays: _LutInterpolationArrays) -> ChargingLUT:
    # Size-independent equilibria are recomputed from the interpolated current so that psi_eq is
    # the root of the J(psi) the runner integrates (averaging neighbour roots is not equivalent).
    if arrays.psi_eq is not None and arrays.psi_eq.ndim == 1:
        arrays.psi_eq, status = equilibrium_from_current_density(sparse_lut.psi_grid, arrays.j_total)
        if arrays.equilibrium_status is not None:
            arrays.equilibrium_status = status
    return ChargingLUT.from_arrays(
        psi_grid=sparse_lut.psi_grid,
        j_e=arrays.j_e,
        j_i=arrays.j_i,
        j_photo=arrays.j_photo,
        j_total=arrays.j_total,
        tau_q=arrays.tau_q,
        psi_eq=arrays.psi_eq,
        equilibrium_status=arrays.equilibrium_status,
        solver_status=arrays.solver_status,
        statistical_error=arrays.statistical_error,
    )


def _source_total_current_density(sparse_lut: ChargingLUT) -> np.ndarray:
    source_total = sparse_lut.total_current_density
    if source_total is not None:
        return source_total
    source_total = sparse_lut.electron_current_density + sparse_lut.ion_current_density
    if sparse_lut.photoelectron_current_density is not None:
        source_total = source_total + sparse_lut.photoelectron_current_density
    return source_total


__all__ = [
    "interpolate_grid_charging_lut",
    "interpolate_surface_charging_lut",
]
