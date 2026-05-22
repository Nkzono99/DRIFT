from __future__ import annotations

import numpy as np

from drift.io.field_snapshot import FieldSnapshot
from drift.prepare.representatives import FeatureNormalizer
from drift.prepare.vdist.features import grid_features_for_target_ids
from drift.prepare.vdist.features import surface_features_for_target_ids


_GRID_SCORE_WEIGHTS = np.asarray([1.0, 1.7, -2.3, 3.1, -4.3, 5.9, -6.7, 7.3, -8.1], dtype=np.float64)
_SURFACE_SCORE_WEIGHTS = np.asarray(
    [1.0, 1.7, -2.3, 3.1, -4.3, 5.9, -6.7, 7.3, -8.1, 9.7, -10.3], dtype=np.float64
)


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

    candidates = _selection_candidates(total, requested)
    features = grid_features_for_target_ids(field, candidates)
    normalizer = FeatureNormalizer.from_features(features)
    normalized = normalizer.transform(features)
    score = normalized @ np.resize(_GRID_SCORE_WEIGHTS, normalized.shape[1])
    return _select_feature_stratified_targets(candidates, normalized, score, requested)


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

    candidates = _selection_candidates(total, requested)
    features = surface_features_for_target_ids(field, candidates)
    normalizer = FeatureNormalizer.from_features(features)
    normalized = normalizer.transform(features)

    area = np.asarray(field.surface.face_area[candidates], dtype=np.float64)
    area = np.nan_to_num(area, nan=0.0, posinf=0.0, neginf=0.0)
    area_score = area / float(np.max(area)) if area.size and np.max(area) > 0.0 else np.zeros(area.shape)
    score = normalized @ np.resize(_SURFACE_SCORE_WEIGHTS, normalized.shape[1]) + 0.5 * area_score
    return _select_feature_stratified_targets(candidates, normalized, score, requested)


def _selection_candidates(total: int, requested: int) -> np.ndarray:
    candidate_count = min(total, max(4096, min(200000, requested * 32)))
    return np.unique(np.linspace(0, total - 1, candidate_count, dtype=np.int64))


def _select_feature_stratified_targets(
    candidates: np.ndarray,
    normalized: np.ndarray,
    score: np.ndarray,
    requested: int,
) -> np.ndarray:
    selected: set[int] = set()
    for column in range(normalized.shape[1]):
        selected.add(int(candidates[int(np.argmin(normalized[:, column]))]))
        selected.add(int(candidates[int(np.argmax(normalized[:, column]))]))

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


__all__ = ["select_grid_target_ids", "select_surface_target_ids"]
