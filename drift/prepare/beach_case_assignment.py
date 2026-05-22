from __future__ import annotations

import numpy as np

from drift.prepare.representatives import select_priority_farthest


def select_beach_representatives(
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


def build_beach_assignment_rows(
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

    scale = _assignment_weight_scale(top_distances, sigma)
    rows: list[dict[str, float]] = []
    for face in range(face_count):
        order = top_indices[face]
        local_distances = top_distances[face]
        weights = _assignment_weights(local_distances, scale)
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


def beach_assignment_stats(rows: list[dict[str, float]], representative_count: int) -> dict[int, tuple[int, float, float]]:
    stats: dict[int, list[float]] = {case_id: [0.0, 0.0, 0.0] for case_id in range(representative_count)}
    for row in rows:
        if int(row["rank"]) != 0:
            continue
        case_id = int(row["case_id"])
        stats[case_id][0] += 1.0
        stats[case_id][1] += float(row["weight"])
        stats[case_id][2] = max(stats[case_id][2], float(row["distance"]))
    return {case_id: (int(values[0]), values[1], values[2]) for case_id, values in stats.items()}


def _assignment_weight_scale(top_distances: np.ndarray, sigma: float | None) -> float:
    if sigma is not None and float(sigma) > 0.0:
        return float(sigma)
    finite = top_distances[np.isfinite(top_distances)]
    positive = finite[finite > 0.0]
    return float(np.median(positive)) if positive.size else 0.0


def _assignment_weights(distances: np.ndarray, scale: float) -> np.ndarray:
    if scale <= 0.0:
        weights = np.zeros(distances.size, dtype=np.float64)
        weights[0] = 1.0
        return weights
    raw = np.exp(-((distances / scale) ** 2))
    total = float(np.sum(raw))
    if total <= 0.0:
        weights = np.zeros(distances.size, dtype=np.float64)
        weights[0] = 1.0
        return weights
    return raw / total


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


__all__ = [
    "beach_assignment_stats",
    "build_beach_assignment_rows",
    "select_beach_representatives",
]
