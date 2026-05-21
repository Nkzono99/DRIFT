from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np


@dataclass(frozen=True)
class FeatureNormalizer:
    mean: np.ndarray
    scale: np.ndarray

    @classmethod
    def from_features(cls, features: np.ndarray) -> "FeatureNormalizer":
        values = np.asarray(features, dtype=np.float64)
        mean = np.mean(values, axis=0)
        scale = np.std(values, axis=0)
        scale[scale <= 0.0] = 1.0
        return cls(mean=mean, scale=scale)

    def transform(self, features: np.ndarray) -> np.ndarray:
        return (np.asarray(features, dtype=np.float64) - self.mean) / self.scale


def normalize_priority(priority: np.ndarray) -> np.ndarray:
    values = np.nan_to_num(np.asarray(priority, dtype=np.float64), nan=0.0, posinf=0.0, neginf=0.0)
    if values.size == 0:
        return values
    values = values - np.min(values)
    maximum = np.max(values)
    if not np.isfinite(maximum) or maximum <= 0.0:
        return np.ones(values.shape, dtype=np.float64)
    return values / maximum


def select_priority_farthest(
    *,
    total: int,
    count: int,
    priority: np.ndarray,
    distance_to: Callable[[int], np.ndarray],
) -> np.ndarray:
    requested = max(0, min(int(count), int(total)))
    if requested == 0:
        return np.zeros(0, dtype=np.int64)
    priority_norm = normalize_priority(priority)
    selected: list[int] = [int(np.argmax(priority_norm))]
    min_distance = np.asarray(distance_to(selected[0]), dtype=np.float64)
    while len(selected) < requested:
        score = min_distance * (0.25 + 0.75 * priority_norm)
        score[selected] = -1.0
        candidate = int(np.argmax(score))
        if score[candidate] <= 0.0:
            remaining = [idx for idx in np.argsort(priority_norm)[::-1] if int(idx) not in selected]
            candidate = int(remaining[0])
        selected.append(candidate)
        min_distance = np.minimum(min_distance, np.asarray(distance_to(candidate), dtype=np.float64))
    return np.asarray(selected, dtype=np.int64)


def inverse_distance_weights(distance: np.ndarray, *, power: float = 2.0) -> np.ndarray:
    values = np.asarray(distance, dtype=np.float64)
    weights = 1.0 / np.maximum(values, 1.0e-12) ** float(power)
    total = np.sum(weights, axis=1)
    safe_total = np.where(total > 0.0, total, 1.0)
    return weights / safe_total[:, None]


def weighted_rows(weight: np.ndarray, values: np.ndarray) -> np.ndarray:
    if values.ndim == 2:
        return np.sum(weight * values, axis=1)
    return np.einsum("ij,ijk->ik", weight, values)


__all__ = [
    "FeatureNormalizer",
    "inverse_distance_weights",
    "normalize_priority",
    "select_priority_farthest",
    "weighted_rows",
]
