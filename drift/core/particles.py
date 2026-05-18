from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np


def _vector3(values: Iterable[float], *, name: str) -> np.ndarray:
    array = np.asarray(list(values), dtype=np.float64)
    if array.shape != (3,):
        raise ValueError(f"{name} must contain exactly three values")
    return np.ascontiguousarray(array, dtype=np.float64)


@dataclass(frozen=True)
class Particle:
    position: np.ndarray
    velocity: np.ndarray
    radius: float = 0.0

    def __init__(
        self,
        position: Iterable[float],
        velocity: Iterable[float],
        radius: float = 0.0,
    ) -> None:
        object.__setattr__(self, "position", _vector3(position, name="position"))
        object.__setattr__(self, "velocity", _vector3(velocity, name="velocity"))
        object.__setattr__(self, "radius", float(radius))

