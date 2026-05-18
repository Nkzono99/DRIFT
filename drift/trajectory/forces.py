from __future__ import annotations

import numpy as np


def acceleration(
    *,
    electric_field: np.ndarray,
    charge: float,
    mass: float,
    gravity: np.ndarray,
) -> np.ndarray:
    if mass <= 0.0:
        raise ValueError("particle mass must be positive")
    return (float(charge) / float(mass)) * np.asarray(electric_field, dtype=np.float64) + np.asarray(gravity, dtype=np.float64)


__all__ = ["acceleration"]
