from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class ImpactEvent:
    face: int
    position: np.ndarray
    velocity: np.ndarray
    charge: float
    status: str = "stuck"


__all__ = ["ImpactEvent"]
