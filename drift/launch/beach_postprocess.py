from __future__ import annotations

import numpy as np
from typing import Optional

from drift.io.beach_history import BeachChargeHistory


def target_charge(history: BeachChargeHistory, *, object_id: Optional[int] = None) -> tuple[np.ndarray, np.ndarray]:
    return history.time, history.target_charge(object_id=object_id)


__all__ = ["target_charge"]
