"""Equilibrium roots shared by analytical and vdist current products."""
from __future__ import annotations

import numpy as np


def equilibrium_from_current_density(psi_grid: np.ndarray, current_density: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """First exact zero, otherwise first stable crossing, otherwise smallest |j|.

    Status: 0 = root, 1 = no bracket, 2 = multiple crossings. Preserve the
    vdist convention, including first exact zero taking priority over crossings.
    """
    psi = np.asarray(psi_grid, dtype=np.float64)
    values = np.asarray(current_density, dtype=np.float64)
    if psi.ndim != 1 or psi.size < 2 or np.any(~np.isfinite(psi)) or np.any(np.diff(psi) <= 0):
        raise ValueError("psi_grid must be finite, strictly increasing, and have at least two points")
    if values.ndim != 2 or values.shape[1] != psi.size or np.any(~np.isfinite(values)):
        raise ValueError("current_density must be finite with shape (node, psi)")
    roots = np.empty(values.shape[0])
    status = np.empty(values.shape[0], dtype=np.int32)
    for start in range(0, values.shape[0], 8192):
        current = values[start:start + 8192]
        exact = current == 0
        crossing = np.sign(current[:, :-1]) * np.sign(current[:, 1:]) < 0
        stable = crossing & (np.diff(current, axis=1) < 0)
        has_root = crossing.any(axis=1)
        slot = np.where(stable.any(axis=1), stable.argmax(axis=1), crossing.argmax(axis=1))
        row = np.arange(current.shape[0])
        y0, y1 = current[row, slot], current[row, slot + 1]
        denominator = np.where(has_root, y1 - y0, 1.0)
        root = psi[slot] - y0 * (psi[slot + 1] - psi[slot]) / denominator
        root = np.where(has_root, root, psi[np.abs(current).argmin(axis=1)])
        roots[start:start + len(current)] = np.where(exact.any(axis=1), psi[exact.argmax(axis=1)], root)
        status[start:start + len(current)] = np.where(exact.any(axis=1), 0,
            np.where(has_root, np.where(crossing.sum(axis=1) > 1, 2, 0), 1))
    return roots, status
