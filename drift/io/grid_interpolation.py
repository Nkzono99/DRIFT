from __future__ import annotations

import numpy as np


def axis_index(axis: np.ndarray, value: float) -> tuple[int, int, float]:
    if axis.ndim != 1 or axis.size == 0:
        raise ValueError("grid axes must be non-empty 1D arrays")
    if axis.size == 1:
        return 0, 0, 0.0
    if value <= axis[0]:
        return 0, 0, 0.0
    if value >= axis[-1]:
        last = axis.size - 1
        return last, last, 0.0
    upper = int(np.searchsorted(axis, value, side="right"))
    lower = upper - 1
    span = axis[upper] - axis[lower]
    fraction = 0.0 if span == 0.0 else float((value - axis[lower]) / span)
    return lower, upper, fraction


def axis_indices(axis: np.ndarray, values: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if axis.ndim != 1 or axis.size == 0:
        raise ValueError("grid axes must be non-empty 1D arrays")
    coordinate = np.asarray(values, dtype=np.float64)
    if axis.size == 1:
        zeros = np.zeros(coordinate.shape, dtype=np.int64)
        return zeros, zeros, np.zeros(coordinate.shape, dtype=np.float64)

    upper = np.searchsorted(axis, coordinate, side="right")
    upper = np.clip(upper, 1, axis.size - 1).astype(np.int64, copy=False)
    lower = upper - 1
    fraction = (coordinate - axis[lower]) / (axis[upper] - axis[lower])

    below = coordinate <= axis[0]
    above = coordinate >= axis[-1]
    lower = lower.copy()
    upper = upper.copy()
    fraction = fraction.astype(np.float64, copy=True)
    lower[below] = 0
    upper[below] = 0
    fraction[below] = 0.0
    last = axis.size - 1
    lower[above] = last
    upper[above] = last
    fraction[above] = 0.0
    return lower, upper, fraction


def interp3(values: np.ndarray, x: np.ndarray, y: np.ndarray, z: np.ndarray, position: np.ndarray) -> float:
    i0, i1, tx = axis_index(x, float(position[0]))
    j0, j1, ty = axis_index(y, float(position[1]))
    k0, k1, tz = axis_index(z, float(position[2]))

    c000 = values[i0, j0, k0]
    c100 = values[i1, j0, k0]
    c010 = values[i0, j1, k0]
    c110 = values[i1, j1, k0]
    c001 = values[i0, j0, k1]
    c101 = values[i1, j0, k1]
    c011 = values[i0, j1, k1]
    c111 = values[i1, j1, k1]

    c00 = c000 * (1.0 - tx) + c100 * tx
    c10 = c010 * (1.0 - tx) + c110 * tx
    c01 = c001 * (1.0 - tx) + c101 * tx
    c11 = c011 * (1.0 - tx) + c111 * tx
    c0 = c00 * (1.0 - ty) + c10 * ty
    c1 = c01 * (1.0 - ty) + c11 * ty
    return float(c0 * (1.0 - tz) + c1 * tz)


def interp3_many(values: np.ndarray, x: np.ndarray, y: np.ndarray, z: np.ndarray, positions: np.ndarray) -> np.ndarray:
    p = np.asarray(positions, dtype=np.float64)
    if p.ndim != 2 or p.shape[1] != 3:
        raise ValueError("positions must have shape (n, 3)")
    i0, i1, tx = axis_indices(x, p[:, 0])
    j0, j1, ty = axis_indices(y, p[:, 1])
    k0, k1, tz = axis_indices(z, p[:, 2])

    c000 = values[i0, j0, k0]
    c100 = values[i1, j0, k0]
    c010 = values[i0, j1, k0]
    c110 = values[i1, j1, k0]
    c001 = values[i0, j0, k1]
    c101 = values[i1, j0, k1]
    c011 = values[i0, j1, k1]
    c111 = values[i1, j1, k1]

    c00 = c000 * (1.0 - tx) + c100 * tx
    c10 = c010 * (1.0 - tx) + c110 * tx
    c01 = c001 * (1.0 - tx) + c101 * tx
    c11 = c011 * (1.0 - tx) + c111 * tx
    c0 = c00 * (1.0 - ty) + c10 * ty
    c1 = c01 * (1.0 - ty) + c11 * ty
    return np.asarray(c0 * (1.0 - tz) + c1 * tz, dtype=np.float64)


__all__ = ["axis_index", "axis_indices", "interp3", "interp3_many"]
