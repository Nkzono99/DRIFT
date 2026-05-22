from __future__ import annotations

from collections.abc import Iterable

import numpy as np


def coordinate_axes(
    x: Iterable[float],
    y: Iterable[float],
    z: Iterable[float],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    return (
        np.ascontiguousarray(np.asarray(list(x), dtype=np.float64)),
        np.ascontiguousarray(np.asarray(list(y), dtype=np.float64)),
        np.ascontiguousarray(np.asarray(list(z), dtype=np.float64)),
    )


def required_grid_arrays(
    shape: tuple[int, int, int],
    *,
    phi: object,
    electric_x: object,
    electric_y: object,
    electric_z: object,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    return tuple(
        _grid_array(name, values, shape)
        for name, values in [
            ("phi", phi),
            ("Ex", electric_x),
            ("Ey", electric_y),
            ("Ez", electric_z),
        ]
    )


def vector_grid_arrays(
    shape: tuple[int, int, int],
    *,
    x: object | None,
    y: object | None,
    z: object | None,
    prefix: str,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    return tuple(
        _grid_array(name, np.zeros(shape, dtype=np.float64) if values is None else values, shape)
        for name, values in [
            (f"{prefix}x", x),
            (f"{prefix}y", y),
            (f"{prefix}z", z),
        ]
    )


def optional_grid_arrays(
    shape: tuple[int, int, int],
    items: Iterable[tuple[str, object | None]],
) -> tuple[np.ndarray | None, ...]:
    arrays: list[np.ndarray | None] = []
    for name, values in items:
        arrays.append(None if values is None else _grid_array(name, values, shape))
    return tuple(arrays)


def offset_vectors(items: Iterable[tuple[str, object | None]]) -> tuple[np.ndarray, ...]:
    offsets: list[np.ndarray] = []
    for name, values in items:
        offset = np.zeros(3, dtype=np.float64) if values is None else np.asarray(values, dtype=np.float64)
        if offset.shape != (3,):
            raise ValueError(f"{name} must have shape (3,)")
        offsets.append(np.ascontiguousarray(offset))
    return tuple(offsets)


def boundary_mode_vectors(items: Iterable[tuple[str, object | None]]) -> tuple[np.ndarray | None, ...]:
    modes: list[np.ndarray | None] = []
    for name, values in items:
        if values is None:
            modes.append(None)
            continue
        mode = np.asarray(values, dtype=np.int64)
        if mode.shape != (3,):
            raise ValueError(f"{name} must have shape (3,)")
        modes.append(np.ascontiguousarray(mode))
    return tuple(modes)


def periodic_axes_vector(values: object | None) -> np.ndarray:
    periodic = np.zeros(3, dtype=np.int8) if values is None else np.asarray(values, dtype=np.int8)
    if periodic.shape != (3,):
        raise ValueError("periodic_axes must have shape (3,)")
    return np.ascontiguousarray(periodic)


def _grid_array(name: str, values: object, shape: tuple[int, int, int]) -> np.ndarray:
    array = np.asarray(values, dtype=np.float64)
    if array.shape != shape:
        raise ValueError(f"{name} must have shape {shape}; got {array.shape}")
    return np.ascontiguousarray(array)


__all__ = [
    "boundary_mode_vectors",
    "coordinate_axes",
    "offset_vectors",
    "optional_grid_arrays",
    "periodic_axes_vector",
    "required_grid_arrays",
    "vector_grid_arrays",
]
