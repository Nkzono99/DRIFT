from __future__ import annotations

from collections.abc import Iterable

import numpy as np

from drift.io.finbound_primitives import FinboundPrimitive
from drift.surface.mesh_primitives import quad_corners as _quad_corners


def primitive(kind: str, tag: int, params: Iterable[float]) -> FinboundPrimitive:
    return FinboundPrimitive(kind=kind, tag=int(tag), params=tuple(float(value) for value in params))


def vector3(value: object) -> list[float]:
    values = list(np.asarray(value, dtype=np.float64).reshape(-1))
    if len(values) < 3:
        raise ValueError("expected at least three coordinates")
    return [float(v) for v in values[:3]]


def axis_rectangle_primitive(axis: str, origin: object, w1: float, w2: float, tag: int) -> FinboundPrimitive:
    if w1 <= 0.0 or w2 <= 0.0:
        raise ValueError("rectangle widths must be positive")
    return primitive(f"rectangle_{axis}", tag, [*vector3(origin), float(w1), float(w2)])


def rectangle_shape_primitives(
    shape: object,
    tag: int,
    *,
    require_flat: bool = True,
) -> list[FinboundPrimitive]:
    xmin, xmax, ymin, ymax, zmin, zmax = [float(v) for v in shape]
    if abs(zmax - zmin) <= 1.0e-12:
        return [axis_rectangle_primitive("z", [xmin, ymin, zmin], xmax - xmin, ymax - ymin, tag)]
    if abs(xmax - xmin) <= 1.0e-12:
        return [axis_rectangle_primitive("x", [xmin, ymin, zmin], ymax - ymin, zmax - zmin, tag)]
    if abs(ymax - ymin) <= 1.0e-12 or not require_flat:
        return [axis_rectangle_primitive("y", [xmin, ymin, zmin], zmax - zmin, xmax - xmin, tag)]
    raise ValueError("rectangle_shape must be flat for finbound primitive export")


def quad_primitives(corners: object, tag: int) -> list[FinboundPrimitive]:
    array = _quad_corners(corners)
    return [
        primitive("triangle", tag, array[[0, 1, 2], :].reshape(-1).tolist()),
        primitive("triangle", tag, array[[0, 2, 3], :].reshape(-1).tolist()),
    ]


__all__ = [
    "axis_rectangle_primitive",
    "primitive",
    "quad_primitives",
    "rectangle_shape_primitives",
    "vector3",
]
