from __future__ import annotations

from drift.io.finbound_builder import axis_rectangle_primitive
from drift.io.finbound_builder import primitive
from drift.io.finbound_builder import quad_primitives
from drift.io.finbound_builder import rectangle_shape_primitives
from drift.io.finbound_primitives import FinboundPrimitive
from drift.io.mpiemses_hole_params import dent_rectangle_hole_quads
from drift.io.mpiemses_hole_params import hole_extent
from drift.io.mpiemses_hole_params import plane_with_circle_hole_params
from drift.io.mpiemses_hole_params import z_hole_params


def hole_primitives(
    btype: str,
    entry: dict,
    domain: tuple[float, float, float],
    tag: int,
) -> list[FinboundPrimitive]:
    extent = hole_extent(entry)
    if extent is None:
        return []
    xl, xu, yl, yu, zl, zu = extent
    if btype == "rectangle-hole":
        return _rectangle_hole_primitives(xl, xu, yl, yu, zl, zu, domain, tag)
    if btype == "dent-rectangle-hole":
        rcurv = float(entry.get("rcurv", 1.0))
        return _dent_rectangle_hole_primitives(xl, xu, yl, yu, zl, zu, rcurv, domain, tag)
    if btype == "cylinder-hole":
        return _cylinder_hole_primitives(xl, xu, yl, yu, zl, zu, tag)
    if btype == "hyperboloid-hole":
        rcurv = float(entry.get("rcurv", 1.0))
        return _hyperboloid_hole_primitives(xl, xu, yl, yu, zl, zu, rcurv, tag)
    if btype == "ellipsoid-hole":
        rcurv = float(entry.get("rcurv", 1.0))
        return _ellipsoid_hole_primitives(xl, xu, yl, yu, zl, zu, rcurv, tag)
    return []


def plane_with_circle_hole_primitives(
    entry: dict,
    domain: tuple[float, float, float],
    tag: int,
) -> list[FinboundPrimitive]:
    params = plane_with_circle_hole_params(entry, domain)
    if params is None:
        return []
    return [
        primitive("plane_circle_hole_z", tag, [*params.upper.tolist(), params.radius]),
        primitive("cylinder_z", tag, [*params.lower.tolist(), params.radius, params.height]),
        primitive("plane_circle_hole_z", tag, [*params.lower.tolist(), params.radius]),
    ]


def _rectangle_hole_primitives(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    domain: tuple[float, float, float],
    tag: int,
) -> list[FinboundPrimitive]:
    wx, wy, wz = xu - xl, yu - yl, zu - zl
    return [
        axis_rectangle_primitive("z", [xl, yl, zl], wx, wy, tag),
        axis_rectangle_primitive("x", [xl, yl, zl], wy, wz, tag),
        axis_rectangle_primitive("y", [xl, yl, zl], wz, wx, tag),
        axis_rectangle_primitive("x", [xu, yl, zl], wy, wz, tag),
        axis_rectangle_primitive("y", [xl, yu, zl], wz, wx, tag),
        *_cap_with_rectangle_hole_primitives(xl, xu, yl, yu, zu, domain, tag),
    ]


def _cap_with_rectangle_hole_primitives(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    z: float,
    domain: tuple[float, float, float],
    tag: int,
) -> list[FinboundPrimitive]:
    shapes = [
        [0.0, domain[0], 0.0, yl, z, z],
        [0.0, xl, yl, yu, z, z],
        [xu, domain[0], yl, yu, z, z],
        [0.0, domain[0], yu, domain[1], z, z],
    ]
    primitives: list[FinboundPrimitive] = []
    for shape in shapes:
        try:
            primitives.extend(rectangle_shape_primitives(shape, tag))
        except ValueError:
            continue
    return primitives


def _dent_rectangle_hole_primitives(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    rcurv: float,
    domain: tuple[float, float, float],
    tag: int,
) -> list[FinboundPrimitive]:
    if rcurv <= 0.0:
        raise ValueError("rcurv must be positive for dent-rectangle-hole")
    wx, wy, quads = dent_rectangle_hole_quads(xl, xu, yl, yu, zl, zu, rcurv)
    primitives = [axis_rectangle_primitive("z", [xl, yl, zl], wx, wy, tag)]
    for quad in quads:
        primitives.extend(quad_primitives(quad, tag))
    primitives.extend(_cap_with_rectangle_hole_primitives(xl, xu, yl, yu, zu, domain, tag))
    return primitives


def _cylinder_hole_primitives(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    tag: int,
) -> list[FinboundPrimitive]:
    params = z_hole_params(xl, xu, yl, yu, zl, zu)
    return [
        primitive("plane_circle_hole_z", tag, [*params.upper.tolist(), params.radius]),
        primitive("cylinder_z", tag, [*params.lower.tolist(), params.radius, params.height]),
        primitive("circle_z", tag, [*params.lower.tolist(), params.radius]),
    ]


def _hyperboloid_hole_primitives(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    rcurv: float,
    tag: int,
) -> list[FinboundPrimitive]:
    if rcurv <= 0.0:
        raise ValueError("rcurv must be positive for hyperboloid-hole")
    params = z_hole_params(xl, xu, yl, yu, zl, zu)
    min_radius = rcurv * params.radius
    return [
        primitive("plane_circle_hole_z", tag, [*params.upper.tolist(), params.radius]),
        primitive("hyperboloid_z", tag, [*params.center.tolist(), params.radius, min_radius, params.height]),
        primitive("circle_z", tag, [*params.lower.tolist(), params.radius]),
    ]


def _ellipsoid_hole_primitives(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    rcurv: float,
    tag: int,
) -> list[FinboundPrimitive]:
    if rcurv <= 0.0:
        raise ValueError("rcurv must be positive for ellipsoid-hole")
    params = z_hole_params(xl, xu, yl, yu, zl, zu)
    max_radius = rcurv * params.radius
    return [
        primitive("plane_circle_hole_z", tag, [*params.upper.tolist(), params.radius]),
        primitive("ellipsoid_z", tag, [*params.center.tolist(), params.radius, max_radius, params.height]),
        primitive("circle_z", tag, [*params.lower.tolist(), params.radius]),
    ]


__all__ = [
    "hole_primitives",
    "plane_with_circle_hole_primitives",
]
