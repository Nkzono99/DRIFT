from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Optional

import numpy as np

from drift.io.finbound_primitives import FinboundPrimitive
from drift.surface.geometry import SurfaceMesh
from drift.surface.mesh_primitives import axis_point as _axis_point
from drift.surface.mesh_primitives import axis_rectangle_mesh as _axis_rectangle_mesh
from drift.surface.mesh_primitives import axisymmetric_z_mesh as _axisymmetric_z_mesh
from drift.surface.mesh_primitives import cap_with_rectangle_hole_mesh as _cap_with_rectangle_hole_mesh
from drift.surface.mesh_primitives import combine_meshes as _combine_meshes
from drift.surface.mesh_primitives import cylinder_mesh as _cylinder_mesh
from drift.surface.mesh_primitives import disk_mesh as _disk_mesh
from drift.surface.mesh_primitives import plane_with_circle_mesh as _plane_with_circle_mesh
from drift.surface.mesh_primitives import quad_corners as _quad_corners
from drift.surface.mesh_primitives import quad_mesh as _quad_mesh


@dataclass(frozen=True)
class _PlaneCircleHoleParams:
    lower: np.ndarray
    upper: np.ndarray
    radius: float
    height: float


@dataclass(frozen=True)
class _ZHoleParams:
    lower: np.ndarray
    center: np.ndarray
    upper: np.ndarray
    radius: float
    height: float


def hole_surface_mesh(
    btype: str,
    entry: dict,
    domain: tuple[float, float, float],
    resolution: float | None,
) -> Optional[SurfaceMesh]:
    extent = _hole_extent(entry)
    if extent is None:
        return None
    xl, xu, yl, yu, zl, zu = extent
    if btype == "rectangle-hole":
        return _rectangle_hole_mesh(xl, xu, yl, yu, zl, zu, domain, resolution)
    if btype == "dent-rectangle-hole":
        rcurv = float(entry.get("rcurv", 1.0))
        return _dent_rectangle_hole_mesh(xl, xu, yl, yu, zl, zu, rcurv, domain, resolution)
    if btype == "cylinder-hole":
        return _cylinder_hole_mesh(xl, xu, yl, yu, zl, zu, domain, resolution)
    if btype == "hyperboloid-hole":
        rcurv = float(entry.get("rcurv", 1.0))
        return _hyperboloid_hole_mesh(xl, xu, yl, yu, zl, zu, rcurv, domain, resolution)
    if btype == "ellipsoid-hole":
        rcurv = float(entry.get("rcurv", 1.0))
        return _ellipsoid_hole_mesh(xl, xu, yl, yu, zl, zu, rcurv, domain, resolution)
    return None


def hole_primitives(
    btype: str,
    entry: dict,
    domain: tuple[float, float, float],
    tag: int,
) -> list[FinboundPrimitive]:
    extent = _hole_extent(entry)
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


def plane_with_circle_hole_surface_mesh(
    entry: dict,
    domain: tuple[float, float, float],
    target_length: float | None,
) -> Optional[SurfaceMesh]:
    params = _plane_with_circle_hole_params(entry, domain)
    if params is None:
        return None
    return _combine_meshes(
        [
            _plane_with_circle_mesh(params.upper, params.radius, "z", domain, target_length=target_length),
            _cylinder_mesh(
                params.lower,
                params.radius,
                params.height,
                "z",
                open_side=True,
                target_length=target_length,
            ),
            _plane_with_circle_mesh(params.lower, params.radius, "z", domain, target_length=target_length),
        ]
    )


def plane_with_circle_hole_primitives(
    entry: dict,
    domain: tuple[float, float, float],
    tag: int,
) -> list[FinboundPrimitive]:
    params = _plane_with_circle_hole_params(entry, domain)
    if params is None:
        return []
    return [
        _primitive("plane_circle_hole_z", tag, [*params.upper.tolist(), params.radius]),
        _primitive("cylinder_z", tag, [*params.lower.tolist(), params.radius, params.height]),
        _primitive("plane_circle_hole_z", tag, [*params.lower.tolist(), params.radius]),
    ]


def _hole_extent(entry: dict) -> Optional[tuple[float, float, float, float, float, float]]:
    values = [
        _hole_slot(entry, "xlrechole", 0, None),
        _hole_slot(entry, "xurechole", 0, None),
        _hole_slot(entry, "ylrechole", 0, None),
        _hole_slot(entry, "yurechole", 0, None),
        _hole_slot(entry, "zlrechole", 1, None),
        entry.get("zssurf"),
    ]
    if any(value is None for value in values):
        return None
    xl, xu, yl, yu, zl, zu = [float(value) for value in values]
    if xu <= xl or yu <= yl or zu <= zl:
        raise ValueError("hole extent must have positive x/y/z widths")
    return xl, xu, yl, yu, zl, zu


def _hole_slot(entry: dict, key: str, slot: int, default: object) -> object:
    if key in entry:
        return _slot_value(entry[key], slot, default)
    return default


def _slot_value(value: object, slot: int, default: object) -> object:
    if isinstance(value, list):
        if slot < len(value):
            return value[slot]
        return default
    return value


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
        _axis_rectangle_primitive("z", [xl, yl, zl], wx, wy, tag),
        _axis_rectangle_primitive("x", [xl, yl, zl], wy, wz, tag),
        _axis_rectangle_primitive("y", [xl, yl, zl], wz, wx, tag),
        _axis_rectangle_primitive("x", [xu, yl, zl], wy, wz, tag),
        _axis_rectangle_primitive("y", [xl, yu, zl], wz, wx, tag),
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
            primitives.extend(_rectangle_shape_primitive(shape, tag))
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
    wx, wy, quads = _dent_rectangle_hole_quads(xl, xu, yl, yu, zl, zu, rcurv)
    primitives = [_axis_rectangle_primitive("z", [xl, yl, zl], wx, wy, tag)]
    for quad in quads:
        primitives.extend(_quad_primitives(quad, tag))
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
    params = _z_hole_params(xl, xu, yl, yu, zl, zu)
    return [
        _primitive("plane_circle_hole_z", tag, [*params.upper.tolist(), params.radius]),
        _primitive("cylinder_z", tag, [*params.lower.tolist(), params.radius, params.height]),
        _primitive("circle_z", tag, [*params.lower.tolist(), params.radius]),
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
    params = _z_hole_params(xl, xu, yl, yu, zl, zu)
    min_radius = rcurv * params.radius
    return [
        _primitive("plane_circle_hole_z", tag, [*params.upper.tolist(), params.radius]),
        _primitive("hyperboloid_z", tag, [*params.center.tolist(), params.radius, min_radius, params.height]),
        _primitive("circle_z", tag, [*params.lower.tolist(), params.radius]),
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
    params = _z_hole_params(xl, xu, yl, yu, zl, zu)
    max_radius = rcurv * params.radius
    return [
        _primitive("plane_circle_hole_z", tag, [*params.upper.tolist(), params.radius]),
        _primitive("ellipsoid_z", tag, [*params.center.tolist(), params.radius, max_radius, params.height]),
        _primitive("circle_z", tag, [*params.lower.tolist(), params.radius]),
    ]


def _rectangle_hole_mesh(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    domain: tuple[float, float, float],
    target_length: float | None,
) -> SurfaceMesh:
    wx, wy, wz = xu - xl, yu - yl, zu - zl
    return _combine_meshes(
        [
            _axis_rectangle_mesh("z", [xl, yl, zl], wx, wy, target_length),
            _axis_rectangle_mesh("x", [xl, yl, zl], wy, wz, target_length),
            _axis_rectangle_mesh("y", [xl, yl, zl], wz, wx, target_length),
            _axis_rectangle_mesh("x", [xu, yl, zl], wy, wz, target_length),
            _axis_rectangle_mesh("y", [xl, yu, zl], wz, wx, target_length),
            _cap_with_rectangle_hole_mesh(xl, xu, yl, yu, zu, domain, target_length),
        ]
    )


def _dent_rectangle_hole_mesh(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    rcurv: float,
    domain: tuple[float, float, float],
    target_length: float | None,
) -> SurfaceMesh:
    if rcurv <= 0.0:
        raise ValueError("rcurv must be positive for dent-rectangle-hole")
    wx, wy, quads = _dent_rectangle_hole_quads(xl, xu, yl, yu, zl, zu, rcurv)
    return _combine_meshes(
        [
            _axis_rectangle_mesh("z", [xl, yl, zl], wx, wy, target_length),
            *[_quad_mesh(quad, target_length=target_length) for quad in quads],
            _cap_with_rectangle_hole_mesh(xl, xu, yl, yu, zu, domain, target_length),
        ]
    )


def _dent_rectangle_hole_quads(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    rcurv: float,
) -> tuple[float, float, list[list[list[float]]]]:
    wx, wy, wz = xu - xl, yu - yl, zu - zl
    xmidl = 0.5 * (xl + xu) - 0.5 * wx * rcurv
    xmidu = xmidl + wx * rcurv
    ymidl = 0.5 * (yl + yu) - 0.5 * wy * rcurv
    ymidu = ymidl + wy * rcurv
    zmid = zl + 0.5 * wz
    return wx, wy, [
        [[xl, yu, zu], [xmidl, ymidu, zmid], [xmidl, ymidl, zmid], [xl, yl, zu]],
        [[xl, yl, zu], [xmidl, ymidl, zmid], [xmidu, ymidl, zmid], [xu, yl, zu]],
        [[xu, yl, zu], [xmidu, ymidl, zmid], [xmidu, ymidu, zmid], [xu, yu, zu]],
        [[xu, yu, zu], [xmidu, ymidu, zmid], [xmidl, ymidu, zmid], [xl, yu, zu]],
        [[xl, yu, zl], [xmidl, ymidu, zmid], [xmidl, ymidl, zmid], [xl, yl, zl]],
        [[xl, yl, zl], [xmidl, ymidl, zmid], [xmidu, ymidl, zmid], [xu, yl, zl]],
        [[xu, yl, zl], [xmidu, ymidl, zmid], [xmidu, ymidu, zmid], [xu, yu, zl]],
        [[xu, yu, zl], [xmidu, ymidu, zmid], [xmidl, ymidu, zmid], [xl, yu, zl]],
    ]


def _cylinder_hole_mesh(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    domain: tuple[float, float, float],
    target_length: float | None,
) -> SurfaceMesh:
    params = _z_hole_params(xl, xu, yl, yu, zl, zu)
    return _combine_meshes(
        [
            _plane_with_circle_mesh(params.upper, params.radius, "z", domain, target_length=target_length),
            _cylinder_mesh(
                params.lower,
                params.radius,
                params.height,
                "z",
                open_side=True,
                target_length=target_length,
            ),
            _disk_mesh(params.lower, params.radius, "z", target_length=target_length),
        ]
    )


def _hyperboloid_hole_mesh(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    rcurv: float,
    domain: tuple[float, float, float],
    target_length: float | None,
) -> SurfaceMesh:
    if rcurv <= 0.0:
        raise ValueError("rcurv must be positive for hyperboloid-hole")
    params = _z_hole_params(xl, xu, yl, yu, zl, zu)
    min_radius = rcurv * params.radius

    def radius_at(fraction: float) -> float:
        u = 2.0 * fraction - 1.0
        return float(
            np.sqrt(min_radius * min_radius + (params.radius * params.radius - min_radius * min_radius) * u * u)
        )

    return _combine_meshes(
        [
            _plane_with_circle_mesh(params.upper, params.radius, "z", domain, target_length=target_length),
            _axisymmetric_z_mesh(params.lower, params.height, radius_at, target_length=target_length),
            _disk_mesh(params.lower, params.radius, "z", target_length=target_length),
        ]
    )


def _ellipsoid_hole_mesh(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    rcurv: float,
    domain: tuple[float, float, float],
    target_length: float | None,
) -> SurfaceMesh:
    if rcurv <= 0.0:
        raise ValueError("rcurv must be positive for ellipsoid-hole")
    params = _z_hole_params(xl, xu, yl, yu, zl, zu)
    max_radius = rcurv * params.radius

    def radius_at(fraction: float) -> float:
        u = 2.0 * fraction - 1.0
        return float(params.radius + (max_radius - params.radius) * np.sqrt(max(0.0, 1.0 - u * u)))

    return _combine_meshes(
        [
            _plane_with_circle_mesh(params.upper, params.radius, "z", domain, target_length=target_length),
            _axisymmetric_z_mesh(params.lower, params.height, radius_at, target_length=target_length),
            _disk_mesh(params.lower, params.radius, "z", target_length=target_length),
        ]
    )


def _z_hole_params(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
) -> _ZHoleParams:
    x_center = 0.5 * (xl + xu)
    y_center = 0.5 * (yl + yu)
    lower = np.array([x_center, y_center, zl], dtype=np.float64)
    center = np.array([x_center, y_center, 0.5 * (zl + zu)], dtype=np.float64)
    upper = np.array([x_center, y_center, zu], dtype=np.float64)
    return _ZHoleParams(
        lower=lower,
        center=center,
        upper=upper,
        radius=0.5 * (xu - xl),
        height=zu - zl,
    )


def _plane_with_circle_hole_params(
    entry: dict,
    domain: tuple[float, float, float],
) -> Optional[_PlaneCircleHoleParams]:
    zlower = entry.get("plane_with_circle_hole_zlower")
    height = entry.get("plane_with_circle_hole_height")
    radius = entry.get("plane_with_circle_hole_radius")
    if zlower is None or height is None or radius is None:
        return None
    zlower = float(zlower)
    height = float(height)
    radius = float(radius)
    if height <= 0.0 or radius <= 0.0:
        raise ValueError("plane-with-circle-hole height and radius must be positive")
    lower = np.array([0.5 * domain[0], 0.5 * domain[1], zlower], dtype=np.float64)
    upper = lower.copy()
    upper[2] = zlower + height
    return _PlaneCircleHoleParams(lower=lower, upper=upper, radius=radius, height=height)


def _rectangle_shape_primitive(shape: object, tag: int) -> list[FinboundPrimitive]:
    xmin, xmax, ymin, ymax, zmin, zmax = [float(v) for v in shape]
    if abs(zmax - zmin) <= 1.0e-12:
        return [_axis_rectangle_primitive("z", [xmin, ymin, zmin], xmax - xmin, ymax - ymin, tag)]
    if abs(xmax - xmin) <= 1.0e-12:
        return [_axis_rectangle_primitive("x", [xmin, ymin, zmin], ymax - ymin, zmax - zmin, tag)]
    if abs(ymax - ymin) <= 1.0e-12:
        return [_axis_rectangle_primitive("y", [xmin, ymin, zmin], zmax - zmin, xmax - xmin, tag)]
    raise ValueError("rectangle_shape must be flat for finbound primitive export")


def _axis_rectangle_primitive(axis: str, origin: object, w1: float, w2: float, tag: int) -> FinboundPrimitive:
    if w1 <= 0.0 or w2 <= 0.0:
        raise ValueError("rectangle widths must be positive")
    return _primitive(f"rectangle_{axis}", tag, [*_vector3(origin), float(w1), float(w2)])


def _quad_primitives(corners: object, tag: int) -> list[FinboundPrimitive]:
    array = _quad_corners(corners)
    return [
        _primitive("triangle", tag, array[[0, 1, 2], :].reshape(-1).tolist()),
        _primitive("triangle", tag, array[[0, 2, 3], :].reshape(-1).tolist()),
    ]


def _primitive(kind: str, tag: int, params: Iterable[float]) -> FinboundPrimitive:
    return FinboundPrimitive(kind=kind, tag=int(tag), params=tuple(float(value) for value in params))


def _vector3(value: object) -> list[float]:
    values = list(np.asarray(value, dtype=np.float64).reshape(-1))
    if len(values) != 3:
        raise ValueError("expected a 3-vector")
    return [float(v) for v in values]


__all__ = [
    "hole_primitives",
    "hole_surface_mesh",
    "plane_with_circle_hole_primitives",
    "plane_with_circle_hole_surface_mesh",
]
