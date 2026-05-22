from __future__ import annotations

from typing import Optional

import numpy as np

from drift.io.mpiemses_hole_params import dent_rectangle_hole_quads as _dent_rectangle_hole_quads
from drift.io.mpiemses_hole_params import hole_extent as _hole_extent
from drift.io.mpiemses_hole_params import plane_with_circle_hole_params as _plane_with_circle_hole_params
from drift.io.mpiemses_hole_params import z_hole_params as _z_hole_params
from drift.surface.geometry import SurfaceMesh
from drift.surface.mesh_primitives import axis_rectangle_mesh as _axis_rectangle_mesh
from drift.surface.mesh_primitives import axisymmetric_z_mesh as _axisymmetric_z_mesh
from drift.surface.mesh_primitives import cap_with_rectangle_hole_mesh as _cap_with_rectangle_hole_mesh
from drift.surface.mesh_primitives import combine_meshes as _combine_meshes
from drift.surface.mesh_primitives import cylinder_mesh as _cylinder_mesh
from drift.surface.mesh_primitives import disk_mesh as _disk_mesh
from drift.surface.mesh_primitives import plane_with_circle_mesh as _plane_with_circle_mesh
from drift.surface.mesh_primitives import quad_mesh as _quad_mesh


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


__all__ = [
    "hole_surface_mesh",
    "plane_with_circle_hole_surface_mesh",
]
