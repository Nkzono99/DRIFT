from __future__ import annotations

import numpy as np

from drift.io.finbound_builder import axis_rectangle_primitive
from drift.io.finbound_builder import primitive
from drift.io.finbound_builder import quad_primitives
from drift.io.finbound_builder import rectangle_shape_primitives
from drift.io.finbound_builder import vector3
from drift.io.finbound_primitives import FinboundPrimitive
from drift.io.mpiemses_boundary_config import HOLE_BOUNDARY_TYPES
from drift.io.mpiemses_boundary_config import is_axis_boundary_type
from drift.io.mpiemses_hole_primitives import hole_primitives
from drift.io.mpiemses_hole_primitives import plane_with_circle_hole_primitives
from drift.io.mpiemses_shape_params import boundary_circle_params
from drift.io.mpiemses_shape_params import boundary_cylinder_params
from drift.io.mpiemses_shape_params import boundary_disk_params
from drift.io.mpiemses_shape_params import boundary_plane_circle_params
from drift.io.mpiemses_shape_params import boundary_sphere_params
from drift.io.mpiemses_shape_params import entry_value
from drift.io.mpiemses_shape_params import object_cylinder_params
from drift.surface.mesh_primitives import axis_point
from drift.surface.mesh_primitives import box_face_specs
from drift.surface.mesh_primitives import is_degenerate_box


def finbound_primitives_for_object(entry: dict) -> list[FinboundPrimitive]:
    try:
        geotype = int(entry.get("geotype", -1))
    except (TypeError, ValueError):
        return []
    tag = int(entry.get("tag", entry.get("object_id", 0)))
    if geotype in {0, 1}:
        shape = [
            entry.get("xlpc"),
            entry.get("xupc"),
            entry.get("ylpc"),
            entry.get("yupc"),
            entry.get("zlpc"),
            entry.get("zupc"),
        ]
        if any(value is None for value in shape):
            return []
        return _rectangle_or_box_primitives(shape, tag)
    if geotype == 2:
        align = int(entry.get("bdyalign", 3))
        radius = entry.get("bdyradius")
        edge = entry.get("bdyedge")
        coord = entry.get("bdycoord")
        if radius is None or edge is None or coord is None:
            return []
        params = object_cylinder_params(align, float(radius), edge, coord)
        if params is None:
            return []
        return _cylinder_primitives(
            params.origin,
            params.radius,
            params.height,
            params.axis,
            tag,
            open_side=params.open_side,
        )
    if geotype == 3:
        center = entry.get("bdycoord")
        radius = entry.get("bdyradius")
        if center is None or radius is None:
            return []
        return [primitive("sphere", tag, [*vector3(center), float(radius)])]
    return []


def finbound_primitives_for_boundary(
    btype: str,
    entry: dict,
    index: int,
    domain: tuple[float, float, float],
) -> list[FinboundPrimitive]:
    tag = int(entry.get("tag", entry.get("material_tag", index)))
    if btype == "flat-surface":
        z = float(entry_value(entry, "zssurf", 0.0))
        return [axis_rectangle_primitive("z", [0.0, 0.0, z], domain[0], domain[1], tag)]
    if btype in HOLE_BOUNDARY_TYPES:
        return hole_primitives(btype, entry, domain, tag)
    if btype == "plane-with-circle-hole":
        return plane_with_circle_hole_primitives(entry, domain, tag)
    if btype == "rectangle":
        shape = entry_value(entry, "rectangle_shape", None)
        return [] if shape is None else _rectangle_primitives(shape, tag)
    if btype == "rectangle-corners":
        corners = entry_value(entry, "rectangle_corners", None)
        return [] if corners is None else quad_primitives(corners, tag)
    if btype == "cuboid":
        shape = entry_value(entry, "cuboid_shape", None)
        return [] if shape is None else _box_primitives(shape, tag)
    if btype == "sphere":
        params = boundary_sphere_params(entry)
        if params is None:
            return []
        return [primitive("sphere", tag, [*vector3(params.center), params.radius])]
    if is_axis_boundary_type(btype, "cylinder") or is_axis_boundary_type(btype, "open-cylinder"):
        params = boundary_cylinder_params(btype, entry)
        if params is None:
            return []
        return _cylinder_primitives(
            params.origin,
            params.radius,
            params.height,
            params.axis,
            tag,
            open_side=params.open_side,
        )
    if is_axis_boundary_type(btype, "disk"):
        params = boundary_disk_params(btype, entry)
        if params is None:
            return []
        return _annular_disk_primitives(
            params.origin,
            params.height,
            params.radius,
            params.inner_radius,
            params.axis,
            tag,
        )
    if is_axis_boundary_type(btype, "circle"):
        params = boundary_circle_params(btype, entry)
        if params is None:
            return []
        return [primitive(f"circle_{params.axis}", tag, [*vector3(params.center), params.radius])]
    if is_axis_boundary_type(btype, "plane-with-circle"):
        params = boundary_plane_circle_params(btype, entry)
        if params is None:
            return []
        return [primitive(f"plane_circle_hole_{params.axis}", tag, [*vector3(params.center), params.radius])]
    return []


def _rectangle_primitives(shape: object, tag: int) -> list[FinboundPrimitive]:
    values = [float(v) for v in shape]
    widths = [values[1] - values[0], values[3] - values[2], values[5] - values[4]]
    if any(width < 0.0 for width in widths):
        raise ValueError("rectangle_shape upper bounds must be greater than or equal to lower bounds")
    if sum(abs(width) <= 1.0e-12 for width in widths) != 1:
        raise ValueError("rectangle_shape must have exactly one zero-thickness axis")
    return rectangle_shape_primitives(values, tag, require_flat=False)


def _rectangle_or_box_primitives(shape: object, tag: int) -> list[FinboundPrimitive]:
    values = [float(v) for v in shape]
    if is_degenerate_box(values):
        return rectangle_shape_primitives(values, tag, require_flat=False)
    return _box_primitives(values, tag)


def _cylinder_primitives(
    origin: object,
    radius: float,
    height: float,
    axis: str,
    tag: int,
    *,
    open_side: bool,
) -> list[FinboundPrimitive]:
    origin_array = np.asarray(origin, dtype=np.float64)
    if radius <= 0.0:
        raise ValueError("cylinder_radius must be positive")
    if height <= 0.0:
        raise ValueError("cylinder_height must be positive")
    primitives = [primitive(f"cylinder_{axis}", tag, [*vector3(origin_array), radius, height])]
    if not open_side:
        upper = np.asarray(axis_point(origin_array, 0.0, 0.0, height, axis), dtype=np.float64)
        primitives.append(primitive(f"circle_{axis}", tag, [*vector3(origin_array), radius]))
        primitives.append(primitive(f"circle_{axis}", tag, [*vector3(upper), radius]))
    return primitives


def _annular_disk_primitives(
    origin: object,
    height: float,
    outer_radius: float,
    inner_radius: float,
    axis: str,
    tag: int,
) -> list[FinboundPrimitive]:
    origin_array = np.asarray(origin, dtype=np.float64)
    if height <= 0.0:
        raise ValueError("disk_height must be positive")
    if outer_radius <= 0.0:
        raise ValueError("disk_radius must be positive")
    if inner_radius < 0.0 or inner_radius >= outer_radius:
        raise ValueError("disk_inner_radius must be non-negative and smaller than disk_radius")
    upper = np.asarray(axis_point(origin_array, 0.0, 0.0, height, axis), dtype=np.float64)
    primitives = [
        primitive(f"cylinder_{axis}", tag, [*vector3(origin_array), outer_radius, height]),
        primitive(f"donut_{axis}", tag, [*vector3(origin_array), outer_radius, inner_radius]),
        primitive(f"donut_{axis}", tag, [*vector3(upper), outer_radius, inner_radius]),
    ]
    if inner_radius > 1.0e-12:
        primitives.append(primitive(f"cylinder_{axis}", tag, [*vector3(origin_array), inner_radius, height]))
    return primitives


def _box_primitives(shape: object, tag: int) -> list[FinboundPrimitive]:
    return [
        axis_rectangle_primitive(axis, origin, width_a, width_b, tag)
        for axis, origin, width_a, width_b in box_face_specs(shape)
    ]


__all__ = [
    "finbound_primitives_for_boundary",
    "finbound_primitives_for_object",
]
