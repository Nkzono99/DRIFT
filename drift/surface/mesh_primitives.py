from __future__ import annotations

import numpy as np

from drift.surface.geometry import SurfaceMesh
from drift.surface.mesh_helpers import axis_point
from drift.surface.mesh_helpers import circular_segment_count
from drift.surface.mesh_helpers import combine_meshes
from drift.surface.mesh_helpers import mesh_resolution
from drift.surface.mesh_helpers import quad_corners
from drift.surface.mesh_helpers import segment_count
from drift.surface.mesh_axisymmetric import annular_disk_mesh
from drift.surface.mesh_axisymmetric import axisymmetric_z_mesh
from drift.surface.mesh_axisymmetric import cylinder_mesh
from drift.surface.mesh_axisymmetric import disk_mesh
from drift.surface.mesh_axisymmetric import sphere_mesh
from drift.surface.mesh_plane_holes import plane_with_circle_mesh


def rectangle_mesh(shape: object, target_length: float | None) -> SurfaceMesh:
    values = [float(v) for v in shape]
    widths = [values[1] - values[0], values[3] - values[2], values[5] - values[4]]
    if any(width < 0.0 for width in widths):
        raise ValueError("rectangle_shape upper bounds must be greater than or equal to lower bounds")
    if sum(abs(width) <= 1.0e-12 for width in widths) != 1:
        raise ValueError("rectangle_shape must have exactly one zero-thickness axis")
    if any(0.0 < width <= 1.0e-12 for width in widths):
        raise ValueError("rectangle_shape non-flat widths must be positive")
    return rectangle_plane(values, target_length=target_length)


def rectangle_or_box_mesh(shape: object, target_length: float | None) -> SurfaceMesh:
    values = [float(v) for v in shape]
    if is_degenerate_box(values):
        return rectangle_plane(values, target_length=target_length)
    return box_mesh(values, target_length=target_length)


def is_degenerate_box(values: list[float]) -> bool:
    return (
        abs(values[1] - values[0]) <= 1.0e-12
        or abs(values[3] - values[2]) <= 1.0e-12
        or abs(values[5] - values[4]) <= 1.0e-12
    )


def rectangle_plane(shape: object, *, target_length: float | None = None) -> SurfaceMesh:
    xmin, xmax, ymin, ymax, zmin, zmax = [float(v) for v in shape]
    if abs(zmax - zmin) <= 1.0e-12:
        return axis_rectangle_grid("z", [xmin, ymin, zmin], xmax - xmin, ymax - ymin, target_length)
    if abs(xmax - xmin) <= 1.0e-12:
        return axis_rectangle_grid("x", [xmin, ymin, zmin], ymax - ymin, zmax - zmin, target_length)
    return axis_rectangle_grid("y", [xmin, ymin, zmin], zmax - zmin, xmax - xmin, target_length)


def quad_mesh(corners: object, *, target_length: float | None = None) -> SurfaceMesh:
    array = quad_corners(corners)
    nu = segment_count(
        max(float(np.linalg.norm(array[1] - array[0])), float(np.linalg.norm(array[2] - array[3]))),
        target_length,
    )
    nv = segment_count(
        max(float(np.linalg.norm(array[3] - array[0])), float(np.linalg.norm(array[2] - array[1]))),
        target_length,
    )
    vertices = []
    for iv in range(nv + 1):
        v = iv / nv
        left = (1.0 - v) * array[0] + v * array[3]
        right = (1.0 - v) * array[1] + v * array[2]
        for iu in range(nu + 1):
            u = iu / nu
            vertices.append(((1.0 - u) * left + u * right).tolist())
    faces = []
    stride = nu + 1
    for iv in range(nv):
        for iu in range(nu):
            a = iv * stride + iu
            b = a + 1
            c = a + stride + 1
            d = a + stride
            faces.append([a, b, c])
            faces.append([a, c, d])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces, dtype=np.int64))


def axis_rectangle_mesh(
    axis: str,
    origin: object,
    w1: float,
    w2: float,
    target_length: float | None,
) -> SurfaceMesh:
    x, y, z = [float(v) for v in origin]
    if w1 <= 0.0 or w2 <= 0.0:
        raise ValueError("rectangle widths must be positive")
    if axis == "x":
        return rectangle_plane([x, x, y, y + w1, z, z + w2], target_length=target_length)
    if axis == "y":
        return rectangle_plane([x, x + w2, y, y, z, z + w1], target_length=target_length)
    return rectangle_plane([x, x + w1, y, y + w2, z, z], target_length=target_length)


def axis_rectangle_grid(
    axis: str,
    origin: object,
    w1: float,
    w2: float,
    target_length: float | None,
    *,
    segments: tuple[int, int] | None = None,
) -> SurfaceMesh:
    origin_array = np.asarray(origin, dtype=np.float64)
    if w1 < 0.0 or w2 < 0.0:
        raise ValueError("rectangle widths must be non-negative")
    n1, n2 = segments if segments is not None else (segment_count(w1, target_length), segment_count(w2, target_length))
    vertices = []
    for i2 in range(n2 + 1):
        b = w2 * i2 / n2
        for i1 in range(n1 + 1):
            a = w1 * i1 / n1
            vertices.append(axis_point(origin_array, a, b, 0.0, axis))
    faces = []
    stride = n1 + 1
    for i2 in range(n2):
        for i1 in range(n1):
            a = i2 * stride + i1
            b = a + 1
            c = a + stride + 1
            d = a + stride
            faces.append([a, b, c])
            faces.append([a, c, d])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces, dtype=np.int64))


def optional_rectangle_plane(shape: object, target_length: float | None) -> SurfaceMesh | None:
    xmin, xmax, ymin, ymax, zmin, zmax = [float(v) for v in shape]
    widths = [abs(xmax - xmin), abs(ymax - ymin), abs(zmax - zmin)]
    if sum(width <= 1.0e-12 for width in widths) != 1:
        return None
    if any(0.0 < width <= 1.0e-12 for width in widths):
        return None
    if xmax < xmin or ymax < ymin or zmax < zmin:
        return None
    return rectangle_plane(shape, target_length=target_length)


def cap_with_rectangle_hole_mesh(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    z: float,
    domain: tuple[float, float, float],
    target_length: float | None,
) -> SurfaceMesh:
    xmin, xmax = 0.0, float(domain[0])
    ymin, ymax = 0.0, float(domain[1])
    pieces = [
        optional_rectangle_plane([xmin, xmax, ymin, yl, z, z], target_length),
        optional_rectangle_plane([xmin, xl, yl, yu, z, z], target_length),
        optional_rectangle_plane([xu, xmax, yl, yu, z, z], target_length),
        optional_rectangle_plane([xmin, xmax, yu, ymax, z, z], target_length),
    ]
    return combine_meshes([piece for piece in pieces if piece is not None])


def box_mesh(shape: object, *, target_length: float | None = None) -> SurfaceMesh:
    return combine_meshes(
        [
            axis_rectangle_mesh(axis, origin, width_a, width_b, target_length)
            for axis, origin, width_a, width_b in box_face_specs(shape)
        ]
    )


def box_face_specs(shape: object) -> list[tuple[str, list[float], float, float]]:
    xmin, xmax, ymin, ymax, zmin, zmax = [float(v) for v in shape]
    return [
        ("z", [xmin, ymin, zmin], xmax - xmin, ymax - ymin),
        ("z", [xmin, ymin, zmax], xmax - xmin, ymax - ymin),
        ("x", [xmin, ymin, zmin], ymax - ymin, zmax - zmin),
        ("x", [xmax, ymin, zmin], ymax - ymin, zmax - zmin),
        ("y", [xmin, ymin, zmin], zmax - zmin, xmax - xmin),
        ("y", [xmin, ymax, zmin], zmax - zmin, xmax - xmin),
    ]


__all__ = [
    "annular_disk_mesh",
    "axis_point",
    "axis_rectangle_mesh",
    "axisymmetric_z_mesh",
    "box_face_specs",
    "box_mesh",
    "cap_with_rectangle_hole_mesh",
    "combine_meshes",
    "cylinder_mesh",
    "disk_mesh",
    "mesh_resolution",
    "plane_with_circle_mesh",
    "quad_corners",
    "quad_mesh",
    "rectangle_mesh",
    "rectangle_or_box_mesh",
    "rectangle_plane",
    "sphere_mesh",
]
