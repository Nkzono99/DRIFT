from __future__ import annotations

import numpy as np

from drift.surface.geometry import SurfaceMesh
from drift.surface.mesh_helpers import axis_point
from drift.surface.mesh_helpers import plane_axes
from drift.surface.mesh_helpers import rectangle_radial_extent
from drift.surface.mesh_helpers import segment_count


def plane_with_circle_mesh(
    origin: object,
    radius: float,
    axis: str,
    domain: tuple[float, float, float],
    *,
    target_length: float | None = None,
    nphi: int = 32,
) -> SurfaceMesh:
    origin_array = np.asarray(origin, dtype=np.float64)
    plane_axis_indices = plane_axes(axis)
    a_min = -float(origin_array[plane_axis_indices[0]])
    a_max = float(domain[plane_axis_indices[0]]) - float(origin_array[plane_axis_indices[0]])
    b_min = -float(origin_array[plane_axis_indices[1]])
    b_max = float(domain[plane_axis_indices[1]]) - float(origin_array[plane_axis_indices[1]])
    if a_min >= a_max or b_min >= b_max or radius <= 0.0:
        return SurfaceMesh.empty()
    if target_length is not None:
        return axis_plane_with_circle_grid(
            origin_array,
            radius,
            axis,
            a_min,
            a_max,
            b_min,
            b_max,
            target_length,
        )

    vertices = []
    for iphi in range(nphi):
        phi = 2.0 * np.pi * iphi / nphi
        c = float(np.cos(phi))
        s = float(np.sin(phi))
        vertices.append(axis_point(origin_array, radius * c, radius * s, 0.0, axis))
    for iphi in range(nphi):
        phi = 2.0 * np.pi * iphi / nphi
        c = float(np.cos(phi))
        s = float(np.sin(phi))
        outer_radius = max(radius, rectangle_radial_extent(c, s, a_min, a_max, b_min, b_max))
        vertices.append(axis_point(origin_array, outer_radius * c, outer_radius * s, 0.0, axis))

    faces = []
    for iphi in range(nphi):
        inner_a = iphi
        inner_b = (iphi + 1) % nphi
        outer_a = nphi + iphi
        outer_b = nphi + ((iphi + 1) % nphi)
        faces.append([inner_a, outer_a, outer_b])
        faces.append([inner_a, outer_b, inner_b])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces))


def axis_plane_with_circle_grid(
    origin: np.ndarray,
    radius: float,
    axis: str,
    a_min: float,
    a_max: float,
    b_min: float,
    b_max: float,
    target_length: float,
) -> SurfaceMesh:
    na = segment_count(a_max - a_min, target_length)
    nb = segment_count(b_max - b_min, target_length)
    vertices = []
    for ib in range(nb + 1):
        b = b_min + (b_max - b_min) * ib / nb
        for ia in range(na + 1):
            a = a_min + (a_max - a_min) * ia / na
            vertices.append(axis_point(origin, a, b, 0.0, axis))
    faces = []
    stride = na + 1
    radius2 = radius * radius
    for ib in range(nb):
        bc = b_min + (b_max - b_min) * (ib + 0.5) / nb
        for ia in range(na):
            ac = a_min + (a_max - a_min) * (ia + 0.5) / na
            if ac * ac + bc * bc < radius2:
                continue
            a = ib * stride + ia
            b = a + 1
            c = a + stride + 1
            d = a + stride
            faces.append([a, b, c])
            faces.append([a, c, d])
    if not faces:
        return SurfaceMesh.empty()
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces, dtype=np.int64))


__all__ = ["axis_plane_with_circle_grid", "plane_with_circle_mesh"]
