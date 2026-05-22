from __future__ import annotations

import numpy as np

from drift.surface.geometry import SurfaceMesh
from drift.surface.mesh_helpers import axis_point
from drift.surface.mesh_helpers import circular_segment_count
from drift.surface.mesh_helpers import combine_meshes
from drift.surface.mesh_helpers import plane_axes
from drift.surface.mesh_helpers import rectangle_radial_extent
from drift.surface.mesh_helpers import segment_count


def sphere_mesh(
    center: object,
    radius: float,
    *,
    target_length: float | None = None,
    ntheta: int = 12,
    nphi: int = 24,
) -> SurfaceMesh:
    if target_length is not None:
        ntheta = segment_count(np.pi * radius, target_length, minimum=4)
        nphi = circular_segment_count(radius, target_length, minimum=8)
    center_array = np.asarray(center, dtype=np.float64)
    vertices = [[center_array[0], center_array[1], center_array[2] + radius]]
    for itheta in range(1, ntheta):
        theta = np.pi * itheta / ntheta
        for iphi in range(nphi):
            phi = 2.0 * np.pi * iphi / nphi
            vertices.append(
                [
                    center_array[0] + radius * np.sin(theta) * np.cos(phi),
                    center_array[1] + radius * np.sin(theta) * np.sin(phi),
                    center_array[2] + radius * np.cos(theta),
                ]
            )
    bottom = len(vertices)
    vertices.append([center_array[0], center_array[1], center_array[2] - radius])
    faces = []
    for iphi in range(nphi):
        faces.append([0, 1 + iphi, 1 + ((iphi + 1) % nphi)])
    for itheta in range(ntheta - 2):
        row = 1 + itheta * nphi
        next_row = row + nphi
        for iphi in range(nphi):
            faces.append([row + iphi, next_row + iphi, next_row + ((iphi + 1) % nphi)])
            faces.append([row + iphi, next_row + ((iphi + 1) % nphi), row + ((iphi + 1) % nphi)])
    last_row = 1 + (ntheta - 2) * nphi
    for iphi in range(nphi):
        faces.append([last_row + iphi, bottom, last_row + ((iphi + 1) % nphi)])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces))


def axisymmetric_z_mesh(
    origin: object,
    height: float,
    radius_at,
    *,
    nz: int = 12,
    nphi: int = 32,
    target_length: float | None = None,
) -> SurfaceMesh:
    origin_array = np.asarray(origin, dtype=np.float64)
    if height <= 0.0:
        raise ValueError("axisymmetric surface height must be positive")
    if target_length is not None:
        sample_radii = [float(radius_at(i / 16)) for i in range(17)]
        nz = segment_count(height, target_length, minimum=1)
        nphi = circular_segment_count(max(sample_radii), target_length, minimum=8)
    vertices = []
    for iz in range(nz + 1):
        fraction = iz / nz
        radius = float(radius_at(fraction))
        z = height * fraction
        for iphi in range(nphi):
            phi = 2.0 * np.pi * iphi / nphi
            vertices.append(axis_point(origin_array, radius * np.cos(phi), radius * np.sin(phi), z, "z"))
    faces = []
    for iz in range(nz):
        row = iz * nphi
        next_row = row + nphi
        for iphi in range(nphi):
            a = row + iphi
            b = row + ((iphi + 1) % nphi)
            c = next_row + ((iphi + 1) % nphi)
            d = next_row + iphi
            faces.append([a, b, c])
            faces.append([a, c, d])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces))


def cylinder_mesh(
    origin: object,
    radius: float,
    height: float,
    axis: str,
    *,
    nphi: int = 24,
    target_length: float | None = None,
    open_side: bool = False,
) -> SurfaceMesh:
    origin_array = np.asarray(origin, dtype=np.float64)
    vertices = []
    nz = segment_count(height, target_length)
    if target_length is not None:
        nphi = circular_segment_count(radius, target_length, minimum=8)
    for iz in range(nz + 1):
        z = height * iz / nz
        for iphi in range(nphi):
            phi = 2.0 * np.pi * iphi / nphi
            vertices.append(axis_point(origin_array, radius * np.cos(phi), radius * np.sin(phi), z, axis))
    faces = []
    for iz in range(nz):
        row = iz * nphi
        next_row = row + nphi
        for iphi in range(nphi):
            a = row + iphi
            b = row + ((iphi + 1) % nphi)
            c = next_row + ((iphi + 1) % nphi)
            d = next_row + iphi
            faces.append([a, b, c])
            faces.append([a, c, d])
    if not open_side:
        bottom_center = len(vertices)
        top_center = bottom_center + 1
        vertices.append(axis_point(origin_array, 0.0, 0.0, 0.0, axis))
        vertices.append(axis_point(origin_array, 0.0, 0.0, height, axis))
        top_row = nz * nphi
        for iphi in range(nphi):
            faces.append([bottom_center, (iphi + 1) % nphi, iphi])
            faces.append([top_center, top_row + iphi, top_row + ((iphi + 1) % nphi)])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces))


def disk_mesh(
    center: object,
    radius: float,
    axis: str,
    *,
    target_length: float | None = None,
    nphi: int = 24,
) -> SurfaceMesh:
    center_array = np.asarray(center, dtype=np.float64)
    if target_length is not None:
        nphi = circular_segment_count(radius, target_length, minimum=8)
    nr = segment_count(radius, target_length)
    vertices = [center_array.tolist()]
    for ir in range(1, nr + 1):
        r = radius * ir / nr
        for iphi in range(nphi):
            phi = 2.0 * np.pi * iphi / nphi
            vertices.append(axis_point(center_array, r * np.cos(phi), r * np.sin(phi), 0.0, axis))
    faces = []
    for iphi in range(nphi):
        faces.append([0, 1 + iphi, 1 + ((iphi + 1) % nphi)])
    for ir in range(1, nr):
        inner = 1 + (ir - 1) * nphi
        outer = 1 + ir * nphi
        for iphi in range(nphi):
            a = inner + iphi
            b = inner + ((iphi + 1) % nphi)
            c = outer + ((iphi + 1) % nphi)
            d = outer + iphi
            faces.append([a, b, c])
            faces.append([a, c, d])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces))


def annulus_cap_mesh(
    center: object,
    outer_radius: float,
    inner_radius: float,
    axis: str,
    *,
    target_length: float | None = None,
    nphi: int = 32,
) -> SurfaceMesh:
    center_array = np.asarray(center, dtype=np.float64)
    if outer_radius <= 0.0:
        raise ValueError("disk_radius must be positive")
    if inner_radius < 0.0 or inner_radius >= outer_radius:
        raise ValueError("disk_inner_radius must be non-negative and smaller than disk_radius")
    if inner_radius <= 1.0e-12:
        return disk_mesh(center_array, outer_radius, axis, target_length=target_length, nphi=nphi)
    if target_length is not None:
        nphi = circular_segment_count(outer_radius, target_length, minimum=8)
    nr = segment_count(outer_radius - inner_radius, target_length)
    vertices = []
    for ir in range(nr + 1):
        radius = inner_radius + (outer_radius - inner_radius) * ir / nr
        for iphi in range(nphi):
            phi = 2.0 * np.pi * iphi / nphi
            vertices.append(axis_point(center_array, radius * np.cos(phi), radius * np.sin(phi), 0.0, axis))
    faces = []
    for ir in range(nr):
        inner = ir * nphi
        outer = (ir + 1) * nphi
        for iphi in range(nphi):
            inner_a = inner + iphi
            inner_b = inner + ((iphi + 1) % nphi)
            outer_a = outer + iphi
            outer_b = outer + ((iphi + 1) % nphi)
            faces.append([inner_a, outer_a, outer_b])
            faces.append([inner_a, outer_b, inner_b])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces))


def annular_disk_mesh(
    origin: object,
    height: float,
    outer_radius: float,
    inner_radius: float,
    axis: str,
    *,
    target_length: float | None = None,
) -> SurfaceMesh:
    origin_array = np.asarray(origin, dtype=np.float64)
    if height <= 0.0:
        raise ValueError("disk_height must be positive")
    if outer_radius <= 0.0:
        raise ValueError("disk_radius must be positive")
    if inner_radius < 0.0 or inner_radius >= outer_radius:
        raise ValueError("disk_inner_radius must be non-negative and smaller than disk_radius")
    upper = np.asarray(axis_point(origin_array, 0.0, 0.0, height, axis), dtype=np.float64)
    pieces = [
        cylinder_mesh(origin_array, outer_radius, height, axis, open_side=True, target_length=target_length),
        annulus_cap_mesh(origin_array, outer_radius, inner_radius, axis, target_length=target_length),
        annulus_cap_mesh(upper, outer_radius, inner_radius, axis, target_length=target_length),
    ]
    if inner_radius > 1.0e-12:
        pieces.append(cylinder_mesh(origin_array, inner_radius, height, axis, open_side=True, target_length=target_length))
    return combine_meshes(pieces)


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


__all__ = [
    "annular_disk_mesh",
    "annulus_cap_mesh",
    "axis_plane_with_circle_grid",
    "axisymmetric_z_mesh",
    "cylinder_mesh",
    "disk_mesh",
    "plane_with_circle_mesh",
    "sphere_mesh",
]
