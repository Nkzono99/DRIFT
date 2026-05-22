from __future__ import annotations

import numpy as np

from drift.surface.geometry import SurfaceMesh
from drift.surface.mesh_helpers import axis_point
from drift.surface.mesh_helpers import circular_segment_count
from drift.surface.mesh_helpers import combine_meshes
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


__all__ = [
    "annular_disk_mesh",
    "annulus_cap_mesh",
    "axisymmetric_z_mesh",
    "cylinder_mesh",
    "disk_mesh",
    "sphere_mesh",
]
