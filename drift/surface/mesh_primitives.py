from __future__ import annotations

import numpy as np

from drift.surface.geometry import SurfaceMesh


_MAX_CIRCULAR_SEGMENTS = 2048
_MAX_LINEAR_SEGMENTS = 2048


def mesh_resolution(target_length: float | None) -> float | None:
    if target_length is None:
        return None
    value = float(target_length)
    if value <= 0.0:
        return None
    return value


def segment_count(length: float, target_length: float | None, *, minimum: int = 1) -> int:
    if target_length is None:
        return max(1, int(minimum))
    return min(_MAX_LINEAR_SEGMENTS, max(int(minimum), int(np.ceil(float(length) / float(target_length)))))


def circular_segment_count(radius: float, target_length: float | None, *, minimum: int) -> int:
    if target_length is None:
        return max(3, int(minimum))
    circumference = 2.0 * np.pi * float(radius)
    return min(
        _MAX_CIRCULAR_SEGMENTS,
        max(8, int(minimum), int(np.ceil(circumference / float(target_length)))),
    )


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


def quad_corners(corners: object) -> np.ndarray:
    array = np.asarray(corners, dtype=np.float64)
    if array.shape == (3, 4):
        array = array.T
    if array.shape != (4, 3):
        raise ValueError("rectangle_corners must have shape (3,4) or (4,3)")
    return array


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
) -> SurfaceMesh:
    origin_array = np.asarray(origin, dtype=np.float64)
    if w1 < 0.0 or w2 < 0.0:
        raise ValueError("rectangle widths must be non-negative")
    n1 = segment_count(w1, target_length)
    n2 = segment_count(w2, target_length)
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


def plane_axes(axis: str) -> tuple[int, int]:
    if axis == "x":
        return (1, 2)
    if axis == "y":
        return (0, 2)
    if axis == "z":
        return (0, 1)
    raise ValueError(f"unsupported axis {axis!r}")


def rectangle_radial_extent(
    c: float,
    s: float,
    a_min: float,
    a_max: float,
    b_min: float,
    b_max: float,
) -> float:
    candidates = []
    eps = 1.0e-12
    if c > eps:
        candidates.append(a_max / c)
    elif c < -eps:
        candidates.append(a_min / c)
    if s > eps:
        candidates.append(b_max / s)
    elif s < -eps:
        candidates.append(b_min / s)
    positive = [value for value in candidates if value > 0.0]
    return min(positive) if positive else 0.0


def axis_point(origin: np.ndarray, a: float, b: float, t: float, axis: str) -> list[float]:
    if axis == "x":
        return [origin[0] + t, origin[1] + a, origin[2] + b]
    if axis == "y":
        return [origin[0] + a, origin[1] + t, origin[2] + b]
    if axis == "z":
        return [origin[0] + a, origin[1] + b, origin[2] + t]
    raise ValueError(f"unsupported axis {axis!r}")


def combine_meshes(meshes: list[SurfaceMesh]) -> SurfaceMesh:
    meshes = [mesh for mesh in meshes if mesh.nfaces > 0]
    if not meshes:
        return SurfaceMesh.empty()
    vertices = []
    faces = []
    offset = 0
    for mesh in meshes:
        vertices.append(mesh.vertices)
        faces.append(mesh.faces + offset)
        offset += mesh.vertices.shape[0]
    return SurfaceMesh.from_arrays(vertices=np.vstack(vertices), faces=np.vstack(faces))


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
