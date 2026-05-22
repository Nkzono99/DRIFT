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


def quad_corners(corners: object) -> np.ndarray:
    array = np.asarray(corners, dtype=np.float64)
    if array.shape == (3, 4):
        array = array.T
    if array.shape != (4, 3):
        raise ValueError("rectangle_corners must have shape (3,4) or (4,3)")
    return array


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
    "axis_point",
    "circular_segment_count",
    "combine_meshes",
    "mesh_resolution",
    "plane_axes",
    "quad_corners",
    "rectangle_radial_extent",
    "segment_count",
]
