from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

from drift.surface.geometry import SurfaceMesh


@dataclass(frozen=True)
class SurfaceIntersection:
    face: int
    fraction: float
    position: np.ndarray


@dataclass(frozen=True)
class SurfaceProximity:
    face: int
    position: np.ndarray
    vector: np.ndarray
    distance: float
    normal: np.ndarray


def segment_triangle_intersection(
    start: np.ndarray,
    end: np.ndarray,
    triangle: np.ndarray,
    *,
    tolerance: float = 1.0e-12,
) -> Optional[SurfaceIntersection]:
    direction = end - start
    edge1 = triangle[1] - triangle[0]
    edge2 = triangle[2] - triangle[0]
    h = np.cross(direction, edge2)
    determinant = float(np.dot(edge1, h))
    if abs(determinant) < tolerance:
        return None
    inv_det = 1.0 / determinant
    s = start - triangle[0]
    u = inv_det * float(np.dot(s, h))
    if u < -tolerance or u > 1.0 + tolerance:
        return None
    q = np.cross(s, edge1)
    v = inv_det * float(np.dot(direction, q))
    if v < -tolerance or u + v > 1.0 + tolerance:
        return None
    t = inv_det * float(np.dot(edge2, q))
    if t < -tolerance or t > 1.0 + tolerance:
        return None
    fraction = min(1.0, max(0.0, t))
    return SurfaceIntersection(face=-1, fraction=fraction, position=start + fraction * direction)


def segment_triangle_intersection_fractions(
    start: np.ndarray,
    end: np.ndarray,
    triangles: np.ndarray,
    *,
    tolerance: float = 1.0e-12,
) -> np.ndarray:
    triangle_array = np.asarray(triangles, dtype=np.float64)
    if triangle_array.size == 0:
        return np.empty((0,), dtype=np.float64)
    if triangle_array.ndim != 3 or triangle_array.shape[1:] != (3, 3):
        raise ValueError("triangles must have shape (n, 3, 3)")

    direction = np.asarray(end, dtype=np.float64) - np.asarray(start, dtype=np.float64)
    edge1 = triangle_array[:, 1, :] - triangle_array[:, 0, :]
    edge2 = triangle_array[:, 2, :] - triangle_array[:, 0, :]
    h = np.cross(direction, edge2)
    determinant = np.einsum("ij,ij->i", edge1, h)
    nonparallel = np.abs(determinant) >= tolerance
    inv_det = np.zeros_like(determinant)
    np.divide(1.0, determinant, out=inv_det, where=nonparallel)

    s = np.asarray(start, dtype=np.float64)[None, :] - triangle_array[:, 0, :]
    u = inv_det * np.einsum("ij,ij->i", s, h)
    q = np.cross(s, edge1)
    v = inv_det * np.einsum("j,ij->i", direction, q)
    t = inv_det * np.einsum("ij,ij->i", edge2, q)

    hit = (
        nonparallel
        & (u >= -tolerance)
        & (u <= 1.0 + tolerance)
        & (v >= -tolerance)
        & (u + v <= 1.0 + tolerance)
        & (t >= -tolerance)
        & (t <= 1.0 + tolerance)
    )
    fractions = np.full(triangle_array.shape[0], np.inf, dtype=np.float64)
    fractions[hit] = np.clip(t[hit], 0.0, 1.0)
    return fractions


def first_surface_intersection(
    surface: SurfaceMesh,
    start: np.ndarray,
    end: np.ndarray,
    *,
    ignore_face: Optional[int] = None,
) -> Optional[SurfaceIntersection]:
    best: Optional[SurfaceIntersection] = None
    for face in range(surface.nfaces):
        if ignore_face is not None and face == int(ignore_face):
            continue
        hit = segment_triangle_intersection(start, end, surface.triangle(face))
        if hit is None:
            continue
        candidate = SurfaceIntersection(face=face, fraction=hit.fraction, position=hit.position)
        if best is None or candidate.fraction < best.fraction:
            best = candidate
    return best


def nearest_surface_point(
    surface: SurfaceMesh,
    position: np.ndarray,
    *,
    ignore_face: Optional[int] = None,
) -> Optional[SurfaceProximity]:
    if surface.nfaces == 0:
        return None
    p = np.asarray(position, dtype=np.float64)
    best: Optional[SurfaceProximity] = None
    for face in range(surface.nfaces):
        if ignore_face is not None and face == int(ignore_face):
            continue
        closest = closest_point_on_triangle(p, surface.triangle(face))
        vector = p - closest
        distance = float(np.linalg.norm(vector))
        if best is None or distance < best.distance:
            best = SurfaceProximity(
                face=face,
                position=closest,
                vector=vector,
                distance=distance,
                normal=surface.face_normal[face],
            )
    return best


def closest_point_on_triangle(point: np.ndarray, triangle: np.ndarray) -> np.ndarray:
    p = np.asarray(point, dtype=np.float64)
    a = triangle[0]
    b = triangle[1]
    c = triangle[2]
    ab = b - a
    ac = c - a
    ap = p - a
    d1 = float(np.dot(ab, ap))
    d2 = float(np.dot(ac, ap))
    if d1 <= 0.0 and d2 <= 0.0:
        return a.copy()

    bp = p - b
    d3 = float(np.dot(ab, bp))
    d4 = float(np.dot(ac, bp))
    if d3 >= 0.0 and d4 <= d3:
        return b.copy()

    vc = d1 * d4 - d3 * d2
    if vc <= 0.0 and d1 >= 0.0 and d3 <= 0.0:
        v = d1 / (d1 - d3)
        return a + v * ab

    cp = p - c
    d5 = float(np.dot(ab, cp))
    d6 = float(np.dot(ac, cp))
    if d6 >= 0.0 and d5 <= d6:
        return c.copy()

    vb = d5 * d2 - d1 * d6
    if vb <= 0.0 and d2 >= 0.0 and d6 <= 0.0:
        w = d2 / (d2 - d6)
        return a + w * ac

    va = d3 * d6 - d5 * d4
    if va <= 0.0 and (d4 - d3) >= 0.0 and (d5 - d6) >= 0.0:
        w = (d4 - d3) / ((d4 - d3) + (d5 - d6))
        return b + w * (c - b)

    denom = va + vb + vc
    if abs(denom) <= np.finfo(np.float64).tiny:
        return a.copy()
    v = vb / denom
    w = vc / denom
    return a + ab * v + ac * w


__all__ = [
    "SurfaceIntersection",
    "SurfaceProximity",
    "closest_point_on_triangle",
    "first_surface_intersection",
    "nearest_surface_point",
    "segment_triangle_intersection",
    "segment_triangle_intersection_fractions",
]
