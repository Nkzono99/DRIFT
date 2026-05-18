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
        if best is None or hit.fraction < best.fraction:
            best = SurfaceIntersection(face=face, fraction=hit.fraction, position=hit.position)
    return best


__all__ = ["SurfaceIntersection", "first_surface_intersection", "segment_triangle_intersection"]
