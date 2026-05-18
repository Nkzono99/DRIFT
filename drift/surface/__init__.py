"""Surface geometry and impact handling."""

from .geometry import SurfaceMesh
from .impact import ImpactEvent
from .signed_distance import SurfaceIntersection, first_surface_intersection, segment_triangle_intersection

__all__ = [
    "ImpactEvent",
    "SurfaceIntersection",
    "SurfaceMesh",
    "first_surface_intersection",
    "segment_triangle_intersection",
]
