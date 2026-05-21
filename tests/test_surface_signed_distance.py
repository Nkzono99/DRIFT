from __future__ import annotations

import unittest

import numpy as np

from drift.surface.geometry import SurfaceMesh
from drift.surface.signed_distance import (
    nearest_surface_point,
    segment_triangle_intersection,
    segment_triangle_intersection_fractions,
)


def make_surface() -> SurfaceMesh:
    vertices = np.array(
        [
            [-1.0, -1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 1.0, 0.0],
            [-1.0, 1.0, 0.0],
        ],
        dtype=np.float64,
    )
    faces = np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int64)
    return SurfaceMesh.from_arrays(vertices=vertices, faces=faces)


class SurfaceGeometryTests(unittest.TestCase):
    def test_nearest_surface_point_finds_triangle_projection(self) -> None:
        surface = make_surface()
        proximity = nearest_surface_point(surface, np.array([0.25, -0.25, 0.5], dtype=np.float64))
        self.assertIsNotNone(proximity)
        assert proximity is not None
        np.testing.assert_allclose(proximity.position, [0.25, -0.25, 0.0])
        np.testing.assert_allclose(proximity.vector, [0.0, 0.0, 0.5])
        self.assertAlmostEqual(proximity.distance, 0.5)


class CollisionTests(unittest.TestCase):
    def test_segment_triangle_intersection(self) -> None:
        triangle = make_surface().triangle(0)
        hit = segment_triangle_intersection(
            np.array([0.0, 0.0, 1.0]),
            np.array([0.0, 0.0, -1.0]),
            triangle,
        )
        self.assertIsNotNone(hit)
        assert hit is not None
        np.testing.assert_allclose(hit.position, [0.0, 0.0, 0.0])

    def test_segment_triangle_intersection_fractions_vectorized(self) -> None:
        triangles = np.array(
            [
                [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
                [[0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0]],
            ],
            dtype=np.float64,
        )
        fractions = segment_triangle_intersection_fractions(
            np.array([0.25, 0.25, -1.0], dtype=np.float64),
            np.array([0.25, 0.25, 0.5], dtype=np.float64),
            triangles,
        )
        np.testing.assert_allclose(fractions[0], 2.0 / 3.0)
        self.assertFalse(np.isfinite(fractions[1]))
