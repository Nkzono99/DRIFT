from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np


def _as_float_array(values: object, *, name: str, ndim: int) -> np.ndarray:
    array = np.asarray(values, dtype=np.float64)
    if array.ndim != ndim:
        raise ValueError(f"{name} must be {ndim}D")
    return np.ascontiguousarray(array)


def _as_int_array(values: object, *, name: str, ndim: int) -> np.ndarray:
    array = np.asarray(values, dtype=np.int64)
    if array.ndim != ndim:
        raise ValueError(f"{name} must be {ndim}D")
    return np.ascontiguousarray(array)


def compute_face_geometry(vertices: np.ndarray, faces: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if faces.size == 0:
        return (
            np.empty((0, 3), dtype=np.float64),
            np.empty((0,), dtype=np.float64),
            np.empty((0, 3), dtype=np.float64),
        )

    triangles = vertices[faces]
    centers = triangles.mean(axis=1)
    cross = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
    double_area = np.linalg.norm(cross, axis=1)
    area = 0.5 * double_area
    normals = np.zeros_like(cross)
    nonzero = double_area > 0.0
    normals[nonzero] = cross[nonzero] / double_area[nonzero, None]
    return centers, area, normals


@dataclass(frozen=True)
class SurfaceMesh:
    vertices: np.ndarray
    faces: np.ndarray
    face_center: np.ndarray
    face_area: np.ndarray
    face_normal: np.ndarray
    surface_phi: np.ndarray
    surface_charge_density: np.ndarray
    illumination_flag: np.ndarray
    solar_incidence_angle: np.ndarray

    @classmethod
    def empty(cls) -> "SurfaceMesh":
        return cls(
            vertices=np.empty((0, 3), dtype=np.float64),
            faces=np.empty((0, 3), dtype=np.int64),
            face_center=np.empty((0, 3), dtype=np.float64),
            face_area=np.empty((0,), dtype=np.float64),
            face_normal=np.empty((0, 3), dtype=np.float64),
            surface_phi=np.empty((0,), dtype=np.float64),
            surface_charge_density=np.empty((0,), dtype=np.float64),
            illumination_flag=np.empty((0,), dtype=np.int8),
            solar_incidence_angle=np.empty((0,), dtype=np.float64),
        )

    @classmethod
    def from_arrays(
        cls,
        *,
        vertices: object,
        faces: object,
        face_center: Optional[object] = None,
        face_area: Optional[object] = None,
        face_normal: Optional[object] = None,
        surface_phi: Optional[object] = None,
        surface_charge_density: Optional[object] = None,
        illumination_flag: Optional[object] = None,
        solar_incidence_angle: Optional[object] = None,
    ) -> "SurfaceMesh":
        vertex_array = _as_float_array(vertices, name="vertices", ndim=2)
        face_array = _as_int_array(faces, name="faces", ndim=2)
        if vertex_array.shape[1] != 3:
            raise ValueError("vertices must have shape (n_vertices, 3)")
        if face_array.shape[1] != 3:
            raise ValueError("faces must have shape (n_faces, 3)")

        computed_center, computed_area, computed_normal = compute_face_geometry(vertex_array, face_array)
        nfaces = face_array.shape[0]

        center = computed_center if face_center is None else _as_float_array(face_center, name="face_center", ndim=2)
        area = computed_area if face_area is None else _as_float_array(face_area, name="face_area", ndim=1)
        normal = computed_normal if face_normal is None else _as_float_array(face_normal, name="face_normal", ndim=2)
        phi = np.zeros(nfaces, dtype=np.float64) if surface_phi is None else _as_float_array(surface_phi, name="surface_phi", ndim=1)
        sigma = (
            np.zeros(nfaces, dtype=np.float64)
            if surface_charge_density is None
            else _as_float_array(surface_charge_density, name="surface_charge_density", ndim=1)
        )
        illum = (
            np.ones(nfaces, dtype=np.int8)
            if illumination_flag is None
            else np.asarray(illumination_flag, dtype=np.int8)
        )
        incidence = (
            np.zeros(nfaces, dtype=np.float64)
            if solar_incidence_angle is None
            else _as_float_array(solar_incidence_angle, name="solar_incidence_angle", ndim=1)
        )

        if center.shape != (nfaces, 3):
            raise ValueError("face_center must have shape (n_faces, 3)")
        if normal.shape != (nfaces, 3):
            raise ValueError("face_normal must have shape (n_faces, 3)")
        for name, array in [
            ("face_area", area),
            ("surface_phi", phi),
            ("surface_charge_density", sigma),
            ("illumination_flag", illum),
            ("solar_incidence_angle", incidence),
        ]:
            if array.shape != (nfaces,):
                raise ValueError(f"{name} must have shape (n_faces,)")

        return cls(
            vertices=vertex_array,
            faces=face_array,
            face_center=np.ascontiguousarray(center, dtype=np.float64),
            face_area=np.ascontiguousarray(area, dtype=np.float64),
            face_normal=np.ascontiguousarray(normal, dtype=np.float64),
            surface_phi=np.ascontiguousarray(phi, dtype=np.float64),
            surface_charge_density=np.ascontiguousarray(sigma, dtype=np.float64),
            illumination_flag=np.ascontiguousarray(illum, dtype=np.int8),
            solar_incidence_angle=np.ascontiguousarray(incidence, dtype=np.float64),
        )

    @property
    def nfaces(self) -> int:
        return int(self.faces.shape[0])

    def triangle(self, face_index: int) -> np.ndarray:
        return self.vertices[self.faces[int(face_index)]]


__all__ = ["SurfaceMesh", "compute_face_geometry"]
