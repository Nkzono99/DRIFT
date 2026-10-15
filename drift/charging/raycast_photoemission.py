from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Union

import numpy as np

from drift.charging.photoemission_config import raycast_photoemission_config
from drift.surface.geometry import SurfaceMesh
from drift.surface.signed_distance import segment_triangle_intersection_fractions


def sun_direction_from_angles(zenith_angle_deg: float, azimuth_angle_deg: float) -> np.ndarray:
    theta = np.deg2rad(float(zenith_angle_deg))
    phi = np.deg2rad(float(azimuth_angle_deg))
    direction = np.array(
        [
            np.sin(theta) * np.cos(phi),
            np.sin(theta) * np.sin(phi),
            np.cos(theta),
        ],
        dtype=np.float64,
    )
    norm = np.linalg.norm(direction)
    if norm <= 0.0:
        return np.array([0.0, 0.0, 1.0], dtype=np.float64)
    return direction / norm


def _surface_extent(surface: SurfaceMesh) -> float:
    if surface.vertices.size == 0:
        return 1.0
    lower = np.min(surface.vertices, axis=0)
    upper = np.max(surface.vertices, axis=0)
    return max(1.0, float(np.linalg.norm(upper - lower)))


def _orthonormal_basis(direction: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    reference = np.array([1.0, 0.0, 0.0], dtype=np.float64)
    if abs(float(np.dot(direction, reference))) > 0.9:
        reference = np.array([0.0, 1.0, 0.0], dtype=np.float64)
    u = np.cross(direction, reference)
    u_norm = np.linalg.norm(u)
    if u_norm <= 0.0:
        u = np.array([0.0, 1.0, 0.0], dtype=np.float64)
    else:
        u = u / u_norm
    v = np.cross(direction, u)
    return u, v / np.linalg.norm(v)


@dataclass(frozen=True)
class _ProjectedRayIndex:
    triangles: np.ndarray
    direction: np.ndarray
    basis_u: np.ndarray
    basis_v: np.ndarray
    u_min: np.ndarray
    u_max: np.ndarray
    v_min: np.ndarray
    v_max: np.ndarray
    depth_min: np.ndarray
    depth_max: np.ndarray
    grid_min_u: float
    grid_min_v: float
    cell_u: float
    cell_v: float
    nu: int
    nv: int
    cells: dict[tuple[int, int], tuple[int, ...]]

    @classmethod
    def from_surface(cls, surface: SurfaceMesh, direction: np.ndarray) -> "_ProjectedRayIndex":
        triangles = np.ascontiguousarray(surface.vertices[surface.faces], dtype=np.float64)
        basis_u, basis_v = _orthonormal_basis(direction)
        projected_u = triangles @ basis_u
        projected_v = triangles @ basis_v
        depth = triangles @ direction
        u_min = np.min(projected_u, axis=1)
        u_max = np.max(projected_u, axis=1)
        v_min = np.min(projected_v, axis=1)
        v_max = np.max(projected_v, axis=1)
        depth_min = np.min(depth, axis=1)
        depth_max = np.max(depth, axis=1)
        grid_min_u = float(np.min(u_min))
        grid_max_u = float(np.max(u_max))
        grid_min_v = float(np.min(v_min))
        grid_max_v = float(np.max(v_max))
        width_u = max(grid_max_u - grid_min_u, 1.0e-12)
        width_v = max(grid_max_v - grid_min_v, 1.0e-12)
        base = max(1.0, np.sqrt(float(surface.nfaces)))
        aspect = np.sqrt(width_u / width_v)
        nu = min(1024, max(1, int(round(base * aspect))))
        nv = min(1024, max(1, int(round(base / aspect))))
        cell_u = width_u / nu
        cell_v = width_v / nv
        mutable_cells: dict[tuple[int, int], list[int]] = {}
        eps = 1.0e-12
        for face in range(surface.nfaces):
            iu0 = int(np.floor((u_min[face] - grid_min_u - eps) / cell_u))
            iu1 = int(np.floor((u_max[face] - grid_min_u + eps) / cell_u))
            iv0 = int(np.floor((v_min[face] - grid_min_v - eps) / cell_v))
            iv1 = int(np.floor((v_max[face] - grid_min_v + eps) / cell_v))
            iu0 = min(nu - 1, max(0, iu0))
            iu1 = min(nu - 1, max(0, iu1))
            iv0 = min(nv - 1, max(0, iv0))
            iv1 = min(nv - 1, max(0, iv1))
            for iu in range(iu0, iu1 + 1):
                for iv in range(iv0, iv1 + 1):
                    mutable_cells.setdefault((iu, iv), []).append(face)
        cells = {key: tuple(value) for key, value in mutable_cells.items()}
        return cls(
            triangles=triangles,
            direction=direction,
            basis_u=basis_u,
            basis_v=basis_v,
            u_min=u_min,
            u_max=u_max,
            v_min=v_min,
            v_max=v_max,
            depth_min=depth_min,
            depth_max=depth_max,
            grid_min_u=grid_min_u,
            grid_min_v=grid_min_v,
            cell_u=cell_u,
            cell_v=cell_v,
            nu=nu,
            nv=nv,
            cells=cells,
        )

    def candidate_faces(self, start: np.ndarray, end: np.ndarray) -> np.ndarray:
        u = float(np.dot(start, self.basis_u))
        v = float(np.dot(start, self.basis_v))
        iu = int(np.floor((u - self.grid_min_u) / self.cell_u))
        iv = int(np.floor((v - self.grid_min_v) / self.cell_v))
        if iu < 0 or iu >= self.nu or iv < 0 or iv >= self.nv:
            return np.empty((0,), dtype=np.int64)
        candidates = self.cells.get((iu, iv), ())
        if not candidates:
            return np.empty((0,), dtype=np.int64)
        depth0 = float(np.dot(start, self.direction))
        depth1 = float(np.dot(end, self.direction))
        dmin = min(depth0, depth1)
        dmax = max(depth0, depth1)
        eps = 1.0e-10
        faces = np.fromiter(candidates, dtype=np.int64, count=len(candidates))
        mask = (
            (self.u_min[faces] - eps <= u)
            & (u <= self.u_max[faces] + eps)
            & (self.v_min[faces] - eps <= v)
            & (v <= self.v_max[faces] + eps)
            & (self.depth_max[faces] >= dmin - eps)
            & (self.depth_min[faces] <= dmax + eps)
        )
        return faces[mask]


@dataclass(frozen=True)
class PhotoelectronRaycastModel:
    current_density: float
    sun_direction: np.ndarray
    decrease_current_according_to_incident_angle: bool = True
    ray_origin_offset: float = 1.0e-6
    ray_length: Optional[float] = None
    _index_cache: dict[tuple[int, int], _ProjectedRayIndex] = field(
        default_factory=dict,
        init=False,
        repr=False,
        compare=False,
    )

    def __post_init__(self) -> None:
        direction = np.asarray(self.sun_direction, dtype=np.float64)
        norm = np.linalg.norm(direction)
        if norm <= 0.0:
            direction = np.array([0.0, 0.0, 1.0], dtype=np.float64)
        else:
            direction = direction / norm
        object.__setattr__(self, "sun_direction", direction)

    @classmethod
    def from_plasma_toml(
        cls,
        path: Union[str, Path],
        *,
        species_index: Optional[int] = None,
        current_density: Optional[float] = None,
    ) -> "PhotoelectronRaycastModel":
        config = raycast_photoemission_config(
            path,
            species_index=species_index,
            current_density=current_density,
        )
        return cls(
            current_density=config.current_density,
            sun_direction=sun_direction_from_angles(
                config.ray_zenith_angle_deg,
                config.ray_azimuth_angle_deg,
            ),
            decrease_current_according_to_incident_angle=config.decrease_current_according_to_incident_angle,
        )

    def incidence_cosine(self, surface_normal: Optional[np.ndarray]) -> float:
        if surface_normal is None:
            return 1.0
        normal = np.asarray(surface_normal, dtype=np.float64)
        norm = np.linalg.norm(normal)
        if norm <= 0.0:
            return 0.0
        return max(0.0, float(np.dot(normal / norm, self.sun_direction)))

    def is_illuminated(
        self,
        position: np.ndarray,
        surface: SurfaceMesh,
        *,
        ignore_face: Optional[int] = None,
    ) -> bool:
        if surface.nfaces == 0:
            return True
        length = self.ray_length or (4.0 * _surface_extent(surface) + 1.0)
        start, end = self._ray_segment(position, float(length))
        if surface.nfaces >= 32:
            index = self._index_for_surface(surface)
            candidates = index.candidate_faces(start, end)
            if ignore_face is not None and candidates.size:
                candidates = candidates[candidates != int(ignore_face)]
            if _segment_hits_triangles(start, end, index.triangles[candidates]):
                return False
            return True
        return self._segment_is_unblocked(start, end, surface, ignore_face=ignore_face)

    def _ray_segment(self, position: np.ndarray, ray_length: float) -> tuple[np.ndarray, np.ndarray]:
        start = np.asarray(position, dtype=np.float64) + self.ray_origin_offset * self.sun_direction
        end = start + float(ray_length) * self.sun_direction
        return start, end

    def is_illuminated_many(
        self, positions: np.ndarray, surface: SurfaceMesh, *, ignore_faces: np.ndarray | None = None,
    ) -> np.ndarray:
        """Batch parallel rays, grouped by projected index cell, with bounded pair arrays.

        A sphere has no incidence-normal factor. Face centres can ignore their
        own face; all other intersection rules match ``is_illuminated``.
        """
        points = np.asarray(positions, dtype=np.float64)
        if points.ndim != 2 or points.shape[1] != 3 or np.any(~np.isfinite(points)):
            raise ValueError("raycast positions must be finite with shape (n, 3)")
        ignored = np.full(len(points), -1) if ignore_faces is None else np.asarray(ignore_faces)
        if ignored.shape != (len(points),):
            raise ValueError("ignore_faces must have shape (n,)")
        lit = np.ones(len(points), dtype=bool)
        if not surface.nfaces or not len(points):
            return lit
        index = self._index_for_surface(surface)
        starts = points + self.ray_origin_offset * self.sun_direction
        iu = np.floor((starts @ index.basis_u - index.grid_min_u) / index.cell_u).astype(np.int64)
        iv = np.floor((starts @ index.basis_v - index.grid_min_v) / index.cell_v).astype(np.int64)
        valid = (iu >= 0) & (iu < index.nu) & (iv >= 0) & (iv < index.nv)
        if surface.nfaces < 32:
            valid[:] = True
            iu[:] = 0
            iv[:] = 0
        ids = np.flatnonzero(valid)
        if not ids.size:
            return lit
        keys = iu[ids] * index.nv + iv[ids]
        order = np.argsort(keys, kind="stable")
        ids, keys = ids[order], keys[order]
        boundaries = np.r_[0, np.flatnonzero(np.diff(keys)) + 1, len(keys)]
        length = float(self.ray_length or (4.0 * _surface_extent(surface) + 1.0))
        direction = length * self.sun_direction
        tolerance = 1.0e-10
        for begin, end in zip(boundaries[:-1], boundaries[1:]):
            key = int(keys[begin])
            faces = (np.arange(surface.nfaces) if surface.nfaces < 32 else
                     np.asarray(index.cells.get((key // index.nv, key % index.nv), ()), dtype=np.int64))
            if not faces.size:
                continue
            for fstart in range(0, faces.size, 256):
                face_ids = faces[fstart:fstart + 256]
                triangles = index.triangles[face_ids]
                edge1 = triangles[:, 1] - triangles[:, 0]
                edge2 = triangles[:, 2] - triangles[:, 0]
                h = np.cross(direction, edge2)
                determinant = np.sum(edge1 * h, axis=1)
                usable = np.abs(determinant) >= tolerance
                inverse = np.divide(1.0, determinant, out=np.zeros_like(determinant), where=usable)
                stride = max(1, 131072 // len(face_ids))
                for pstart in range(begin, end, stride):
                    rows = ids[pstart:min(pstart + stride, end)]
                    offset = starts[rows, None, :] - triangles[None, :, 0, :]
                    u = np.sum(offset * h, axis=-1) * inverse
                    cross = np.cross(offset, edge1)
                    v = np.sum(cross * direction, axis=-1) * inverse
                    fraction = np.sum(cross * edge2, axis=-1) * inverse
                    hit = (usable & (u >= -tolerance) & (u <= 1.0 + tolerance) & (v >= -tolerance)
                           & (u + v <= 1.0 + tolerance) & (fraction > tolerance)
                           & (fraction <= 1.0 + tolerance) & (ignored[rows, None] != face_ids))
                    lit[rows] &= ~hit.any(axis=1)
        return lit

    def _index_for_surface(self, surface: SurfaceMesh) -> _ProjectedRayIndex:
        key = (id(surface), surface.nfaces)
        index = self._index_cache.get(key)
        if index is None:
            index = _ProjectedRayIndex.from_surface(surface, self.sun_direction)
            self._index_cache.clear()
            self._index_cache[key] = index
        return index

    def _segment_is_unblocked(
        self,
        start: np.ndarray,
        end: np.ndarray,
        surface: SurfaceMesh,
        *,
        ignore_face: Optional[int] = None,
    ) -> bool:
        if surface.nfaces == 0:
            return True
        triangles = np.ascontiguousarray(surface.vertices[surface.faces], dtype=np.float64)
        if ignore_face is not None and 0 <= int(ignore_face) < surface.nfaces:
            mask = np.ones(surface.nfaces, dtype=bool)
            mask[int(ignore_face)] = False
            triangles = triangles[mask]
        if _segment_hits_triangles(start, end, triangles):
            return False
        return True

    def _is_illuminated_with_index(
        self,
        position: np.ndarray,
        index: _ProjectedRayIndex,
        *,
        ignore_face: Optional[int] = None,
        ray_length: float,
    ) -> bool:
        start, end = self._ray_segment(position, ray_length)
        candidates = index.candidate_faces(start, end)
        if ignore_face is not None and candidates.size:
            candidates = candidates[candidates != int(ignore_face)]
        return not _segment_hits_triangles(start, end, index.triangles[candidates])

    def surface_illumination(
        self,
        surface: SurfaceMesh,
        *,
        use_acceleration: bool = True,
    ) -> tuple[np.ndarray, np.ndarray]:
        flags = np.zeros(surface.nfaces, dtype=np.int8)
        angles = np.full(surface.nfaces, np.pi / 2.0, dtype=np.float64)
        index = self._index_for_surface(surface) if use_acceleration and surface.nfaces else None
        ray_length = self.ray_length or (4.0 * _surface_extent(surface) + 1.0)
        for face in range(surface.nfaces):
            cosine = self.incidence_cosine(surface.face_normal[face])
            if cosine <= 0.0:
                continue
            point = surface.face_center[face]
            illuminated = (
                self._is_illuminated_with_index(
                    point,
                    index,
                    ignore_face=face,
                    ray_length=float(ray_length),
                )
                if index is not None
                else self._segment_is_unblocked(
                    *self._ray_segment(point, float(ray_length)),
                    surface,
                    ignore_face=face,
                )
            )
            if illuminated:
                flags[face] = 1
                angles[face] = float(np.arccos(np.clip(cosine, -1.0, 1.0)))
        return flags, angles


def _segment_hits_triangles(start: np.ndarray, end: np.ndarray, triangles: np.ndarray) -> bool:
    if triangles.size == 0:
        return False
    fractions = segment_triangle_intersection_fractions(start, end, triangles, tolerance=1.0e-10)
    return bool(np.any(np.isfinite(fractions) & (fractions > 1.0e-10)))


__all__ = [
    "PhotoelectronRaycastModel",
    "sun_direction_from_angles",
]
