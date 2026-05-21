from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Union

import numpy as np

from drift.surface.geometry import SurfaceMesh
from drift.surface.signed_distance import segment_triangle_intersection_fractions


def _load_toml(path: Union[str, Path]) -> dict:
    try:
        import tomllib
    except ImportError:
        import tomli as tomllib
    with open(path, "rb") as handle:
        return tomllib.load(handle)


def _as_list(value: object) -> list:
    if value is None:
        return []
    if isinstance(value, list):
        return value
    return [value]


def _species_value(species: dict, key: str, default: float = 0.0) -> float:
    value = species.get(key, default)
    if isinstance(value, list):
        if not value:
            return float(default)
        value = value[0]
    return float(value)


def _emission_section_value(data: dict, key: str, index: int, default: object = None) -> object:
    emissn = data.get("emissn", {})
    if not isinstance(emissn, dict) or key not in emissn:
        return default
    value = emissn[key]
    if isinstance(value, list):
        if index < len(value):
            return value[index]
        return default
    return value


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
        data = _load_toml(path)
        species_entries = _resolve_species_groups(data)
        if not species_entries:
            raise ValueError("plasma.toml does not contain [[species]] entries")

        if species_index is None:
            species_index = _find_photoelectron_species_index(data, species_entries)
        species = species_entries[int(species_index)]

        if current_density is None:
            current_density = _current_density_from_toml(data, species, int(species_index))

        zenith = _emission_section_value(data, "ray_zenith_angle_deg", int(species_index), None)
        azimuth = _emission_section_value(data, "ray_azimuth_angle_deg", int(species_index), None)

        if zenith is None or float(zenith) == 9999.0:
            zenith = _species_value(species_entries[0], "vdthz", 0.0)
        if azimuth is None or float(azimuth) == 9999.0:
            azimuth = _species_value(species_entries[0], "vdthxy", 180.0) - 180.0

        emissn = data.get("emissn", {})
        decrease = True
        if isinstance(emissn, dict):
            decrease = bool(emissn.get("decrease_current_according_to_incident_angle", True))

        return cls(
            current_density=float(current_density),
            sun_direction=sun_direction_from_angles(float(zenith), float(azimuth)),
            decrease_current_according_to_incident_angle=decrease,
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
        surface: SurfaceMesh,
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

    def projected_area(
        self,
        *,
        radius: float,
        surface_normal: Optional[np.ndarray] = None,
    ) -> float:
        area = np.pi * float(radius) ** 2
        if self.decrease_current_according_to_incident_angle and surface_normal is not None:
            area *= self.incidence_cosine(surface_normal)
        return float(area)

    def charge_increment(
        self,
        *,
        position: np.ndarray,
        radius: float,
        dt: float,
        surface: SurfaceMesh,
        source_face: Optional[int] = None,
    ) -> float:
        normal = None
        ignore_face = None
        if source_face is not None and 0 <= int(source_face) < surface.nfaces:
            ignore_face = int(source_face)
            normal = surface.face_normal[ignore_face]
        if not self.is_illuminated(position, surface, ignore_face=ignore_face):
            return 0.0
        return float(dt) * self.current_density * self.projected_area(radius=radius, surface_normal=normal)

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
                    surface,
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


def _find_photoelectron_species_index(data: dict, species_entries: list[dict]) -> int:
    for index, species in enumerate(species_entries):
        label = str(species.get("label", species.get("id", ""))).lower()
        if "photo" in label or "pe" == label:
            return index
    for index, species in enumerate(species_entries):
        if int(species.get("nflag_emit", _emission_section_value(data, "nflag_emit", index, 0)) or 0) == 2:
            return index
    return max(0, len(species_entries) - 1)


def _resolve_species_groups(data: dict) -> list[dict]:
    groups = data.get("species_groups", {})
    species_entries = []
    for raw in data.get("species", []):
        if not isinstance(raw, dict):
            continue
        merged = {}
        group_id = raw.get("group_id")
        if isinstance(groups, dict) and isinstance(group_id, str) and isinstance(groups.get(group_id), dict):
            merged.update(groups[group_id])
        merged.update(raw)
        merged.pop("group_id", None)
        species_entries.append(merged)
    return species_entries


def _current_density_from_toml(data: dict, species: dict, species_index: int) -> float:
    physical = data.get("meta", {}).get("physical", {})
    candidates = _as_list(physical.get("species", [])) if isinstance(physical, dict) else []
    if 0 <= species_index < len(candidates):
        entry = candidates[species_index]
        if isinstance(entry, dict) and "emission_current_density_A_m2" in entry:
            return float(entry["emission_current_density_A_m2"])
    for entry in candidates:
        if not isinstance(entry, dict):
            continue
        label = str(entry.get("label", entry.get("id", ""))).lower()
        if "photo" in label and "emission_current_density_A_m2" in entry:
            return float(entry["emission_current_density_A_m2"])
    if "curf" in species:
        return _species_value(species, "curf", 0.0)
    emissn_curf = _emission_section_value(data, "curf", species_index, None)
    if emissn_curf is not None:
        return float(emissn_curf)
    return 0.0


__all__ = [
    "PhotoelectronRaycastModel",
    "sun_direction_from_angles",
]
