from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Union

import numpy as np

from drift.surface.geometry import SurfaceMesh
from drift.surface.signed_distance import segment_triangle_intersection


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


@dataclass(frozen=True)
class PhotoelectronRaycastModel:
    current_density: float
    sun_direction: np.ndarray
    decrease_current_according_to_incident_angle: bool = True
    ray_origin_offset: float = 1.0e-6
    ray_length: Optional[float] = None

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
        if zenith is None:
            zenith = species.get("ray_zenith_angle_deg", None)
        if azimuth is None:
            azimuth = species.get("ray_azimuth_angle_deg", None)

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
        start = np.asarray(position, dtype=np.float64) + self.ray_origin_offset * self.sun_direction
        length = self.ray_length or (4.0 * _surface_extent(surface) + 1.0)
        end = start + float(length) * self.sun_direction
        for face in range(surface.nfaces):
            if ignore_face is not None and face == int(ignore_face):
                continue
            hit = segment_triangle_intersection(start, end, surface.triangle(face), tolerance=1.0e-10)
            if hit is not None and hit.fraction > 1.0e-10:
                return False
        return True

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

    def surface_illumination(self, surface: SurfaceMesh) -> tuple[np.ndarray, np.ndarray]:
        flags = np.zeros(surface.nfaces, dtype=np.int8)
        angles = np.full(surface.nfaces, np.pi / 2.0, dtype=np.float64)
        for face in range(surface.nfaces):
            cosine = self.incidence_cosine(surface.face_normal[face])
            if cosine <= 0.0:
                continue
            point = surface.face_center[face]
            if self.is_illuminated(point, surface, ignore_face=face):
                flags[face] = 1
                angles[face] = float(np.arccos(np.clip(cosine, -1.0, 1.0)))
        return flags, angles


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
    if "curf" in species:
        return _species_value(species, "curf", 0.0)
    emissn_curf = _emission_section_value(data, "curf", species_index, None)
    if emissn_curf is not None:
        return float(emissn_curf)
    physical = data.get("meta", {}).get("physical", {})
    candidates = _as_list(physical.get("species", [])) if isinstance(physical, dict) else []
    for entry in candidates:
        if not isinstance(entry, dict):
            continue
        label = str(entry.get("label", entry.get("id", ""))).lower()
        if "photo" in label and "emission_current_density_A_m2" in entry:
            return float(entry["emission_current_density_A_m2"])
    return 0.0


__all__ = [
    "PhotoelectronRaycastModel",
    "sun_direction_from_angles",
]
