from __future__ import annotations

import tomllib
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from drift.io.emses_units import EmsesUnitSystem


@dataclass(frozen=True)
class RaycastPhotoemissionConfig:
    current_density: float
    ray_zenith_angle_deg: float
    ray_azimuth_angle_deg: float
    species_index: int
    decrease_current_according_to_incident_angle: bool


def load_toml(path: str | Path) -> dict[str, Any]:
    with open(path, "rb") as handle:
        return tomllib.load(handle)


def raycast_photoemission_config(
    path: str | Path,
    *,
    species_index: int | None = None,
    current_density: float | None = None,
) -> RaycastPhotoemissionConfig:
    data = load_toml(path)
    species_entries = resolve_species_groups(data)
    if not species_entries:
        raise ValueError("plasma.toml does not contain [[species]] entries")
    if species_index is None:
        species_index = photoelectron_species_index(data, species_entries)
    species = species_entries[int(species_index)]
    if current_density is None:
        current_density = current_density_from_toml(data, species, int(species_index))
    zenith, azimuth = ray_angles_from_toml(data, species_entries, int(species_index))
    return RaycastPhotoemissionConfig(
        current_density=float(current_density),
        ray_zenith_angle_deg=float(zenith),
        ray_azimuth_angle_deg=float(azimuth),
        species_index=int(species_index),
        decrease_current_according_to_incident_angle=decrease_current_according_to_incident_angle(data),
    )


def drift_photoemission_section(
    *,
    plasma_toml: str | Path,
    plasma_output_path: str,
) -> dict[str, Any]:
    data = load_toml(plasma_toml)
    emissn = data.get("emissn", {})
    if not isinstance(emissn, dict) or not bool(emissn.get("pe_ray_cast", False)):
        return {}
    species_entries = resolve_species_groups(data)
    species_index = emitting_photoelectron_species_index(data, species_entries)
    if species_index is None:
        return {}
    species = species_entries[species_index]
    current_density = current_density_si_from_toml(data, species, species_index, plasma_toml)
    zenith, azimuth = ray_angles_from_toml(data, species_entries, species_index)
    return {
        "plasma_toml": plasma_output_path,
        "current_density": float(current_density),
        "ray_zenith_angle_deg": float(zenith),
        "ray_azimuth_angle_deg": float(azimuth),
        "species_index": int(species_index),
        "decrease_current_according_to_incident_angle": decrease_current_according_to_incident_angle(data),
        "periodic_raycast": bool(emissn.get("periodic_raycast", False)),
        "max_periodic_shift": float(emissn.get("max_periodic_shift", 0.0)),
    }


def resolve_species_groups(data: dict[str, Any]) -> list[dict[str, Any]]:
    groups = data.get("species_groups", {})
    species_entries: list[dict[str, Any]] = []
    for raw in data.get("species", []):
        if not isinstance(raw, dict):
            continue
        merged: dict[str, Any] = {}
        group_id = raw.get("group_id")
        if isinstance(groups, dict) and isinstance(group_id, str) and isinstance(groups.get(group_id), dict):
            merged.update(groups[group_id])
        merged.update(raw)
        merged.pop("group_id", None)
        species_entries.append(merged)
    return species_entries


def photoelectron_species_index(data: dict[str, Any], species_entries: list[dict[str, Any]]) -> int:
    for index, species in enumerate(species_entries):
        label = str(species.get("label", species.get("id", ""))).lower()
        if "photo" in label or "pe" == label:
            return index
    for index, species in enumerate(species_entries):
        if int(species.get("nflag_emit", emission_section_value(data, "nflag_emit", index, 0)) or 0) == 2:
            return index
    return max(0, len(species_entries) - 1)


def emitting_photoelectron_species_index(data: dict[str, Any], species_entries: list[dict[str, Any]]) -> int | None:
    emitting = [
        index
        for index, species in enumerate(species_entries)
        if int(species.get("nflag_emit", emission_section_value(data, "nflag_emit", index, 0)) or 0) == 2
    ]
    if not emitting:
        return None
    positive = [
        index
        for index in emitting
        if raw_photoemission_current(data, species_entries[index], index) > 0.0
    ]
    return positive[0] if positive else emitting[0]


def ray_angles_from_toml(
    data: dict[str, Any],
    species_entries: list[dict[str, Any]],
    species_index: int,
) -> tuple[float, float]:
    zenith = emission_section_value(data, "ray_zenith_angle_deg", species_index, None)
    azimuth = emission_section_value(data, "ray_azimuth_angle_deg", species_index, None)
    reference = species_entries[0] if species_entries else {}
    if zenith is None or float(zenith) == 9999.0:
        zenith = species_value(reference, "vdthz", 0.0)
    if azimuth is None or float(azimuth) == 9999.0:
        azimuth = species_value(reference, "vdthxy", 180.0) - 180.0
    return float(zenith), float(azimuth)


def current_density_from_toml(data: dict[str, Any], species: dict[str, Any], species_index: int) -> float:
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
    return raw_photoemission_current(data, species, species_index)


def current_density_si_from_toml(
    data: dict[str, Any],
    species: dict[str, Any],
    species_index: int,
    plasma_toml: str | Path,
) -> float:
    physical_species = data.get("meta", {}).get("physical", {}).get("species", [])
    if isinstance(physical_species, list) and species_index < len(physical_species):
        physical = physical_species[species_index]
        if isinstance(physical, dict) and "emission_current_density_A_m2" in physical:
            return float(physical["emission_current_density_A_m2"])
    raw = raw_photoemission_current(data, species, species_index)
    if raw == 0.0:
        return 0.0
    try:
        return float(raw) * EmsesUnitSystem.from_toml_file(plasma_toml).current_density
    except Exception:
        return float(raw)


def raw_photoemission_current(data: dict[str, Any], species: dict[str, Any], species_index: int) -> float:
    if "curf" in species:
        return species_value(species, "curf", 0.0)
    value = emission_section_value(data, "curf", species_index, None)
    return 0.0 if value is None else float(value)


def species_value(species: dict[str, Any], key: str, default: float = 0.0) -> float:
    value = species.get(key, default)
    if isinstance(value, list):
        if not value:
            return float(default)
        value = value[0]
    return float(value)


def emission_section_value(data: dict[str, Any], key: str, index: int, default: Any = None) -> Any:
    emissn = data.get("emissn", {})
    if not isinstance(emissn, dict) or key not in emissn:
        return default
    value = emissn[key]
    if isinstance(value, list):
        return value[index] if index < len(value) else default
    return value


def decrease_current_according_to_incident_angle(data: dict[str, Any]) -> bool:
    emissn = data.get("emissn", {})
    if isinstance(emissn, dict):
        return bool(emissn.get("decrease_current_according_to_incident_angle", True))
    return True


def _as_list(value: object) -> list[object]:
    if value is None:
        return []
    if isinstance(value, list):
        return value
    return [value]


__all__ = [
    "RaycastPhotoemissionConfig",
    "current_density_from_toml",
    "current_density_si_from_toml",
    "decrease_current_according_to_incident_angle",
    "drift_photoemission_section",
    "emission_section_value",
    "emitting_photoelectron_species_index",
    "load_toml",
    "photoelectron_species_index",
    "raw_photoemission_current",
    "ray_angles_from_toml",
    "raycast_photoemission_config",
    "resolve_species_groups",
    "species_value",
]
