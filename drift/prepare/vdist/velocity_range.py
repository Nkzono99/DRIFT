from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from drift.io.field_snapshot import FieldSnapshot


@dataclass(frozen=True)
class VdistVelocitySpecies:
    name: str
    species_index: int | None
    charge: float
    mass: float
    speed_quantile: float
    margin_fraction: float
    margin_speed: float
    speed_min: float


@dataclass(frozen=True)
class VdistVelocityRangeConfig:
    reference: str
    reference_phi_mode: str
    species: tuple[VdistVelocitySpecies, ...]


def velocity_range_config_from_mapping(mapping: dict[str, object] | None) -> VdistVelocityRangeConfig | None:
    if not mapping:
        return None
    enabled_value = mapping.get("enabled")
    enabled = bool(enabled_value) if enabled_value is not None else ("species" in mapping)
    if not enabled:
        return None
    species_rows = mapping.get("species")
    if not isinstance(species_rows, list) or len(species_rows) == 0:
        raise ValueError("[vdist_velocity_range] requires at least one [[vdist_velocity_range.species]] entry")
    default_margin_fraction = float(mapping.get("margin_fraction", 0.2))
    default_margin_speed = float(mapping.get("margin_speed", 0.0))
    default_speed_min = float(mapping.get("speed_min", 0.0))
    species = []
    for index, row in enumerate(species_rows):
        if not isinstance(row, dict):
            raise ValueError("vdist velocity range species entries must be TOML tables")
        name = str(row.get("name", f"species_{index}"))
        mass = float(row.get("mass", 0.0))
        if mass <= 0.0:
            raise ValueError(f"vdist velocity range species {name!r} requires positive mass")
        species.append(
            VdistVelocitySpecies(
                name=name,
                species_index=None if row.get("species_index") is None else int(row["species_index"]),
                charge=float(row.get("charge", 0.0)),
                mass=mass,
                speed_quantile=float(row.get("speed_quantile", 0.0)),
                margin_fraction=float(row.get("margin_fraction", default_margin_fraction)),
                margin_speed=float(row.get("margin_speed", default_margin_speed)),
                speed_min=float(row.get("speed_min", default_speed_min)),
            )
        )
    return VdistVelocityRangeConfig(
        reference=str(mapping.get("reference", "z_upper")),
        reference_phi_mode=str(mapping.get("reference_phi_mode", "accelerating_extreme")),
        species=tuple(species),
    )


def velocity_range_context(
    field: FieldSnapshot,
    config: VdistVelocityRangeConfig | None,
) -> dict[str, object] | None:
    if config is None:
        return None
    reference_values = _reference_phi_values(field, config.reference)
    return {
        "model": "energy_bound_quantile_margin",
        "reference": config.reference,
        "reference_phi_mode": config.reference_phi_mode,
        "species": [
            {
                "name": species.name,
                "species_index": species.species_index,
                "charge": species.charge,
                "mass": species.mass,
                "speed_quantile": species.speed_quantile,
                "margin_fraction": species.margin_fraction,
                "margin_speed": species.margin_speed,
                "speed_min": species.speed_min,
                "reference_phi": _reference_phi_for_species(reference_values, config.reference_phi_mode, species.charge),
            }
            for species in config.species
        ],
    }


def velocity_range_payload(
    context: dict[str, object] | None,
    target_phi: float,
) -> dict[str, object] | None:
    if context is None:
        return None
    species_payload = []
    for species in context["species"]:
        row = dict(species)
        speed_quantile = max(0.0, float(row["speed_quantile"]))
        charge = float(row["charge"])
        mass = float(row["mass"])
        reference_phi = float(row["reference_phi"])
        delta_speed_squared = 2.0 * charge * (reference_phi - float(target_phi)) / mass
        bounded_speed_squared = max(0.0, speed_quantile * speed_quantile + delta_speed_squared)
        speed_bound = np.sqrt(bounded_speed_squared)
        speed_max = speed_bound * (1.0 + max(0.0, float(row["margin_fraction"]))) + max(0.0, float(row["margin_speed"]))
        species_payload.append(
            {
                "name": row["name"],
                "species_index": row.get("species_index"),
                "charge": charge,
                "mass": mass,
                "reference_phi": reference_phi,
                "speed_quantile": speed_quantile,
                "target_phi": float(target_phi),
                "speed_min": max(0.0, float(row["speed_min"])),
                "speed_max": float(speed_max),
                "margin_fraction": float(row["margin_fraction"]),
                "margin_speed": float(row["margin_speed"]),
            }
        )
    return {
        "model": context["model"],
        "reference": context["reference"],
        "reference_phi_mode": context["reference_phi_mode"],
        "species": species_payload,
    }


def convert_velocity_range(
    velocity_range: dict[str, object] | None,
    unit_converter: object,
) -> dict[str, object] | None:
    if velocity_range is None or unit_converter.units is None:
        return velocity_range
    converted = dict(velocity_range)
    converted["unit_system"] = unit_converter.name
    converted_species = []
    for species in velocity_range.get("species", []):
        if not isinstance(species, dict):
            converted_species.append(species)
            continue
        row = dict(species)
        for key in ("charge",):
            if key in row:
                row[key] = unit_converter.charge(float(row[key]))
        for key in ("mass",):
            if key in row:
                row[key] = unit_converter.mass(float(row[key]))
        for key in ("reference_phi", "target_phi"):
            if key in row:
                row[key] = unit_converter.potential(float(row[key]))
        for key in ("speed_quantile", "speed_min", "speed_max", "margin_speed"):
            if key in row:
                row[key] = unit_converter.velocity(float(row[key]))
        converted_species.append(row)
    converted["species"] = converted_species
    return converted


def _reference_phi_values(field: FieldSnapshot, reference: str) -> np.ndarray:
    name = str(reference).lower()
    if name in {"z_upper", "ztop", "top", "upper_z"}:
        return np.asarray(field.phi[:, :, -1], dtype=np.float64).ravel()
    if name in {"z_lower", "zbottom", "bottom", "lower_z"}:
        return np.asarray(field.phi[:, :, 0], dtype=np.float64).ravel()
    if name in {"domain", "field", "all"}:
        return np.asarray(field.phi, dtype=np.float64).ravel()
    raise ValueError("vdist velocity range reference must be z_upper, z_lower, or domain")


def _reference_phi_for_species(values: np.ndarray, mode: str, charge: float) -> float:
    name = str(mode).lower()
    if values.size == 0:
        return 0.0
    if name in {"mean", "average"}:
        return float(np.mean(values))
    if name == "min":
        return float(np.min(values))
    if name == "max":
        return float(np.max(values))
    if name in {"accelerating_extreme", "energy_bound"}:
        return float(np.max(values) if charge >= 0.0 else np.min(values))
    raise ValueError("reference_phi_mode must be accelerating_extreme, mean, min, or max")


__all__ = [
    "VdistVelocityRangeConfig",
    "VdistVelocitySpecies",
    "convert_velocity_range",
    "velocity_range_config_from_mapping",
    "velocity_range_context",
    "velocity_range_payload",
]
