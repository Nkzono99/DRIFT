from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from drift.io.emses_units import EmsesUnitSystem
from drift.io.field_snapshot import FieldSnapshot
from drift.prepare.defaults import DEFAULT_MAX_VDIST_TARGETS
from drift.prepare.vdist_sampling import select_grid_target_ids, select_surface_target_ids
from drift.prepare.vdist_units import resolve_vdist_units


HEADER = [
    "target_kind",
    "target_id",
    "i",
    "j",
    "k",
    "face_id",
    "x",
    "y",
    "z",
    "phi",
    "Ex",
    "Ey",
    "Ez",
    "space_charge_density",
    "accumulated_charge_density",
    "face_area",
    "nx",
    "ny",
    "nz",
    "surface_phi",
    "surface_charge_density",
    "illumination_flag",
    "solar_incidence_angle",
    "velocity_range_json",
]


@dataclass(frozen=True)
class VdistVelocitySpecies:
    name: str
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


@dataclass(frozen=True)
class _VdistInputUnitConverter:
    name: str
    units: EmsesUnitSystem | None

    def length(self, value: float) -> float:
        return self._divide(value, "length")

    def area(self, value: float) -> float:
        if self.units is None:
            return float(value)
        return float(value) / (self.units.length * self.units.length)

    def potential(self, value: float) -> float:
        return self._divide(value, "potential")

    def electric_field(self, value: float) -> float:
        return self._divide(value, "electric_field")

    def charge_density(self, value: float) -> float:
        return self._divide(value, "charge_density")

    def surface_charge_density(self, value: float) -> float:
        if self.units is None:
            return float(value)
        return float(value) / (self.units.charge_density * self.units.length)

    def velocity(self, value: float) -> float:
        return self._divide(value, "velocity")

    def mass(self, value: float) -> float:
        return self._divide(value, "mass")

    def charge(self, value: float) -> float:
        return self._divide(value, "charge")

    def _divide(self, value: float, attr: str) -> float:
        if self.units is None:
            return float(value)
        return float(value) / float(getattr(self.units, attr))


def build_vdist_jobs(
    *,
    field_path: str,
    output_path: str,
    targets: str = "surface",
    velocity_range_config: VdistVelocityRangeConfig | None = None,
    input_unit_system: str = "si",
    plasma_toml: str | None = None,
    max_grid_targets: int | None = DEFAULT_MAX_VDIST_TARGETS,
    grid_selection: str = "feature_stratified",
    max_surface_targets: int | None = DEFAULT_MAX_VDIST_TARGETS,
    surface_selection: str = "feature_stratified",
) -> None:
    field = FieldSnapshot.read(field_path)
    unit_converter = _vdist_input_unit_converter(input_unit_system=input_unit_system, plasma_toml=plasma_toml)
    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    target_mode = str(targets).lower()
    if target_mode not in {"grid", "surface", "both"}:
        raise ValueError("targets must be 'grid', 'surface', or 'both'")
    with output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(HEADER)
        velocity_context = _velocity_range_context(field, velocity_range_config)
        if target_mode in {"grid", "both"}:
            _write_grid_jobs(
                writer,
                field,
                velocity_context,
                unit_converter,
                max_targets=max_grid_targets,
                selection=grid_selection,
            )
        if target_mode in {"surface", "both"}:
            _write_surface_jobs(
                writer,
                field,
                velocity_context,
                unit_converter,
                max_targets=max_surface_targets,
                selection=surface_selection,
            )


def _vdist_input_unit_converter(
    *,
    input_unit_system: str,
    plasma_toml: str | None,
) -> _VdistInputUnitConverter:
    name = str(input_unit_system).lower()
    units = resolve_vdist_units(
        input_unit_system=input_unit_system,
        plasma_toml=plasma_toml,
        operation="writing",
    )
    return _VdistInputUnitConverter(name=name, units=units)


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


def _write_grid_jobs(
    writer: csv.writer,
    field: FieldSnapshot,
    velocity_context: dict[str, object] | None,
    unit_converter: _VdistInputUnitConverter,
    *,
    max_targets: int | None,
    selection: str,
) -> None:
    nx, ny, _nz = field.shape
    for target_id in select_grid_target_ids(field, max_targets=max_targets, method=selection):
        target = int(target_id)
        i = target % nx
        j = (target // nx) % ny
        k = target // (nx * ny)
        x = field.x[i]
        y = field.y[j]
        z = field.z[k]
        electric = field.electric_field_at([x, y, z])
        writer.writerow(
            _row(
                target_kind="grid",
                target_id=target,
                i=i,
                j=j,
                k=k,
                face_id=-1,
                position=[x, y, z],
                phi=field.phi[i, j, k],
                electric=electric,
                space_charge=_grid_value(field.space_charge_density, i, j, k),
                accumulated_charge=_grid_value(field.accumulated_charge_density, i, j, k),
                velocity_range=_velocity_range_payload(velocity_context, field.phi[i, j, k]),
                unit_converter=unit_converter,
            )
        )


def _write_surface_jobs(
    writer: csv.writer,
    field: FieldSnapshot,
    velocity_context: dict[str, object] | None,
    unit_converter: _VdistInputUnitConverter,
    *,
    max_targets: int | None,
    selection: str,
) -> None:
    surface = field.surface
    for face in select_surface_target_ids(field, max_targets=max_targets, method=selection):
        face = int(face)
        position = surface.face_center[face]
        i, j, k = _nearest_indices(field, position)
        phi = field.phi_at(position)
        writer.writerow(
            _row(
                target_kind="surface",
                target_id=face,
                i=i,
                j=j,
                k=k,
                face_id=face,
                position=position,
                phi=phi,
                electric=field.electric_field_at(position),
                space_charge=_grid_value(field.space_charge_density, i, j, k),
                accumulated_charge=_grid_value(field.accumulated_charge_density, i, j, k),
                face_area=surface.face_area[face],
                normal=surface.face_normal[face],
                surface_phi=surface.surface_phi[face],
                surface_charge_density=surface.surface_charge_density[face],
                illumination_flag=surface.illumination_flag[face],
                solar_incidence_angle=surface.solar_incidence_angle[face],
                velocity_range=_velocity_range_payload(velocity_context, phi),
                unit_converter=unit_converter,
            )
        )


def _nearest_indices(field: FieldSnapshot, position: object) -> tuple[int, int, int]:
    p = field.wrap_periodic(position)
    return (
        int(np.argmin(np.abs(field.x - p[0]))),
        int(np.argmin(np.abs(field.y - p[1]))),
        int(np.argmin(np.abs(field.z - p[2]))),
    )


def _grid_value(values: np.ndarray | None, i: int, j: int, k: int) -> float:
    if values is None:
        return np.nan
    return float(values[i, j, k])


def _row(
    *,
    target_kind: str,
    target_id: int,
    i: int,
    j: int,
    k: int,
    face_id: int,
    position: object,
    phi: float,
    electric: object,
    space_charge: float,
    accumulated_charge: float,
    face_area: float = np.nan,
    normal: object = (np.nan, np.nan, np.nan),
    surface_phi: float = np.nan,
    surface_charge_density: float = np.nan,
    illumination_flag: int = -1,
    solar_incidence_angle: float = np.nan,
    velocity_range: dict[str, object] | None = None,
    unit_converter: _VdistInputUnitConverter,
) -> list[object]:
    x, y, z = np.asarray(position, dtype=np.float64)
    ex, ey, ez = np.asarray(electric, dtype=np.float64)
    nx, ny, nz = np.asarray(normal, dtype=np.float64)
    converted_velocity_range = _convert_velocity_range(velocity_range, unit_converter)
    return [
        target_kind,
        int(target_id),
        int(i),
        int(j),
        int(k),
        int(face_id),
        _float(unit_converter.length(x)),
        _float(unit_converter.length(y)),
        _float(unit_converter.length(z)),
        _float(unit_converter.potential(phi)),
        _float(unit_converter.electric_field(ex)),
        _float(unit_converter.electric_field(ey)),
        _float(unit_converter.electric_field(ez)),
        _float(unit_converter.charge_density(space_charge)),
        _float(unit_converter.charge_density(accumulated_charge)),
        _float(unit_converter.area(face_area)),
        _float(nx),
        _float(ny),
        _float(nz),
        _float(unit_converter.potential(surface_phi)),
        _float(unit_converter.surface_charge_density(surface_charge_density)),
        int(illumination_flag),
        _float(solar_incidence_angle),
        ""
        if converted_velocity_range is None
        else json.dumps(converted_velocity_range, sort_keys=True, separators=(",", ":")),
    ]


def _convert_velocity_range(
    velocity_range: dict[str, object] | None,
    unit_converter: _VdistInputUnitConverter,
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


def _velocity_range_context(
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


def _velocity_range_payload(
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


def _float(value: object) -> str:
    return f"{float(value):.16e}"


def main(args: Any) -> int:
    build_vdist_jobs(
        field_path=args.field,
        output_path=args.output,
        targets=args.targets,
        input_unit_system=getattr(args, "input_units", "si"),
        plasma_toml=getattr(args, "plasma_toml", None),
        max_grid_targets=getattr(args, "max_grid_targets", DEFAULT_MAX_VDIST_TARGETS),
        grid_selection=getattr(args, "grid_selection", "feature_stratified"),
        max_surface_targets=getattr(args, "max_surface_targets", DEFAULT_MAX_VDIST_TARGETS),
        surface_selection=getattr(args, "surface_selection", "feature_stratified"),
    )
    print(f"wrote {args.output}")
    return 0


__all__ = [
    "HEADER",
    "VdistVelocityRangeConfig",
    "VdistVelocitySpecies",
    "build_vdist_jobs",
    "main",
    "velocity_range_config_from_mapping",
]
