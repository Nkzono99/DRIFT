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
from drift.prepare.vdist.sampling import select_grid_target_ids, select_surface_target_ids
from drift.prepare.vdist.units import resolve_vdist_units
from drift.prepare.vdist.velocity_range import VdistVelocityRangeConfig
from drift.prepare.vdist.velocity_range import VdistVelocitySpecies
from drift.prepare.vdist.velocity_range import convert_velocity_range
from drift.prepare.vdist.velocity_range import velocity_range_config_from_mapping
from drift.prepare.vdist.velocity_range import velocity_range_context
from drift.prepare.vdist.velocity_range import velocity_range_payload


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
        velocity_context = velocity_range_context(field, velocity_range_config)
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
                velocity_range=velocity_range_payload(velocity_context, field.phi[i, j, k]),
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
                velocity_range=velocity_range_payload(velocity_context, phi),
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
    converted_velocity_range = convert_velocity_range(velocity_range, unit_converter)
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
