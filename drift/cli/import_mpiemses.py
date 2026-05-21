from __future__ import annotations

import shutil
import sys
import time
from pathlib import Path
from typing import Any

from drift.config import load_toml
from drift.io.emses_units import EmsesUnitSystem
from drift.io.mpiemses import (
    discover_mpiemses_output_directory,
    discover_mpiemses_plasma_inp,
    discover_mpiemses_plasma_toml,
    load_mpiemses_field_snapshot,
)
from drift.workspace import FIELD_SNAPSHOT, PLASMA_TOML


def main(args: Any) -> int:
    progress = _progress_reporter()
    emses_root = _emses_root_from_args(args)
    progress(f"searching MPIEMSES3D output under {emses_root}")
    output_directory = discover_mpiemses_output_directory(emses_root)
    progress(f"using output directory {output_directory}")
    plasma_toml = (
        Path(args.plasma_toml).expanduser().resolve()
        if args.plasma_toml
        else discover_mpiemses_plasma_toml(emses_root)
    )
    if plasma_toml is None:
        plasma_inp = discover_mpiemses_plasma_inp(emses_root)
        if plasma_inp is not None:
            raise ValueError(
                f"plasma.toml was not found under {emses_root}; found {plasma_inp}. "
                "Run inp2toml first or pass --plasma-toml."
            )
        raise ValueError(f"plasma.toml was not found under {emses_root}; pass --plasma-toml.")
    progress(f"using plasma.toml {plasma_toml}")
    progress(f"using timestep index {args.timestep}")
    progress(f"using surface mesh target length {args.surface_mesh_target_length:g} grid units")
    output = Path(getattr(args, "output", None) or FIELD_SNAPSHOT)
    output.parent.mkdir(parents=True, exist_ok=True)
    field = load_mpiemses_field_snapshot(
        output_directory=output_directory,
        plasma_toml=plasma_toml,
        timestep=args.timestep,
        charge_components=not args.skip_charge_components,
        surface_mesh_target_length=args.surface_mesh_target_length,
        progress=progress,
    )
    progress(f"writing {output}")
    field.write(output)
    plasma_output = Path(getattr(args, "plasma_output", None) or PLASMA_TOML)
    if plasma_toml is not None:
        plasma_output.parent.mkdir(parents=True, exist_ok=True)
        if plasma_toml.resolve() != plasma_output.resolve():
            shutil.copy2(plasma_toml, plasma_output)
        print(f"copied {plasma_toml} -> {plasma_output}")
    if not getattr(args, "no_update_config", False):
        config = Path(getattr(args, "config", None) or "drift.toml")
        if config.exists():
            _update_drift_config(
                config,
                _drift_config_sections(
                    field=field,
                    plasma_toml=plasma_toml,
                    plasma_output=plasma_output,
                    field_output=output,
                    emses_output_directory=output_directory,
                ),
            )
            print(f"updated {config}")
    print(f"read {output_directory}")
    print(f"wrote {output}")
    return 0


def _emses_root_from_args(args: Any) -> Path:
    value = getattr(args, "emses_directory", None) or getattr(args, "output_directory", None)
    if value is None or str(value).strip() == "":
        raise ValueError("import-mpiemses requires an MPIEMSES3D simulation root directory")
    return Path(value).expanduser().resolve()


def _progress_reporter():
    start = time.monotonic()

    def report(message: str) -> None:
        elapsed = time.monotonic() - start
        print(f"[import-mpiemses {elapsed:7.1f}s] {message}", file=sys.stderr, flush=True)

    return report


def _path_for_config(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(Path.cwd().resolve()))
    except ValueError:
        return str(path.resolve())


def _drift_config_sections(
    *,
    field: Any,
    plasma_toml: Path,
    plasma_output: Path,
    field_output: Path,
    emses_output_directory: Path,
) -> dict[str, dict[str, Any]]:
    sections: dict[str, dict[str, Any]] = {
        "fields": {
            "mode": "grid",
            "field_snapshot": _path_for_config(field_output),
            "plasma_toml": _path_for_config(plasma_output),
            "emses_output_directory": _path_for_config(emses_output_directory),
        },
        "domain": {
            "lower": [float(field.x[0]), float(field.y[0]), float(field.z[0])],
            "upper": [float(field.x[-1]), float(field.y[-1]), float(field.z[-1])],
            "periodic_axes": [bool(value) for value in field.periodic_axes],
            "grid_shape": [int(field.shape[0]), int(field.shape[1]), int(field.shape[2])],
        },
    }
    photoemission = _photoemission_config_from_plasma_toml(plasma_toml, plasma_output)
    if photoemission:
        sections["charging"] = {"use_photoemission": True}
        sections["photoemission"] = photoemission
    return sections


def _photoemission_config_from_plasma_toml(plasma_toml: Path, plasma_output: Path) -> dict[str, Any]:
    data = load_toml(str(plasma_toml))
    emissn = data.get("emissn", {})
    if not isinstance(emissn, dict) or not bool(emissn.get("pe_ray_cast", False)):
        return {}
    species_entries = _resolve_species_entries(data)
    species_index = _photoelectron_species_index(data, species_entries)
    if species_index is None:
        return {}
    species = species_entries[species_index]
    current_density = _photoemission_current_density_si(data, species, species_index, plasma_toml)
    zenith = _emission_section_value(data, "ray_zenith_angle_deg", species_index, None)
    azimuth = _emission_section_value(data, "ray_azimuth_angle_deg", species_index, None)
    if zenith is None or float(zenith) == 9999.0:
        zenith = _species_float(species_entries[0] if species_entries else {}, "vdthz", 0.0)
    if azimuth is None or float(azimuth) == 9999.0:
        azimuth = _species_float(species_entries[0] if species_entries else {}, "vdthxy", 180.0) - 180.0
    return {
        "explicit_charging": bool(current_density > 0.0),
        "plasma_toml": _path_for_config(plasma_output),
        "current_density": float(current_density),
        "ray_zenith_angle_deg": float(zenith),
        "ray_azimuth_angle_deg": float(azimuth),
        "species_index": int(species_index),
        "decrease_current_according_to_incident_angle": bool(
            emissn.get("decrease_current_according_to_incident_angle", True)
        ),
        "periodic_raycast": bool(emissn.get("periodic_raycast", False)),
        "max_periodic_shift": float(emissn.get("max_periodic_shift", 0.0)),
    }


def _resolve_species_entries(data: dict[str, Any]) -> list[dict[str, Any]]:
    groups = data.get("species_groups", {})
    entries: list[dict[str, Any]] = []
    for raw in data.get("species", []):
        if not isinstance(raw, dict):
            continue
        merged: dict[str, Any] = {}
        group_id = raw.get("group_id")
        if isinstance(groups, dict) and isinstance(group_id, str) and isinstance(groups.get(group_id), dict):
            merged.update(groups[group_id])
        merged.update(raw)
        merged.pop("group_id", None)
        entries.append(merged)
    return entries


def _photoelectron_species_index(data: dict[str, Any], species_entries: list[dict[str, Any]]) -> int | None:
    emitting = [
        index
        for index, species in enumerate(species_entries)
        if int(species.get("nflag_emit", _emission_section_value(data, "nflag_emit", index, 0)) or 0) == 2
    ]
    if not emitting:
        return None
    positive = [
        index
        for index in emitting
        if _raw_photoemission_current(data, species_entries[index], index) > 0.0
    ]
    return positive[0] if positive else emitting[0]


def _photoemission_current_density_si(
    data: dict[str, Any],
    species: dict[str, Any],
    species_index: int,
    plasma_toml: Path,
) -> float:
    physical_species = data.get("meta", {}).get("physical", {}).get("species", [])
    if isinstance(physical_species, list) and species_index < len(physical_species):
        physical = physical_species[species_index]
        if isinstance(physical, dict) and "emission_current_density_A_m2" in physical:
            return float(physical["emission_current_density_A_m2"])
    raw = _raw_photoemission_current(data, species, species_index)
    if raw == 0.0:
        return 0.0
    try:
        return float(raw) * EmsesUnitSystem.from_toml_file(plasma_toml).current_density
    except Exception:
        return float(raw)


def _raw_photoemission_current(data: dict[str, Any], species: dict[str, Any], species_index: int) -> float:
    if "curf" in species:
        return _species_float(species, "curf", 0.0)
    value = _emission_section_value(data, "curf", species_index, None)
    return 0.0 if value is None else float(value)


def _species_float(species: dict[str, Any], key: str, default: float) -> float:
    value = species.get(key, default)
    if isinstance(value, list):
        value = value[0] if value else default
    return float(value)


def _emission_section_value(data: dict[str, Any], key: str, index: int, default: Any = None) -> Any:
    emissn = data.get("emissn", {})
    if not isinstance(emissn, dict) or key not in emissn:
        return default
    value = emissn[key]
    if isinstance(value, list):
        return value[index] if index < len(value) else default
    return value


def _update_drift_config(path: Path, sections: dict[str, dict[str, Any]]) -> None:
    lines = path.read_text(encoding="utf-8").splitlines()
    output: list[str] = []
    current_section: str | None = None
    seen_sections: set[str] = set()
    pending = {section: dict(values) for section, values in sections.items()}

    for line in lines:
        stripped = line.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            if current_section in pending:
                output.extend(_section_lines(current_section, pending[current_section]))
                pending.pop(current_section, None)
            current_section = stripped[1:-1]
            seen_sections.add(current_section)
            output.append(line)
            continue
        if current_section in pending:
            key = stripped.split("=", 1)[0].strip() if "=" in stripped and not stripped.startswith("#") else None
            section_pending = pending[current_section]
            if key in section_pending:
                output.append(f"{key} = {_toml_value(section_pending.pop(key))}")
                continue
        output.append(line)

    if current_section in pending:
        output.extend(_section_lines(current_section, pending[current_section]))
        pending.pop(current_section, None)
    for section_name, values in sections.items():
        if section_name in seen_sections or section_name not in pending:
            continue
        if output and output[-1].strip():
            output.append("")
        output.append(f"[{section_name}]")
        output.extend(_section_lines(section_name, values))

    path.write_text("\n".join(output) + "\n", encoding="utf-8")


def _section_lines(section: str | None, values: dict[str, Any]) -> list[str]:
    order = {
        "fields": ["mode", "field_snapshot", "plasma_toml", "emses_output_directory"],
        "domain": ["lower", "upper", "periodic_axes", "grid_shape"],
        "charging": ["use_photoemission"],
        "photoemission": [
            "explicit_charging",
            "plasma_toml",
            "current_density",
            "ray_zenith_angle_deg",
            "ray_azimuth_angle_deg",
            "species_index",
            "decrease_current_according_to_incident_angle",
            "periodic_raycast",
            "max_periodic_shift",
        ],
    }.get(section or "", list(values.keys()))
    ordered_keys = [key for key in order if key in values]
    ordered_keys.extend(key for key in values if key not in ordered_keys)
    return [f"{key} = {_toml_value(values[key])}" for key in ordered_keys]


def _toml_value(value: Any) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        escaped = value.replace("\\", "\\\\").replace('"', '\\"')
        return f'"{escaped}"'
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(_toml_value(item) for item in value) + "]"
    if isinstance(value, float):
        return repr(float(value))
    return str(value)


__all__ = ["main"]
