from __future__ import annotations

import shutil
from pathlib import Path
from typing import Any

from drift.charging.photoemission_config import drift_photoemission_section
from drift.io.mpiemses import load_mpiemses_field_snapshot
from drift.io.mpiemses_grid import (
    discover_mpiemses_output_directory,
    discover_mpiemses_plasma_inp,
    discover_mpiemses_plasma_toml,
)
from drift.progress import create_progress_reporter
from drift.workspace import FIELD_SNAPSHOT, PLASMA_TOML


def main(args: Any) -> int:
    progress = create_progress_reporter("import-mpiemses")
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
    value = getattr(args, "emses_directory", None)
    if value is None or str(value).strip() == "":
        raise ValueError("import-mpiemses requires an MPIEMSES3D simulation root directory")
    return Path(value).expanduser().resolve()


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
            "field_snapshot": _path_for_config(field_output),
            "plasma_toml": _path_for_config(plasma_output),
            "emses_output_directory": _path_for_config(emses_output_directory),
        },
        "domain": {
            "lower": [float(field.x[0]), float(field.y[0]), float(field.z[0])],
            "upper": [float(field.x[-1]), float(field.y[-1]), float(field.z[-1])],
            "periodic_axes": [bool(value) for value in field.periodic_axes],
        },
    }
    photoemission = _photoemission_config_from_plasma_toml(plasma_toml, plasma_output)
    if photoemission:
        sections["photoemission"] = photoemission
    return sections


def _photoemission_config_from_plasma_toml(plasma_toml: Path, plasma_output: Path) -> dict[str, Any]:
    return drift_photoemission_section(
        plasma_toml=plasma_toml,
        plasma_output_path=_path_for_config(plasma_output),
    )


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
        "fields": ["field_snapshot", "plasma_toml", "emses_output_directory"],
        "domain": ["lower", "upper", "periodic_axes"],
        "photoemission": [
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
