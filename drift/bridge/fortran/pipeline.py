from __future__ import annotations

import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

from drift.bridge.fortran.charging_table import build_charging_table
from drift.bridge.fortran.field_table import build_field_table
from drift.bridge.fortran.finbound_table import build_finbound_table
from drift.bridge.fortran.launch_table import build_launch_table
from drift.bridge.fortran.output import convert_fortran_output
from drift.bridge.fortran.surface_table import build_surface_table
from drift.config import load_toml as _load_toml
from drift.config import section as _section
from drift.io.hdf5_schema import (
    validate_charging_lut_schema,
    validate_field_snapshot_schema,
    validate_release_kernels_schema,
)
from drift.workspace import (
    CHARGING_LUT,
    FIELD_SNAPSHOT,
    PLASMA_TOML,
    PREPARE_CHARGING_LUT,
    PREPARE_FIELD_SNAPSHOT,
    PREPARE_RELEASE_KERNELS,
    RELEASE_KERNELS,
)


@dataclass(frozen=True)
class PreparedFortranRun:
    config_path: Path
    raw_output_directory: Path
    hdf5_output: Path
    staging_directory: Path


def prepare_fortran_run(
    *,
    config_path: str,
    output_path: str,
    field_path: Optional[str] = None,
    charging_lut_path: Optional[str] = None,
    release_kernel_path: Optional[str] = None,
    raw_output_directory: Optional[str] = None,
    staging_directory: Optional[str] = None,
    n_particles: Optional[int] = None,
) -> PreparedFortranRun:
    config_file = Path(config_path).resolve()
    config = _load_toml(str(config_file))
    base_dir = config_file.parent
    workspace_dir = Path.cwd()
    output = Path(output_path).resolve()
    raw_output = Path(raw_output_directory).resolve() if raw_output_directory else _raw_output_from_config(config, base_dir)
    staging = (
        Path(staging_directory).resolve()
        if staging_directory
        else raw_output.parent / f"{raw_output.name}_prepared"
    )
    staging.mkdir(parents=True, exist_ok=True)

    fields = _section(config, "fields")
    mpiemses = _section(config, "mpiemses")
    collision = _section(config, "collision")
    field = _resolve_optional(field_path, base_dir)
    if field is None:
        field = _existing_or_none(_resolve_optional(fields.get("field_snapshot"), base_dir))
    if field is None:
        field = _first_existing_default(workspace_dir, FIELD_SNAPSHOT, PREPARE_FIELD_SNAPSHOT)
    plasma = (
        _existing_or_none(_resolve_optional(mpiemses.get("plasma_toml"), base_dir))
        or _existing_or_none(_resolve_optional(fields.get("plasma_toml"), base_dir))
        or _existing_or_none(_resolve_optional(collision.get("plasma_toml"), base_dir))
        or _first_existing_default(workspace_dir, PLASMA_TOML)
    )
    finbound_table_config = _resolve_optional(collision.get("finbound_table"), base_dir)
    charging = _section(config, "charging")
    source = _section(config, "source")
    release = _section(config, "release")
    charging_lut = _resolve_optional(charging_lut_path, base_dir)
    if charging_lut is None:
        charging_lut = _existing_or_none(_resolve_optional(charging.get("charging_lut"), base_dir))
    if charging_lut is None:
        charging_lut = _existing_or_none(_resolve_optional(charging.get("lut"), base_dir))
    if charging_lut is None:
        charging_lut = _first_existing_default(workspace_dir, CHARGING_LUT, PREPARE_CHARGING_LUT)
    release_kernel = _resolve_optional(release_kernel_path, base_dir)
    if release_kernel is None:
        release_kernel = _existing_or_none(_resolve_optional(source.get("release_kernels"), base_dir))
    if release_kernel is None:
        release_kernel = _existing_or_none(_resolve_optional(release.get("kernels"), base_dir))
    if release_kernel is None:
        release_kernel = _first_existing_default(workspace_dir, RELEASE_KERNELS, PREPARE_RELEASE_KERNELS)

    overrides: dict[str, dict[str, object]] = {
        "output": {"directory": str(raw_output)},
    }
    if field is not None:
        validate_field_snapshot_schema(field)
        field_table = staging / "field_table.csv"
        surface_table = staging / "surface_table.csv"
        build_field_table(field_path=str(field), output_path=str(field_table))
        build_surface_table(field_path=str(field), output_path=str(surface_table))
        overrides.setdefault("fields", {})["field_table"] = str(field_table)
        overrides.setdefault("collision", {})["surface_table"] = str(surface_table)
    if finbound_table_config is not None:
        overrides.setdefault("collision", {})["finbound_table"] = str(finbound_table_config)
    elif plasma is not None:
        finbound_table = staging / "finbound_table.csv"
        build_finbound_table(
            plasma_toml=str(plasma),
            field_path=None if field is None else str(field),
            output_path=str(finbound_table),
        )
        overrides.setdefault("collision", {})["finbound_table"] = str(finbound_table)
    if field is not None and release_kernel is not None:
        validate_release_kernels_schema(release_kernel)
        launch_table = staging / "launch_table.csv"
        launch_count = _launch_count(config, n_particles)
        build_launch_table(
            field_path=str(field),
            release_kernel_path=str(release_kernel),
            config_path=str(config_file),
            output_path=str(launch_table),
            n_particles=launch_count,
        )
        overrides.setdefault("source", {})["launch_table"] = str(launch_table)
        overrides.setdefault("source", {})["launch_table_repeat"] = True
        source_overrides = overrides.setdefault("source", {})
        if int(source.get("macro_particles_per_step", 0) or 0) <= 0:
            source_overrides["macro_particles_per_step"] = launch_count
            source_overrides.setdefault("end_step", 0)
    if field is not None and charging_lut is not None and release_kernel is not None:
        validate_charging_lut_schema(charging_lut)
        charging_table = staging / "charging_table.csv"
        build_charging_table(
            field_path=str(field),
            charging_lut_path=str(charging_lut),
            release_kernel_path=str(release_kernel),
            output_path=str(charging_table),
        )
        overrides.setdefault("charging", {})["charging_table"] = str(charging_table)

    prepared_config = staging / "drift_fortran.toml"
    _write_prepared_config(config_file, prepared_config, overrides)
    return PreparedFortranRun(
        config_path=prepared_config,
        raw_output_directory=raw_output,
        hdf5_output=output,
        staging_directory=staging,
    )


def run_fortran_pipeline(
    *,
    config_path: str,
    output_path: str,
    field_path: Optional[str] = None,
    charging_lut_path: Optional[str] = None,
    release_kernel_path: Optional[str] = None,
    raw_output_directory: Optional[str] = None,
    staging_directory: Optional[str] = None,
    executable: Optional[str] = None,
    layout: str = "auto",
    n_particles: Optional[int] = None,
) -> PreparedFortranRun:
    prepared = prepare_fortran_run(
        config_path=config_path,
        output_path=output_path,
        field_path=field_path,
        charging_lut_path=charging_lut_path,
        release_kernel_path=release_kernel_path,
        raw_output_directory=raw_output_directory,
        staging_directory=staging_directory,
        n_particles=n_particles,
    )
    command_executable = executable or shutil.which("drift-sim") or shutil.which("drift_run")
    if command_executable:
        command = [command_executable, str(prepared.config_path)]
    else:
        command = ["fpm", "run", "drift-sim", "--", str(prepared.config_path)]
    subprocess.run(command, check=True)
    convert_fortran_output(
        input_directory=str(prepared.raw_output_directory),
        output_path=str(prepared.hdf5_output),
        layout=layout,
    )
    return prepared


def _raw_output_from_config(config: dict[str, Any], base_dir: Path) -> Path:
    output = _section(config, "output").get("directory", "drift_output")
    path = Path(str(output))
    if not path.is_absolute():
        path = base_dir / path
    return path.resolve()


def _launch_count(config: dict[str, Any], n_particles: Optional[int]) -> int:
    if n_particles is not None:
        return max(1, int(n_particles))
    run = _section(config, "run")
    return max(1, int(run.get("n_particles", 1)))


def _resolve_optional(value: object, base_dir: Path) -> Optional[Path]:
    if value is None or str(value).strip() == "":
        return None
    path = Path(str(value))
    if not path.is_absolute():
        path = base_dir / path
    return path.resolve()


def _resolve_existing_default(path: Path, base_dir: Path) -> Optional[Path]:
    candidate = path if path.is_absolute() else base_dir / path
    return candidate.resolve() if candidate.exists() else None


def _first_existing_default(base_dir: Path, *paths: Path) -> Optional[Path]:
    for path in paths:
        candidate = _resolve_existing_default(path, base_dir)
        if candidate is not None:
            return candidate
    return None


def _existing_or_none(path: Optional[Path]) -> Optional[Path]:
    return path if path is not None and path.exists() else None


def _write_prepared_config(source: Path, output: Path, overrides: dict[str, dict[str, object]]) -> None:
    text = source.read_text(encoding="utf-8")
    with output.open("w", encoding="utf-8") as handle:
        handle.write(text)
        handle.write("\n\n# Generated by drift run-fortran-pipeline.\n")
        for section, values in overrides.items():
            handle.write(f"\n[{section}]\n")
            for key, value in values.items():
                handle.write(f"{key} = {_toml_value(value)}\n")


def _toml_value(value: object) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return repr(value)
    return '"' + str(value).replace("\\", "\\\\").replace('"', '\\"') + '"'


def main(args: Any) -> int:
    prepared = run_fortran_pipeline(
        config_path=args.config,
        output_path=args.output,
        field_path=args.field,
        charging_lut_path=args.charging_lut,
        release_kernel_path=args.release_kernel,
        raw_output_directory=args.raw_output,
        staging_directory=args.staging,
        executable=args.executable,
        layout=args.layout,
        n_particles=args.n_particles,
    )
    print(f"wrote {prepared.hdf5_output}")
    return 0


__all__ = ["PreparedFortranRun", "prepare_fortran_run", "run_fortran_pipeline", "main"]
