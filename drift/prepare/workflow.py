from __future__ import annotations

from dataclasses import asdict
from drift.prepare.pipeline import PipelineDeclaration

from collections.abc import Callable
from pathlib import Path
from typing import Any, Optional

from drift.config import DRIFT_CONFIG_SECTIONS
from drift.config import load_toml as _load_toml
from drift.config import require_known_sections as _require_known_sections
from drift.prepare.beach import prepare_beach_case_plan
from drift.prepare.config_values import string_or_none
from drift.prepare.manifest import write_manifest
from drift.prepare.vdist import prepare_requested_vdist_luts
from drift.prepare.workflow_inputs import beach_case_plan_settings
from drift.prepare.workflow_inputs import ensure_prepare_directories
from drift.prepare.workflow_inputs import prepare_output_paths
from drift.prepare.workflow_inputs import resolve_prepare_inputs
from drift.prepare.workflow_inputs import surface_vdist_currents_for_plan
from drift.prepare.workflow_inputs import vdist_prepare_paths
from drift.prepare.workflow_inputs import vdist_prepare_settings
from drift.prepare.workflow_manifest import initial_prepare_manifest
from drift.prepare.workflow_steps import build_release_kernel_from_beach_step
from drift.prepare.workflow_steps import import_mpiemses_field_snapshot_step
from drift.prepare.workflow_steps import record_missing_field_snapshot_step
from drift.progress import create_progress_reporter


def prepare_phase(
    *,
    config_path: str,
    output_directory: str,
    mpiemses_output: Optional[str] = None,
    plasma_toml: Optional[str] = None,
    field_path: Optional[str] = None,
    charging_lut_path: Optional[str] = None,
    surface_charging_lut_path: Optional[str] = None,
    release_kernel_path: Optional[str] = None,
    beach_path: Optional[str] = None,
    release_config_path: Optional[str] = None,
    vdist_targets: str = "both",
    vdist_command_template: Optional[str] = None,
    vdist_workdir: Optional[str] = None,
    vdist_psi_grid: Optional[list[float]] = None,
    vdist_input_units: Optional[str] = None,
    vdist_species_mode: Optional[str] = None,
    vdist_max_grid_targets: Optional[int] = None,
    vdist_max_surface_targets: Optional[int] = None,
    beach_representative_count: Optional[int] = None,
    beach_command_template: Optional[str] = None,
    beach_workdir: Optional[str] = None,
    execute: bool = False,
    run_vdist: bool = False,
    progress: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    config_file = Path(config_path).resolve()
    _progress(progress, f"loading config {config_file}")
    config = _load_toml(str(config_file))
    _require_known_sections(config, DRIFT_CONFIG_SECTIONS, path=str(config_file))
    base_dir = config_file.parent
    declaration_config = dict(config)
    declaration_config["source"] = dict(config.get("source", {}))
    if declaration_config["source"].get("release_kernels"):
        declaration_config["source"]["release_kernels"] = str(base_dir / declaration_config["source"]["release_kernels"])
    declaration = PipelineDeclaration.from_config(declaration_config)
    workspace_dir = base_dir
    output = Path(output_directory).resolve()
    _progress(progress, f"using prepare output directory {output}")
    output.mkdir(parents=True, exist_ok=True)

    resolved = resolve_prepare_inputs(
        config=config,
        base_dir=base_dir,
        workspace_dir=workspace_dir,
        output=output,
        mpiemses_output=mpiemses_output,
        plasma_toml=plasma_toml,
        field_path=field_path,
        charging_lut_path=charging_lut_path,
        surface_charging_lut_path=surface_charging_lut_path,
        release_kernel_path=release_kernel_path,
        beach_path=beach_path,
        release_config_path=release_config_path,
        vdist_targets=vdist_targets,
        vdist_command_template=vdist_command_template,
        vdist_workdir=vdist_workdir,
        vdist_psi_grid=vdist_psi_grid,
        vdist_input_units=vdist_input_units,
        vdist_species_mode=vdist_species_mode,
        vdist_max_grid_targets=vdist_max_grid_targets,
        vdist_max_surface_targets=vdist_max_surface_targets,
        beach_representative_count=beach_representative_count,
        beach_command_template=beach_command_template,
        beach_workdir=beach_workdir,
    )
    emses_dir = resolved.emses_dir
    plasma = resolved.plasma
    field = resolved.field
    charging_lut = resolved.charging_lut
    surface_charging_lut = resolved.surface_charging_lut
    release_kernel = resolved.release_kernel
    beach_history = resolved.beach_history
    release_config = resolved.release_config
    _progress(
        progress,
        "resolved inputs: "
        f"field={string_or_none(resolved.field)}, plasma={string_or_none(resolved.plasma)}, "
        f"charging_lut={string_or_none(resolved.charging_lut)}, "
        f"release_kernels={string_or_none(resolved.release_kernel)}",
    )

    output_paths = prepare_output_paths(output)
    ensure_prepare_directories(output_paths)
    _progress(progress, "ensured prepare work directories")

    field_for_tables = field
    manifest = initial_prepare_manifest(
        config_file=config_file,
        output_paths=output_paths,
        execute=execute,
        run_vdist=run_vdist,
        resolved=resolved,
    )

    manifest["pipeline"] = asdict(declaration)

    if resolved.beach_representative_count is not None and int(resolved.beach_representative_count) < 0:
        raise ValueError("beach representative count must be non-negative")

    imported_field = import_mpiemses_field_snapshot_step(
        manifest,
        emses_dir=emses_dir,
        plasma=plasma,
        field_snapshot=field,
        output_paths=output_paths,
        execute=execute,
        progress=progress,
    )
    if imported_field is not None:
        field_for_tables = imported_field

    if field_for_tables is None:
        record_missing_field_snapshot_step(manifest, emses_dir=emses_dir, output_paths=output_paths)

    charging_lut, surface_charging_lut = prepare_requested_vdist_luts(
        manifest,
        settings=vdist_prepare_settings(resolved),
        paths=vdist_prepare_paths(output_paths),
        field_for_tables=field_for_tables,
        charging_lut=charging_lut,
        surface_charging_lut=surface_charging_lut,
        plasma=plasma,
        execute=execute,
        run_vdist=run_vdist,
        progress=progress,
    )

    if resolved.beach_representative_count is not None and int(resolved.beach_representative_count) > 0:
        prepare_beach_case_plan(
            manifest,
            field_for_tables=field_for_tables,
            output=output_paths.release_dir,
            currents_path=surface_vdist_currents_for_plan(output, resolved.vdist_target_mode),
            velocity_distribution_path=resolved.surface_velocity_distribution,
            settings=beach_case_plan_settings(resolved),
            release_config=release_config,
            execute=execute,
            progress=progress,
        )

    build_release_kernel_from_beach_step(
        manifest,
        release_kernel=release_kernel,
        field_for_tables=field_for_tables,
        charging_lut=charging_lut,
        surface_charging_lut=surface_charging_lut,
        beach_history=beach_history,
        release_config=release_config,
        output_paths=output_paths,
        execute=execute,
        progress=progress,
    )

    _progress(progress, f"writing prepare manifest {output / 'prepare_manifest.json'}")
    write_manifest(output / "prepare_manifest.json", manifest)
    return manifest


def _progress(progress: Callable[[str], None] | None, message: str) -> None:
    if progress is not None:
        progress(message)


def run_prepare_command(args: Any, *, label: str, execute: bool, run_vdist: bool) -> int:
    progress = create_progress_reporter(label)
    progress(f"reading prepare config {args.config}")
    manifest = prepare_phase(
        config_path=args.config,
        output_directory=args.output,
        mpiemses_output=args.mpiemses_output,
        plasma_toml=args.plasma_toml,
        field_path=args.field,
        charging_lut_path=args.charging_lut,
        surface_charging_lut_path=args.surface_charging_lut,
        release_kernel_path=args.release_kernel,
        beach_path=args.beach,
        release_config_path=args.release_config,
        vdist_targets=args.vdist_targets,
        vdist_command_template=args.vdist_command_template,
        vdist_workdir=args.vdist_workdir,
        vdist_psi_grid=args.vdist_psi,
        vdist_input_units=args.vdist_input_units,
        vdist_species_mode=args.vdist_species_mode,
        vdist_max_grid_targets=args.vdist_max_grid_targets,
        vdist_max_surface_targets=args.vdist_max_surface_targets,
        beach_representative_count=args.beach_representative_count,
        beach_command_template=args.beach_command_template,
        beach_workdir=args.beach_workdir,
        execute=execute,
        run_vdist=run_vdist,
        progress=progress,
    )
    progress(f"wrote manifest {manifest['outputs']['manifest']}")
    print(f"wrote {manifest['outputs']['manifest']}")
    return 0


def main(args: Any) -> int:
    return run_prepare_command(args, label="prepare", execute=args.execute, run_vdist=args.run_vdist)


__all__ = ["main", "prepare_phase", "run_prepare_command"]
