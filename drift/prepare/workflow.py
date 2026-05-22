from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any, Optional

from drift.config import DRIFT_CONFIG_SECTIONS
from drift.config import load_toml as _load_toml
from drift.config import require_known_sections as _require_known_sections
from drift.prepare.beach.workflow import prepare_beach_case_plan
from drift.prepare.beach.workflow import release_workdir_for_manifest
from drift.prepare.config_values import string_or_none
from drift.prepare.manifest import last_step
from drift.prepare.manifest import record_step
from drift.prepare.manifest import run_status
from drift.prepare.manifest import write_manifest
from drift.prepare.release_kernel import build_simple_release_kernel
from drift.prepare.vdist.workflow import prepare_requested_vdist_luts
from drift.prepare.workflow_inputs import PrepareOutputPaths
from drift.prepare.workflow_inputs import ResolvedPrepareInputs
from drift.prepare.workflow_inputs import beach_case_plan_settings
from drift.prepare.workflow_inputs import ensure_prepare_directories
from drift.prepare.workflow_inputs import prepare_output_paths
from drift.prepare.workflow_inputs import resolve_prepare_inputs
from drift.prepare.workflow_inputs import surface_vdist_currents_for_plan
from drift.prepare.workflow_inputs import vdist_prepare_paths
from drift.prepare.workflow_inputs import vdist_prepare_settings
from drift.progress import create_progress_reporter
from drift.io.mpiemses import load_mpiemses_field_snapshot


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
    manifest = _initial_prepare_manifest(
        config_file=config_file,
        output_paths=output_paths,
        execute=execute,
        run_vdist=run_vdist,
        resolved=resolved,
    )

    if resolved.beach_representative_count is not None and int(resolved.beach_representative_count) < 0:
        raise ValueError("beach representative count must be non-negative")

    if emses_dir is not None:
        record_step(
            manifest,
            name="import_mpiemses_field_snapshot",
            status=run_status(execute),
            inputs={"output_directory": emses_dir, "plasma_toml": plasma},
            outputs={"field_snapshot": output_paths.generated_field},
        )
        if execute:
            _progress(progress, f"importing MPIEMSES field snapshot from {emses_dir}")
            snapshot = load_mpiemses_field_snapshot(output_directory=emses_dir, plasma_toml=plasma)
            _progress(progress, f"writing imported field snapshot {output_paths.generated_field}")
            snapshot.write(output_paths.generated_field)
            field_for_tables = output_paths.generated_field
            last_step(manifest)["status"] = "done"

    if field_for_tables is None:
        record_step(
            manifest,
            name="provide_field_snapshot",
            status="missing_input",
            inputs={"field_snapshot": None, "mpiemses_output": emses_dir},
            outputs={"field_snapshot": output_paths.generated_field},
        )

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

    can_build_release_from_beach = (
        release_kernel is None
        and field_for_tables is not None
        and beach_history is not None
        and release_config is not None
    )
    if can_build_release_from_beach:
        record_step(
            manifest,
            name="build_release_kernel_from_beach",
            status=run_status(execute),
            inputs={
                "field_snapshot": field_for_tables,
                "charging_lut": charging_lut,
                "surface_charging_lut": surface_charging_lut,
                "beach": beach_history,
                "release_config": release_config,
            },
            outputs={"release_kernels": output_paths.generated_release},
        )
        if execute:
            _progress(progress, f"building release kernels {output_paths.generated_release}")
            assignment_path = output_paths.release_dir / "release_kernel_assignment.csv"
            build_simple_release_kernel(
                field_path=str(field_for_tables),
                config_path=str(release_config),
                output_path=str(output_paths.generated_release),
                beach_path=str(beach_history),
                charging_lut_path=None if surface_charging_lut is None else str(surface_charging_lut),
                assignment_path=str(assignment_path) if assignment_path.exists() else None,
                require_beach=True,
            )
            release_kernel = output_paths.generated_release
            manifest["inputs"]["release_kernels"] = str(release_kernel)
            last_step(manifest)["status"] = "done"
    elif release_kernel is None:
        record_step(
            manifest,
            name="build_release_kernel_from_beach",
            status="pending_external",
            inputs={
                "field_snapshot": field_for_tables,
                "charging_lut": charging_lut,
                "surface_charging_lut": surface_charging_lut,
                "beach": beach_history,
                "release_config": release_config,
            },
            outputs={"release_kernels": "release_kernels.h5"},
            notes="Provide BEACH charge history and release_kernel.toml, then use drift build-release-kernels.",
        )

    _progress(progress, f"writing prepare manifest {output / 'prepare_manifest.json'}")
    write_manifest(output / "prepare_manifest.json", manifest)
    return manifest


def _initial_prepare_manifest(
    *,
    config_file: Path,
    output_paths: PrepareOutputPaths,
    execute: bool,
    run_vdist: bool,
    resolved: ResolvedPrepareInputs,
) -> dict[str, Any]:
    return {
        "schema": "drift.prepare_manifest",
        "version": "0.1.0-dev",
        "config": str(config_file),
        "execute": bool(execute),
        "run_vdist": bool(run_vdist),
        "inputs": _prepare_manifest_inputs(resolved),
        "outputs": _prepare_manifest_outputs(output_paths, resolved),
        "steps": [],
    }


def _prepare_manifest_inputs(resolved: ResolvedPrepareInputs) -> dict[str, str | None]:
    return {
        "mpiemses_output": string_or_none(resolved.emses_dir),
        "plasma_toml": string_or_none(resolved.plasma),
        "field_snapshot": string_or_none(resolved.field),
        "charging_lut": string_or_none(resolved.charging_lut),
        "surface_charging_lut": string_or_none(resolved.surface_charging_lut),
        "release_kernels": string_or_none(resolved.release_kernel),
        "beach": string_or_none(resolved.beach_history),
        "release_config": string_or_none(resolved.release_config),
        "surface_velocity_distribution": string_or_none(resolved.surface_velocity_distribution),
    }


def _prepare_manifest_outputs(
    output_paths: PrepareOutputPaths,
    resolved: ResolvedPrepareInputs,
) -> dict[str, str | None]:
    return {
        "field_snapshot": _manifest_field_snapshot_output(output_paths, resolved),
        "release_kernels": string_or_none(
            output_paths.generated_release if resolved.release_kernel is None else resolved.release_kernel
        ),
        "vdist_grid_jobs": str(output_paths.grid_vdist["jobs"]),
        "vdist_grid_runlist": str(output_paths.grid_vdist["runlist"]),
        "vdist_surface_jobs": str(output_paths.surface_vdist["jobs"]),
        "vdist_surface_runlist": str(output_paths.surface_vdist["runlist"]),
        "vdist_runner": str(output_paths.vdist_runner["job"]),
        "vdist_runner_script": str(output_paths.vdist_runner["script"]),
        "vdist_runner_workdir": str(output_paths.vdist_runner["workdir"]),
        "vdist_grid_execution": str(output_paths.grid_vdist["execution"]),
        "vdist_surface_execution": str(output_paths.surface_vdist["execution"]),
        "vdist_grid_currents": str(output_paths.grid_vdist["currents"]),
        "vdist_surface_currents": str(output_paths.surface_vdist["currents"]),
        "beach_case_plan": str(output_paths.release_dir / "beach_case_plan.csv"),
        "release_kernel_assignment": str(output_paths.release_dir / "release_kernel_assignment.csv"),
        "release_kernel_workdir": str(release_workdir_for_manifest(output_paths.release_dir, resolved.beach_workdir)),
        "charging_lut": _manifest_vdist_lut_output(
            requested=resolved.vdist_target_mode in {"grid", "both"},
            resolved_path=resolved.charging_lut,
            generated_path=output_paths.grid_vdist["lut"],
        ),
        "surface_charging_lut": _manifest_vdist_lut_output(
            requested=resolved.vdist_target_mode in {"surface", "both"},
            resolved_path=resolved.surface_charging_lut,
            generated_path=output_paths.surface_vdist["lut"],
        ),
        "manifest": str(output_paths.output / "prepare_manifest.json"),
    }


def _manifest_field_snapshot_output(
    output_paths: PrepareOutputPaths,
    resolved: ResolvedPrepareInputs,
) -> str | None:
    if resolved.emses_dir is not None:
        return str(output_paths.generated_field)
    return string_or_none(resolved.field)


def _manifest_vdist_lut_output(
    *,
    requested: bool,
    resolved_path: Path | None,
    generated_path: Path,
) -> str | None:
    if resolved_path is not None:
        return str(resolved_path)
    if requested:
        return str(generated_path)
    return None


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
