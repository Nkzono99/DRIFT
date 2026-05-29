from __future__ import annotations

from pathlib import Path
from typing import Any

from drift.prepare.beach import release_workdir_for_manifest
from drift.prepare.config_values import string_or_none
from drift.prepare.workflow_inputs import PrepareOutputPaths
from drift.prepare.workflow_inputs import ResolvedPrepareInputs


def initial_prepare_manifest(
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
        "inputs": prepare_manifest_inputs(resolved),
        "outputs": prepare_manifest_outputs(output_paths, resolved),
        "steps": [],
    }


def prepare_manifest_inputs(resolved: ResolvedPrepareInputs) -> dict[str, str | None]:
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


def prepare_manifest_outputs(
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
    if resolved.field is not None:
        return str(resolved.field)
    if resolved.emses_dir is not None:
        return str(output_paths.generated_field)
    return None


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


__all__ = [
    "initial_prepare_manifest",
    "prepare_manifest_inputs",
    "prepare_manifest_outputs",
]
