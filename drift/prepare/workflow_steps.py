from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any

from drift.io.mpiemses import load_mpiemses_field_snapshot
from drift.prepare.manifest import last_step
from drift.prepare.manifest import record_step
from drift.prepare.manifest import run_status
from drift.prepare.release import build_simple_release_kernel
from drift.prepare.workflow_inputs import PrepareOutputPaths


def import_mpiemses_field_snapshot_step(
    manifest: dict[str, Any],
    *,
    emses_dir: Path | None,
    plasma: Path | None,
    field_snapshot: Path | None,
    output_paths: PrepareOutputPaths,
    execute: bool,
    progress: Callable[[str], None] | None,
) -> Path | None:
    if emses_dir is None:
        return None
    if field_snapshot is not None:
        record_step(
            manifest,
            name="import_mpiemses_field_snapshot",
            status="skipped_existing",
            inputs={"output_directory": emses_dir, "plasma_toml": plasma, "field_snapshot": field_snapshot},
            outputs={"field_snapshot": field_snapshot},
            notes="Using the provided field snapshot; MPIEMSES import was not rerun.",
        )
        return field_snapshot
    record_step(
        manifest,
        name="import_mpiemses_field_snapshot",
        status=run_status(execute),
        inputs={"output_directory": emses_dir, "plasma_toml": plasma},
        outputs={"field_snapshot": output_paths.generated_field},
    )
    if not execute:
        return None
    _progress(progress, f"importing MPIEMSES field snapshot from {emses_dir}")
    snapshot = load_mpiemses_field_snapshot(output_directory=emses_dir, plasma_toml=plasma)
    _progress(progress, f"writing imported field snapshot {output_paths.generated_field}")
    snapshot.write(output_paths.generated_field)
    last_step(manifest)["status"] = "done"
    return output_paths.generated_field


def record_missing_field_snapshot_step(
    manifest: dict[str, Any],
    *,
    emses_dir: Path | None,
    output_paths: PrepareOutputPaths,
) -> None:
    record_step(
        manifest,
        name="provide_field_snapshot",
        status="missing_input",
        inputs={"field_snapshot": None, "mpiemses_output": emses_dir},
        outputs={"field_snapshot": output_paths.generated_field},
    )


def build_release_kernel_from_beach_step(
    manifest: dict[str, Any],
    *,
    release_kernel: Path | None,
    field_for_tables: Path | None,
    charging_lut: Path | None,
    surface_charging_lut: Path | None,
    beach_history: Path | None,
    release_config: Path | None,
    output_paths: PrepareOutputPaths,
    execute: bool,
    progress: Callable[[str], None] | None,
) -> Path | None:
    can_build = (
        release_kernel is None
        and field_for_tables is not None
        and beach_history is not None
        and release_config is not None
    )
    if can_build:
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
            manifest["inputs"]["release_kernels"] = str(output_paths.generated_release)
            last_step(manifest)["status"] = "done"
            return output_paths.generated_release
        return release_kernel
    if release_kernel is None:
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
    return release_kernel


def _progress(progress: Callable[[str], None] | None, message: str) -> None:
    if progress is not None:
        progress(message)


__all__ = [
    "build_release_kernel_from_beach_step",
    "import_mpiemses_field_snapshot_step",
    "record_missing_field_snapshot_step",
]
