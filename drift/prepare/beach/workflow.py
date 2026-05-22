from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from drift.prepare.beach.case_plan import build_beach_case_plan
from drift.prepare.beach.case_work import build_beach_case_work
from drift.prepare.manifest import last_step
from drift.prepare.manifest import record_step
from drift.prepare.manifest import run_status


@dataclass(frozen=True)
class BeachCasePlanSettings:
    representative_count: int
    velocity_metric: str
    assignment_neighbors: int
    assignment_sigma: float | None
    velocity_weight: float | None
    feature_weight: float | None
    velocity_radial_bins: int | None
    command_template: str | None
    workdir: str | None


@dataclass(frozen=True)
class _BeachCasePlanPaths:
    plan_path: Path
    assignment_path: Path
    workdir: Path

    @property
    def manifest_outputs(self) -> dict[str, Path]:
        return {
            "beach_case_plan": self.plan_path,
            "release_kernel_assignment": self.assignment_path,
            "release_kernel_workdir": self.workdir,
        }


def release_workdir_for_manifest(release_dir: Path, workdir: str | None) -> Path:
    if workdir is None or str(workdir).strip() == "":
        return release_dir / "work"
    path = Path(workdir)
    if path.is_absolute():
        return path
    return release_dir / path


def prepare_beach_case_plan(
    manifest: dict[str, Any],
    *,
    field_for_tables: Path | None,
    output: Path,
    currents_path: Path | None,
    velocity_distribution_path: Path | None,
    settings: BeachCasePlanSettings,
    release_config: Path | None,
    execute: bool,
    progress: Callable[[str], None] | None = None,
) -> None:
    paths = _beach_case_plan_paths(output, settings.workdir)
    if field_for_tables is None:
        record_step(
            manifest,
            name="build_beach_case_plan",
            status="missing_input",
            inputs={
                "field_snapshot": field_for_tables,
                "representative_count": settings.representative_count,
                "vdist_surface_currents": currents_path,
                "surface_velocity_distribution": velocity_distribution_path,
            },
            outputs=paths.manifest_outputs,
            notes="Provide a field snapshot before selecting BEACH representative surface cases.",
        )
        return
    record_step(
        manifest,
        name="build_beach_case_plan",
        status=run_status(execute),
        inputs={
            "field_snapshot": field_for_tables,
            "representative_count": settings.representative_count,
            "assignment_neighbors": settings.assignment_neighbors,
            "assignment_sigma": settings.assignment_sigma,
            "vdist_surface_currents": currents_path,
            "surface_velocity_distribution": velocity_distribution_path,
            "velocity_distance_metric": settings.velocity_metric,
            "velocity_weight": settings.velocity_weight,
            "feature_weight": settings.feature_weight,
            "velocity_radial_bins": settings.velocity_radial_bins,
            "command_template": settings.command_template,
        },
        outputs=paths.manifest_outputs,
        notes=(
            "Selects representative surface faces for expensive BEACH runs and writes "
            "distance-weighted assignments for non-representative faces."
        ),
    )
    if execute:
        _execute_beach_case_plan(
            paths,
            field_for_tables=field_for_tables,
            currents_path=currents_path,
            velocity_distribution_path=velocity_distribution_path,
            settings=settings,
            release_config=release_config,
            progress=progress,
        )
        last_step(manifest)["status"] = "done"


def _beach_case_plan_paths(output: Path, workdir: str | None) -> _BeachCasePlanPaths:
    return _BeachCasePlanPaths(
        plan_path=output / "beach_case_plan.csv",
        assignment_path=output / "release_kernel_assignment.csv",
        workdir=release_workdir_for_manifest(output, workdir),
    )


def _execute_beach_case_plan(
    paths: _BeachCasePlanPaths,
    *,
    field_for_tables: Path,
    currents_path: Path | None,
    velocity_distribution_path: Path | None,
    settings: BeachCasePlanSettings,
    release_config: Path | None,
    progress: Callable[[str], None] | None,
) -> None:
    _progress(progress, f"building BEACH representative case plan {paths.plan_path}")
    build_beach_case_plan(
        field_path=str(field_for_tables),
        output_path=str(paths.plan_path),
        assignment_path=str(paths.assignment_path),
        representative_count=settings.representative_count,
        currents_path=str(currents_path) if currents_path is not None and currents_path.exists() else None,
        velocity_distribution_path=(
            str(velocity_distribution_path)
            if velocity_distribution_path is not None and velocity_distribution_path.exists()
            else None
        ),
        velocity_distance_metric=settings.velocity_metric,
        velocity_weight=settings.velocity_weight,
        feature_weight=settings.feature_weight,
        velocity_radial_bins=settings.velocity_radial_bins,
        neighbors=settings.assignment_neighbors,
        sigma=settings.assignment_sigma,
    )
    _progress(progress, f"building BEACH case work directory {paths.workdir}")
    build_beach_case_work(
        plan_path=paths.plan_path,
        workdir=paths.workdir,
        command_template=settings.command_template,
        release_config_path=release_config,
        assignment_path=paths.assignment_path,
    )


def _progress(progress: Callable[[str], None] | None, message: str) -> None:
    if progress is not None:
        progress(message)


__all__ = ["BeachCasePlanSettings", "prepare_beach_case_plan", "release_workdir_for_manifest"]
