from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .workflow import VdistPreparePaths
    from .workflow import VdistPrepareSettings


@dataclass(frozen=True)
class VdistRequest:
    target: str
    needed: bool
    paths: dict[str, Path]
    input_key: str
    max_targets: int | None
    selection: str


@dataclass(frozen=True)
class VdistTargetPaths:
    target: str
    jobs_path: Path
    runlist_path: Path
    execution_path: Path
    currents_path: Path
    lut_path: Path
    workdir: str
    workdir_path: Path
    lut_output_key: str
    max_targets: int | None
    selection: str


def vdist_requests(
    settings: "VdistPrepareSettings",
    paths: "VdistPreparePaths",
    charging_lut: Path | None,
    surface_charging_lut: Path | None,
) -> tuple[VdistRequest, ...]:
    needs_grid_vdist = settings.target_mode in {"grid", "both"} and charging_lut is None
    needs_surface_vdist = settings.target_mode in {"surface", "both"} and surface_charging_lut is None
    return (
        VdistRequest(
            "grid",
            needs_grid_vdist,
            paths.grid,
            "charging_lut",
            settings.max_grid_targets,
            settings.grid_selection,
        ),
        VdistRequest(
            "surface",
            needs_surface_vdist,
            paths.surface,
            "surface_charging_lut",
            settings.max_surface_targets,
            settings.surface_selection,
        ),
    )


def vdist_target_paths(
    *,
    request: VdistRequest,
    vdist_workdir: str | None,
) -> VdistTargetPaths:
    target = request.target
    target_workdir = _target_vdist_workdir(vdist_workdir, target)
    return VdistTargetPaths(
        target=target,
        jobs_path=request.paths["jobs"],
        runlist_path=request.paths["runlist"],
        execution_path=request.paths["execution"],
        currents_path=request.paths["currents"],
        lut_path=request.paths["lut"],
        workdir=target_workdir,
        workdir_path=_runlist_workdir_for_manifest(request.paths["runlist"], target_workdir),
        lut_output_key=request.input_key,
        max_targets=request.max_targets,
        selection=request.selection,
    )


def _target_vdist_workdir(workdir: str | None, target: str) -> str:
    if workdir is None or str(workdir).strip() == "":
        return "work"
    return str(Path(str(workdir)) / target)


def _runlist_workdir_for_manifest(runlist_path: Path, workdir: str) -> Path:
    path = Path(workdir)
    if path.is_absolute():
        return path
    return runlist_path.parent / path


__all__ = [
    "VdistRequest",
    "VdistTargetPaths",
    "vdist_requests",
    "vdist_target_paths",
]
