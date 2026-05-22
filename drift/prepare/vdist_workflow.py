from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from drift.prepare.collect_vdist_currents import collect_vdist_currents
from drift.prepare.import_vdist_currents import import_vdist_currents
from drift.prepare.manifest import last_step
from drift.prepare.manifest import record_step
from drift.prepare.manifest import run_status
from drift.prepare.paths import vdist_runner_paths
from drift.prepare.run_vdist_runlist import run_vdist_runlist
from drift.prepare.vdist_jobs import build_vdist_jobs
from drift.prepare.vdist_runlist import build_vdist_runlist


@dataclass(frozen=True)
class VdistPreparePaths:
    output: Path
    grid: dict[str, Path]
    surface: dict[str, Path]
    runner: dict[str, Path]


@dataclass(frozen=True)
class VdistPrepareSettings:
    target_mode: str
    command_template: str | None
    workdir: str | None
    psi_grid: list[float] | None
    input_units: str
    output_units: str
    max_grid_targets: int | None
    max_surface_targets: int | None
    grid_selection: str
    surface_selection: str
    interpolation_neighbors: int
    velocity_range_config: Any


@dataclass(frozen=True)
class _VdistTargetPaths:
    target: str
    jobs_path: Path
    runlist_path: Path
    execution_path: Path
    currents_path: Path
    lut_path: Path
    workdir: str
    workdir_path: Path
    lut_output_key: str


@dataclass(frozen=True)
class _VdistRequest:
    target: str
    needed: bool
    paths: dict[str, Path]
    input_key: str


def prepare_requested_vdist_luts(
    manifest: dict[str, Any],
    *,
    settings: VdistPrepareSettings,
    paths: VdistPreparePaths,
    field_for_tables: Path | None,
    charging_lut: Path | None,
    surface_charging_lut: Path | None,
    plasma: Path | None,
    execute: bool,
    run_vdist: bool,
    progress: Callable[[str], None] | None,
) -> tuple[Path | None, Path | None]:
    vdist_requests = _vdist_requests(settings, paths, charging_lut, surface_charging_lut)
    runner_targets = tuple(request.target for request in vdist_requests if request.needed)
    if not runner_targets:
        return charging_lut, surface_charging_lut

    if field_for_tables is None:
        _record_pending_vdist_inputs(
            manifest,
            paths=paths,
            needs_grid_vdist="grid" in runner_targets,
            needs_surface_vdist="surface" in runner_targets,
            plasma=plasma,
        )
        return charging_lut, surface_charging_lut

    for request in vdist_requests:
        if not request.needed:
            continue
        lut_path = request.paths["lut"]
        _prepare_vdist_target(
            manifest,
            field_for_tables=field_for_tables,
            target=request.target,
            jobs_path=request.paths["jobs"],
            runlist_path=request.paths["runlist"],
            execution_path=request.paths["execution"],
            currents_path=request.paths["currents"],
            lut_path=lut_path,
            plasma=plasma,
            settings=settings,
            execute=execute,
            run_vdist=run_vdist,
            progress=progress,
        )
        if execute and run_vdist:
            charging_lut, surface_charging_lut = _use_generated_vdist_lut(
                manifest,
                request=request,
                lut_path=lut_path,
                charging_lut=charging_lut,
                surface_charging_lut=surface_charging_lut,
            )

    if execute:
        _record_and_write_vdist_runner(
            manifest,
            paths=paths,
            target_mode=settings.target_mode,
            targets=runner_targets,
            progress=progress,
        )
    return charging_lut, surface_charging_lut


def _vdist_requests(
    settings: VdistPrepareSettings,
    paths: VdistPreparePaths,
    charging_lut: Path | None,
    surface_charging_lut: Path | None,
) -> tuple[_VdistRequest, ...]:
    needs_grid_vdist = settings.target_mode in {"grid", "both"} and charging_lut is None
    needs_surface_vdist = settings.target_mode in {"surface", "both"} and surface_charging_lut is None
    return (
        _VdistRequest("grid", needs_grid_vdist, paths.grid, "charging_lut"),
        _VdistRequest("surface", needs_surface_vdist, paths.surface, "surface_charging_lut"),
    )


def _use_generated_vdist_lut(
    manifest: dict[str, Any],
    *,
    request: _VdistRequest,
    lut_path: Path,
    charging_lut: Path | None,
    surface_charging_lut: Path | None,
) -> tuple[Path | None, Path | None]:
    if request.input_key == "charging_lut":
        charging_lut = lut_path
    elif request.input_key == "surface_charging_lut":
        surface_charging_lut = lut_path
    else:
        raise ValueError(f"unsupported vdist LUT input key: {request.input_key}")
    manifest["inputs"][request.input_key] = str(lut_path)
    manifest["outputs"][request.input_key] = str(lut_path)
    return charging_lut, surface_charging_lut


def _record_pending_vdist_inputs(
    manifest: dict[str, Any],
    *,
    paths: VdistPreparePaths,
    needs_grid_vdist: bool,
    needs_surface_vdist: bool,
    plasma: Path | None,
) -> None:
    pending_outputs: dict[str, Path] = {}
    if needs_grid_vdist:
        pending_outputs["charging_lut"] = paths.grid["lut"]
    if needs_surface_vdist:
        pending_outputs["surface_charging_lut"] = paths.surface["lut"]
    record_step(
        manifest,
        name="build_vdist_luts",
        status="pending_external",
        inputs={"field_snapshot": None, "plasma_toml": plasma},
        outputs=pending_outputs,
        notes="Provide a field snapshot before running requested vdist workflows.",
    )


def _record_and_write_vdist_runner(
    manifest: dict[str, Any],
    *,
    paths: VdistPreparePaths,
    target_mode: str,
    targets: tuple[str, ...],
    progress: Callable[[str], None] | None,
) -> None:
    record_step(
        manifest,
        name="build_vdist_runner",
        status="running",
        inputs={
            "vdist_targets": target_mode,
            "vdist_grid_runlist": paths.grid["runlist"],
            "vdist_surface_runlist": paths.surface["runlist"],
        },
        outputs={
            "vdist_runner": paths.runner["job"],
            "vdist_runner_script": paths.runner["script"],
            "vdist_runner_workdir": paths.runner["workdir"],
        },
        notes="Writes the aggregate vdist job entry point for scheduler submission.",
    )
    _write_vdist_runner(paths.output, targets=targets, progress=progress)
    last_step(manifest)["status"] = "done"


def _write_vdist_runner(
    output: Path,
    *,
    targets: tuple[str, ...],
    progress: Callable[[str], None] | None = None,
) -> None:
    paths = vdist_runner_paths(output)
    paths["workdir"].mkdir(parents=True, exist_ok=True)
    target_lines = "\n".join(f'run_one "{target}"' for target in targets)
    script = "\n".join(
        [
            "#!/usr/bin/env bash",
            "set -euo pipefail",
            'ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"',
            'KEEP_GOING="${DRIFT_VDIST_KEEP_GOING:-1}"',
            "",
            "run_one() {",
            '  local target="$1"',
            '  local runlist="$ROOT/$target/runlist.csv"',
            '  local log="$ROOT/$target/execution.csv"',
            '  if [[ ! -f "$runlist" ]]; then',
            '    echo "missing $target vdist runlist: $runlist" >&2',
            "    return 1",
            "  fi",
            '  echo "run $target vdist: $runlist"',
            '  if [[ "$KEEP_GOING" == "1" || "$KEEP_GOING" == "true" ]]; then',
            '    drift run-vdist-runlist --runlist "$runlist" --log "$log" --keep-going',
            "  else",
            '    drift run-vdist-runlist --runlist "$runlist" --log "$log"',
            "  fi",
            "}",
            "",
            target_lines,
            "",
        ]
    )
    job = "\n".join(
        [
            "#!/usr/bin/env bash",
            "set -euo pipefail",
            'cd "$(dirname "${BASH_SOURCE[0]}")"',
            "bash ./run_vdist.sh",
            "",
        ]
    )
    _progress(progress, f"writing aggregate vdist runner {paths['job']}")
    paths["script"].write_text(script, encoding="utf-8")
    paths["job"].write_text(job, encoding="utf-8")
    paths["script"].chmod(0o755)
    paths["job"].chmod(0o755)


def _prepare_vdist_target(
    manifest: dict[str, Any],
    *,
    field_for_tables: Path,
    target: str,
    jobs_path: Path,
    runlist_path: Path,
    execution_path: Path,
    currents_path: Path,
    lut_path: Path,
    plasma: Path | None,
    settings: VdistPrepareSettings,
    execute: bool,
    run_vdist: bool,
    progress: Callable[[str], None] | None = None,
) -> None:
    target_paths = _vdist_target_paths(
        target=target,
        jobs_path=jobs_path,
        runlist_path=runlist_path,
        execution_path=execution_path,
        currents_path=currents_path,
        lut_path=lut_path,
        vdist_workdir=settings.workdir,
    )
    _record_and_build_vdist_jobs(
        manifest,
        target_paths,
        field_for_tables=field_for_tables,
        plasma=plasma,
        settings=settings,
        execute=execute,
        progress=progress,
    )
    _record_and_build_vdist_runlist(
        manifest,
        target_paths,
        plasma=plasma,
        settings=settings,
        execute=execute,
        progress=progress,
    )
    if execute and run_vdist:
        _run_collect_import_vdist(
            manifest,
            target_paths,
            field_for_tables=field_for_tables,
            plasma=plasma,
            settings=settings,
            progress=progress,
        )
    else:
        _record_pending_vdist_lut(manifest, target_paths, field_for_tables=field_for_tables, plasma=plasma)


def _vdist_target_paths(
    *,
    target: str,
    jobs_path: Path,
    runlist_path: Path,
    execution_path: Path,
    currents_path: Path,
    lut_path: Path,
    vdist_workdir: str | None,
) -> _VdistTargetPaths:
    target_workdir = _target_vdist_workdir(vdist_workdir, target)
    return _VdistTargetPaths(
        target=target,
        jobs_path=jobs_path,
        runlist_path=runlist_path,
        execution_path=execution_path,
        currents_path=currents_path,
        lut_path=lut_path,
        workdir=target_workdir,
        workdir_path=_runlist_workdir_for_manifest(runlist_path, target_workdir),
        lut_output_key="charging_lut" if target == "grid" else "surface_charging_lut",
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


def _record_and_build_vdist_jobs(
    manifest: dict[str, Any],
    target_paths: _VdistTargetPaths,
    *,
    field_for_tables: Path,
    plasma: Path | None,
    settings: VdistPrepareSettings,
    execute: bool,
    progress: Callable[[str], None] | None,
) -> None:
    target = target_paths.target
    record_step(
        manifest,
        name=f"build_{target}_vdist_jobs",
        status=run_status(execute),
        inputs={
            "field_snapshot": field_for_tables,
            "targets": target,
            "input_units": settings.input_units,
            "max_grid_targets": settings.max_grid_targets if target == "grid" else None,
            "max_surface_targets": settings.max_surface_targets if target == "surface" else None,
            "grid_selection": settings.grid_selection if target == "grid" else None,
            "surface_selection": settings.surface_selection if target == "surface" else None,
        },
        outputs={"vdist_jobs": target_paths.jobs_path},
        notes=f"Builds {target} targets with background phi/E context for vdist-solver-fortran.",
    )
    if execute:
        _progress(progress, f"building {target} vdist jobs {target_paths.jobs_path}")
        build_vdist_jobs(
            field_path=str(field_for_tables),
            output_path=str(target_paths.jobs_path),
            targets=target,
            velocity_range_config=settings.velocity_range_config,
            input_unit_system=settings.input_units,
            plasma_toml=None if plasma is None else str(plasma),
            max_grid_targets=settings.max_grid_targets if target == "grid" else None,
            grid_selection=settings.grid_selection,
            max_surface_targets=settings.max_surface_targets if target == "surface" else None,
            surface_selection=settings.surface_selection,
        )
        last_step(manifest)["status"] = "done"


def _record_and_build_vdist_runlist(
    manifest: dict[str, Any],
    target_paths: _VdistTargetPaths,
    *,
    plasma: Path | None,
    settings: VdistPrepareSettings,
    execute: bool,
    progress: Callable[[str], None] | None,
) -> None:
    target = target_paths.target
    record_step(
        manifest,
        name=f"build_{target}_vdist_runlist",
        status=run_status(execute),
        inputs={
            "vdist_jobs": target_paths.jobs_path,
            "command_template": settings.command_template,
            "psi_grid": settings.psi_grid,
            "input_units": settings.input_units,
            "output_units": settings.output_units,
        },
        outputs={
            "vdist_runlist": target_paths.runlist_path,
            "vdist_workdir": target_paths.workdir_path,
        },
        notes=f"Creates per-{target} current-phi job JSON files and job.sh scripts.",
    )
    if execute:
        _progress(progress, f"building {target} vdist runlist {target_paths.runlist_path}")
        target_paths.workdir_path.mkdir(parents=True, exist_ok=True)
        build_vdist_runlist(
            jobs_path=str(target_paths.jobs_path),
            output_path=str(target_paths.runlist_path),
            workdir=target_paths.workdir,
            command_template=None if settings.command_template is None else str(settings.command_template),
            psi_grid=settings.psi_grid,
            input_unit_system=settings.input_units,
            plasma_toml=None if plasma is None else str(plasma),
        )
        last_step(manifest)["status"] = "done"


def _run_collect_import_vdist(
    manifest: dict[str, Any],
    target_paths: _VdistTargetPaths,
    *,
    field_for_tables: Path,
    plasma: Path | None,
    settings: VdistPrepareSettings,
    progress: Callable[[str], None] | None,
) -> None:
    target = target_paths.target
    if settings.command_template is None or str(settings.command_template).strip() == "":
        raise ValueError("running vdist requires [vdist] command_template or --vdist-command-template")
    record_step(
        manifest,
        name=f"run_{target}_vdist_runlist",
        status="running",
        inputs={"vdist_runlist": target_paths.runlist_path},
        outputs={"vdist_execution": target_paths.execution_path},
        notes=f"Runs vdist-solver-fortran/current wrapper for each {target} target.",
    )
    _progress(progress, f"running {target} vdist runlist {target_paths.runlist_path}")
    run_vdist_runlist(runlist_path=str(target_paths.runlist_path), log_path=str(target_paths.execution_path))
    last_step(manifest)["status"] = "done"

    record_step(
        manifest,
        name=f"collect_{target}_vdist_currents",
        status="running",
        inputs={"vdist_runlist": target_paths.runlist_path},
        outputs={"vdist_currents": target_paths.currents_path},
        notes=f"Collects {target} current CSV outputs into a dense current-phi table.",
    )
    _progress(progress, f"collecting {target} vdist currents {target_paths.currents_path}")
    collect_vdist_currents(runlist_path=str(target_paths.runlist_path), output_path=str(target_paths.currents_path))
    last_step(manifest)["status"] = "done"

    record_step(
        manifest,
        name=f"import_{target}_vdist_currents",
        status="running",
        inputs={"vdist_currents": target_paths.currents_path},
        outputs={target_paths.lut_output_key: target_paths.lut_path},
        notes=f"Converts {target} current sweeps into a canonical charging_lut product.",
    )
    _progress(progress, f"importing {target} vdist currents into {target_paths.lut_path}")
    import_vdist_currents(
        input_path=str(target_paths.currents_path),
        output_path=str(target_paths.lut_path),
        input_unit_system=settings.output_units,
        plasma_toml=None if plasma is None else str(plasma),
        field_path=str(field_for_tables),
        interpolation_neighbors=settings.interpolation_neighbors,
    )
    last_step(manifest)["status"] = "done"


def _record_pending_vdist_lut(
    manifest: dict[str, Any],
    target_paths: _VdistTargetPaths,
    *,
    field_for_tables: Path,
    plasma: Path | None,
) -> None:
    target = target_paths.target
    record_step(
        manifest,
        name=f"build_{target}_charging_lut_with_vdist_solver",
        status="pending_external",
        inputs={"field_snapshot": field_for_tables, "plasma_toml": plasma},
        outputs={target_paths.lut_output_key: target_paths.lut_path},
        notes=(
            f"Run the {target} vdist-solver-fortran/current-phi workflow, "
            "or use drift pre-sim with a command_template."
        ),
    )


def _progress(progress: Callable[[str], None] | None, message: str) -> None:
    if progress is not None:
        progress(message)


__all__ = [
    "VdistPreparePaths",
    "VdistPrepareSettings",
    "prepare_requested_vdist_luts",
]
