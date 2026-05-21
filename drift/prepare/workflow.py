from __future__ import annotations

import json
from collections.abc import Callable
from pathlib import Path
from typing import Any, Optional

from drift.config import load_toml as _load_toml
from drift.config import section as _section
from drift.prepare.beach_case_plan import build_beach_case_plan
from drift.prepare.beach_case_work import build_beach_case_work
from drift.prepare.collect_vdist_currents import collect_vdist_currents
from drift.prepare.import_vdist_currents import import_vdist_currents
from drift.prepare.release_kernel import build_simple_release_kernel
from drift.prepare.run_vdist_runlist import run_vdist_runlist
from drift.prepare.vdist_jobs import build_vdist_jobs, velocity_range_config_from_mapping
from drift.prepare.vdist_runlist import build_vdist_runlist
from drift.progress import create_progress_reporter
from drift.io.mpiemses import load_mpiemses_field_snapshot
from drift.workspace import (
    CHARGING_LUT,
    FIELD_SNAPSHOT,
    PLASMA_TOML,
    PREPARE_CHARGING_LUT,
    PREPARE_FIELD_SNAPSHOT,
    PREPARE_RELEASE_KERNELS,
    PREPARE_SURFACE_CHARGING_LUT,
    RELEASE_CONFIG_FILE,
    RELEASE_KERNELS,
    SURFACE_CHARGING_LUT,
)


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
    beach_representative_count: Optional[int] = None,
    beach_command_template: Optional[str] = None,
    beach_workdir: Optional[str] = None,
    execute: bool = False,
    run_vdist: bool = False,
    n_particles: Optional[int] = None,
    progress: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    config_file = Path(config_path).resolve()
    _progress(progress, f"loading config {config_file}")
    config = _load_toml(str(config_file))
    base_dir = config_file.parent
    workspace_dir = Path.cwd()
    output = Path(output_directory).resolve()
    _progress(progress, f"using prepare output directory {output}")
    output.mkdir(parents=True, exist_ok=True)

    mpiemses = _section(config, "mpiemses")
    fields = _section(config, "fields")
    charging = _section(config, "charging")
    source = _section(config, "source")
    release = _section(config, "release")
    beach = _section(config, "beach_postprocess")
    beach_cases = _section(config, "beach_cases")
    prepare = _section(config, "prepare")
    vdist = _section(config, "vdist")
    vdist_velocity_range = _section(config, "vdist_velocity_range")

    emses_dir = _resolve_optional(mpiemses_output, base_dir) or _resolve_optional(
        mpiemses.get("output_directory"),
        base_dir,
    )
    plasma = (
        _resolve_optional(plasma_toml, base_dir)
        or _existing_or_none(_resolve_optional(mpiemses.get("plasma_toml"), base_dir))
        or _existing_or_none(_resolve_optional(fields.get("plasma_toml"), base_dir))
        or _first_existing_default(workspace_dir, PLASMA_TOML)
    )
    field = _resolve_optional(field_path, base_dir)
    if field is None:
        field = _existing_or_none(_resolve_optional(fields.get("field_snapshot"), base_dir))
    if field is None:
        field = _first_existing_default(workspace_dir, FIELD_SNAPSHOT, PREPARE_FIELD_SNAPSHOT)
    charging_lut = _resolve_optional(charging_lut_path, base_dir)
    if charging_lut is None:
        charging_lut = _existing_or_none(_resolve_optional(charging.get("charging_lut"), base_dir))
    if charging_lut is None:
        charging_lut = _first_existing_default(workspace_dir, CHARGING_LUT, PREPARE_CHARGING_LUT)
    if charging_lut is None:
        charging_lut = _resolve_existing_default(output / "vdist" / "grid" / "charging_lut.h5", workspace_dir)
    surface_charging_lut = _resolve_optional(surface_charging_lut_path, base_dir)
    if surface_charging_lut is None:
        surface_charging_lut = _existing_or_none(_resolve_optional(charging.get("surface_charging_lut"), base_dir))
    if surface_charging_lut is None:
        surface_charging_lut = _first_existing_default(
            workspace_dir,
            SURFACE_CHARGING_LUT,
            PREPARE_SURFACE_CHARGING_LUT,
        )
    if surface_charging_lut is None:
        surface_charging_lut = _resolve_existing_default(
            output / "vdist" / "surface" / "surface_charging_lut.h5",
            workspace_dir,
        )
    release_kernel = _resolve_optional(release_kernel_path, base_dir)
    if release_kernel is None:
        release_kernel = _existing_or_none(_resolve_optional(source.get("release_kernels"), base_dir))
    if release_kernel is None:
        release_kernel = _first_existing_default(workspace_dir, RELEASE_KERNELS, PREPARE_RELEASE_KERNELS)
    if release_kernel is None:
        release_kernel = _resolve_existing_default(output / "release_kernels" / "release_kernels.h5", workspace_dir)
    beach_history = (
        _resolve_optional(beach_path, base_dir)
        or _resolve_optional(beach.get("charge_history"), base_dir)
    )
    release_config = (
        _resolve_optional(release_config_path, base_dir)
        or _resolve_optional(release.get("config"), base_dir)
        or _resolve_existing_default(RELEASE_CONFIG_FILE, workspace_dir)
    )
    surface_velocity_distribution = (
        _resolve_optional(beach_cases.get("velocity_distribution"), base_dir)
    )
    if vdist_command_template is None and vdist.get("command_template") is not None:
        vdist_command_template = str(vdist.get("command_template"))
    if vdist_workdir is None and vdist.get("workdir") is not None:
        vdist_workdir = str(vdist.get("workdir"))
    if vdist_psi_grid is None:
        vdist_psi_grid = _float_list(vdist.get("psi_grid"))
    if vdist_input_units is None:
        vdist_input_units = str(vdist.get("input_unit_system", "emses" if plasma else "si"))
    vdist_output_units = str(vdist.get("output_unit_system", "emses" if plasma else "si"))
    if vdist_max_grid_targets is None:
        vdist_max_grid_targets = _optional_int(vdist.get("max_grid_targets"))
    vdist_grid_selection = str(vdist.get("grid_selection", "feature_stratified"))
    vdist_interpolation_neighbors = _optional_int(vdist.get("interpolation_neighbors"))
    if vdist_interpolation_neighbors is None:
        vdist_interpolation_neighbors = 4
    vdist_velocity_range_config = velocity_range_config_from_mapping(vdist_velocity_range)
    if beach_representative_count is None:
        beach_representative_count = _optional_int(beach_cases.get("representative_count"))
    beach_assignment_neighbors = _optional_int(beach_cases.get("assignment_neighbors"))
    if beach_assignment_neighbors is None:
        beach_assignment_neighbors = 3
    beach_assignment_sigma = _optional_float(beach_cases.get("assignment_sigma"))
    beach_velocity_metric = str(beach_cases.get("velocity_distance_metric", "hellinger"))
    beach_velocity_weight = _optional_float(beach_cases.get("velocity_weight"))
    beach_feature_weight = _optional_float(beach_cases.get("feature_weight"))
    beach_velocity_radial_bins = _optional_int(beach_cases.get("velocity_radial_bins"))
    if beach_command_template is None and beach_cases.get("command_template") is not None:
        beach_command_template = str(beach_cases.get("command_template"))
    if beach_workdir is None and beach_cases.get("workdir") is not None:
        beach_workdir = str(beach_cases.get("workdir"))
    vdist_target_mode = str(vdist_targets).lower()
    if vdist_target_mode not in {"grid", "surface", "both"}:
        raise ValueError("vdist_targets must be 'grid', 'surface', or 'both'")
    _progress(
        progress,
        "resolved inputs: "
        f"field={_string_or_none(field)}, plasma={_string_or_none(plasma)}, "
        f"charging_lut={_string_or_none(charging_lut)}, release_kernels={_string_or_none(release_kernel)}",
    )

    release_dir = output / "release_kernels"
    grid_vdist = _vdist_paths(output, "grid")
    surface_vdist = _vdist_paths(output, "surface")
    vdist_runner = _vdist_runner_paths(output)
    default_vdist = grid_vdist if vdist_target_mode == "grid" else surface_vdist
    for directory in (
        vdist_runner["workdir"],
        grid_vdist["root"],
        grid_vdist["workdir"],
        surface_vdist["root"],
        surface_vdist["workdir"],
        release_dir,
    ):
        directory.mkdir(parents=True, exist_ok=True)
    _progress(progress, "ensured prepare work directories")

    generated_field = output / "field_snapshot.h5"
    generated_release = release_dir / "release_kernels.h5"
    field_for_tables = field
    manifest: dict[str, Any] = {
        "schema": "drift.prepare_manifest",
        "version": "0.1.0-dev",
        "config": str(config_file),
        "execute": bool(execute),
        "run_vdist": bool(run_vdist),
        "inputs": {
            "mpiemses_output": _string_or_none(emses_dir),
            "plasma_toml": _string_or_none(plasma),
            "field_snapshot": _string_or_none(field),
            "charging_lut": _string_or_none(charging_lut),
            "surface_charging_lut": _string_or_none(surface_charging_lut),
            "release_kernels": _string_or_none(release_kernel),
            "beach": _string_or_none(beach_history),
            "release_config": _string_or_none(release_config),
            "surface_velocity_distribution": _string_or_none(surface_velocity_distribution),
        },
        "outputs": {
            "field_snapshot": str(generated_field if emses_dir is not None else field) if field or emses_dir else None,
            "release_kernels": str(generated_release if release_kernel is None else release_kernel),
            "vdist_jobs": str(default_vdist["jobs"]),
            "vdist_runlist": str(default_vdist["runlist"]),
            "vdist_grid_jobs": str(grid_vdist["jobs"]),
            "vdist_grid_runlist": str(grid_vdist["runlist"]),
            "vdist_surface_jobs": str(surface_vdist["jobs"]),
            "vdist_surface_runlist": str(surface_vdist["runlist"]),
            "vdist_runner": str(vdist_runner["job"]),
            "vdist_runner_script": str(vdist_runner["script"]),
            "vdist_runner_workdir": str(vdist_runner["workdir"]),
            "vdist_workdir": str(default_vdist["workdir"]),
            "vdist_execution": str(default_vdist["execution"]),
            "vdist_grid_execution": str(grid_vdist["execution"]),
            "vdist_surface_execution": str(surface_vdist["execution"]),
            "vdist_currents": str(default_vdist["currents"]),
            "vdist_grid_currents": str(grid_vdist["currents"]),
            "vdist_surface_currents": str(surface_vdist["currents"]),
            "beach_case_plan": str(release_dir / "beach_case_plan.csv"),
            "release_kernel_assignment": str(release_dir / "release_kernel_assignment.csv"),
            "release_kernel_workdir": str(_release_workdir_for_manifest(release_dir, beach_workdir)),
            "charging_lut": str(grid_vdist["lut"]) if charging_lut is None else str(charging_lut),
            "surface_charging_lut": (
                str(surface_vdist["lut"])
                if surface_charging_lut is None
                else str(surface_charging_lut)
            ),
            "manifest": str(output / "prepare_manifest.json"),
        },
        "steps": [],
    }

    if beach_representative_count is not None and int(beach_representative_count) < 0:
        raise ValueError("beach representative count must be non-negative")

    if emses_dir is not None:
        _record_step(
            manifest,
            name="import_mpiemses_field_snapshot",
            status=_run_if(execute),
            inputs={"output_directory": emses_dir, "plasma_toml": plasma},
            outputs={"field_snapshot": generated_field},
        )
        if execute:
            _progress(progress, f"importing MPIEMSES field snapshot from {emses_dir}")
            snapshot = load_mpiemses_field_snapshot(output_directory=emses_dir, plasma_toml=plasma)
            _progress(progress, f"writing imported field snapshot {generated_field}")
            snapshot.write(generated_field)
            field_for_tables = generated_field
            _last_step(manifest)["status"] = "done"

    if field_for_tables is None:
        _record_step(
            manifest,
            name="provide_field_snapshot",
            status="missing_input",
            inputs={"field_snapshot": None, "mpiemses_output": emses_dir},
            outputs={"field_snapshot": generated_field},
        )

    needs_surface_vdist = surface_charging_lut is None and release_kernel is None
    if vdist_target_mode == "both" and (charging_lut is None or needs_surface_vdist):
        if field_for_tables is not None:
            if charging_lut is None:
                grid_lut = grid_vdist["lut"]
                _prepare_vdist_target(
                    manifest,
                    field_for_tables=field_for_tables,
                    output=output,
                    target="grid",
                    jobs_path=grid_vdist["jobs"],
                    runlist_path=grid_vdist["runlist"],
                    execution_path=grid_vdist["execution"],
                    currents_path=grid_vdist["currents"],
                    lut_path=grid_lut,
                    plasma=plasma,
                    vdist_command_template=vdist_command_template,
                    vdist_workdir=vdist_workdir,
                    vdist_psi_grid=vdist_psi_grid,
                    vdist_input_units=vdist_input_units,
                    vdist_output_units=vdist_output_units,
                    vdist_max_grid_targets=vdist_max_grid_targets,
                    vdist_grid_selection=vdist_grid_selection,
                    vdist_interpolation_neighbors=vdist_interpolation_neighbors,
                    vdist_velocity_range_config=vdist_velocity_range_config,
                    execute=execute,
                    run_vdist=run_vdist,
                    progress=progress,
                )
                if execute and run_vdist:
                    charging_lut = grid_lut
                    manifest["inputs"]["charging_lut"] = str(charging_lut)
                    manifest["outputs"]["charging_lut"] = str(charging_lut)
            if needs_surface_vdist:
                surface_lut = surface_vdist["lut"]
                _prepare_vdist_target(
                    manifest,
                    field_for_tables=field_for_tables,
                    output=output,
                    target="surface",
                    jobs_path=surface_vdist["jobs"],
                    runlist_path=surface_vdist["runlist"],
                    execution_path=surface_vdist["execution"],
                    currents_path=surface_vdist["currents"],
                    lut_path=surface_lut,
                    plasma=plasma,
                    vdist_command_template=vdist_command_template,
                    vdist_workdir=vdist_workdir,
                    vdist_psi_grid=vdist_psi_grid,
                    vdist_input_units=vdist_input_units,
                    vdist_output_units=vdist_output_units,
                    vdist_max_grid_targets=vdist_max_grid_targets,
                    vdist_grid_selection=vdist_grid_selection,
                    vdist_interpolation_neighbors=vdist_interpolation_neighbors,
                    vdist_velocity_range_config=vdist_velocity_range_config,
                    execute=execute,
                    run_vdist=run_vdist,
                    progress=progress,
                )
                if execute and run_vdist:
                    surface_charging_lut = surface_lut
                    manifest["inputs"]["surface_charging_lut"] = str(surface_charging_lut)
                    manifest["outputs"]["surface_charging_lut"] = str(surface_charging_lut)
        else:
            _record_step(
                manifest,
                name="build_grid_and_surface_vdist_luts",
                status="pending_external",
                inputs={"field_snapshot": field_for_tables, "plasma_toml": plasma},
                outputs={
                    "charging_lut": grid_vdist["lut"],
                    "surface_charging_lut": surface_vdist["lut"],
                },
                notes="Provide a field snapshot before running grid and surface vdist workflows.",
            )
    elif charging_lut is None:
        if field_for_tables is not None:
            _record_step(
                manifest,
                name="build_vdist_jobs",
                status=_run_if(execute),
                inputs={
                    "field_snapshot": field_for_tables,
                    "targets": vdist_targets,
                    "input_units": vdist_input_units,
                    "max_grid_targets": vdist_max_grid_targets if vdist_target_mode in {"grid", "both"} else None,
                    "grid_selection": vdist_grid_selection if vdist_target_mode in {"grid", "both"} else None,
                },
                outputs={"vdist_jobs": default_vdist["jobs"]},
                notes="Use this table to drive vdist-solver-fortran current-phi jobs.",
            )
            if execute:
                _progress(progress, f"building vdist jobs {default_vdist['jobs']}")
                build_vdist_jobs(
                    field_path=str(field_for_tables),
                    output_path=str(default_vdist["jobs"]),
                    targets=vdist_targets,
                    velocity_range_config=vdist_velocity_range_config,
                    input_unit_system=vdist_input_units,
                    plasma_toml=None if plasma is None else str(plasma),
                    max_grid_targets=vdist_max_grid_targets if vdist_target_mode in {"grid", "both"} else None,
                    grid_selection=vdist_grid_selection,
                )
                _last_step(manifest)["status"] = "done"
            _record_step(
                manifest,
                name="build_vdist_runlist",
                status=_run_if(execute),
                inputs={
                    "vdist_jobs": default_vdist["jobs"],
                    "command_template": vdist_command_template,
                    "psi_grid": vdist_psi_grid,
                    "input_units": vdist_input_units,
                    "output_units": vdist_output_units,
                },
                outputs={
                    "vdist_runlist": default_vdist["runlist"],
                    "vdist_workdir": default_vdist["workdir"],
                },
                notes="Each row points to a per-target JSON input and optional command-template expansion.",
            )
            if execute:
                _progress(progress, f"building vdist runlist {default_vdist['runlist']}")
                build_vdist_runlist(
                    jobs_path=str(default_vdist["jobs"]),
                    output_path=str(default_vdist["runlist"]),
                    workdir="work" if vdist_workdir is None else vdist_workdir,
                    command_template=None if vdist_command_template is None else str(vdist_command_template),
                    psi_grid=vdist_psi_grid,
                    input_unit_system=vdist_input_units,
                    plasma_toml=None if plasma is None else str(plasma),
                )
                _last_step(manifest)["status"] = "done"
            if execute and run_vdist:
                if vdist_command_template is None or str(vdist_command_template).strip() == "":
                    raise ValueError("pre-sim requires [vdist] command_template or --vdist-command-template")
                _record_step(
                    manifest,
                    name="run_vdist_runlist",
                    status="running",
                    inputs={"vdist_runlist": default_vdist["runlist"]},
                    outputs={"vdist_execution": default_vdist["execution"]},
                    notes="Runs the generated job.sh for each vdist target in its workdir.",
                )
                _progress(progress, f"running vdist runlist {default_vdist['runlist']}")
                run_vdist_runlist(
                    runlist_path=str(default_vdist["runlist"]),
                    log_path=str(default_vdist["execution"]),
                )
                _last_step(manifest)["status"] = "done"
                _record_step(
                    manifest,
                    name="collect_vdist_currents",
                    status="running",
                    inputs={"vdist_runlist": default_vdist["runlist"]},
                    outputs={"vdist_currents": default_vdist["currents"]},
                    notes="Collects per-target vdist current CSV files into a dense node/psi table.",
                )
                _progress(progress, f"collecting vdist currents {default_vdist['currents']}")
                collect_vdist_currents(
                    runlist_path=str(default_vdist["runlist"]),
                    output_path=str(default_vdist["currents"]),
                )
                _last_step(manifest)["status"] = "done"
                _record_step(
                    manifest,
                    name="import_vdist_currents",
                    status="running",
                    inputs={"vdist_currents": default_vdist["currents"]},
                    outputs={"charging_lut": default_vdist["lut"]},
                    notes="Converts collected vdist current-density sweeps into canonical charging_lut.h5.",
                )
                _progress(progress, f"importing vdist currents into {default_vdist['lut']}")
                import_vdist_currents(
                    input_path=str(default_vdist["currents"]),
                    output_path=str(default_vdist["lut"]),
                    input_unit_system=vdist_output_units,
                    plasma_toml=None if plasma is None else str(plasma),
                    field_path=str(field_for_tables) if vdist_target_mode == "grid" else None,
                    interpolation_neighbors=vdist_interpolation_neighbors,
                )
                charging_lut = default_vdist["lut"]
                manifest["inputs"]["charging_lut"] = str(charging_lut)
                manifest["outputs"]["charging_lut"] = str(charging_lut)
                _last_step(manifest)["status"] = "done"
            else:
                _record_step(
                    manifest,
                    name="build_charging_lut_with_vdist_solver",
                    status="pending_external",
                    inputs={"field_snapshot": field_for_tables, "plasma_toml": plasma},
                    outputs={"charging_lut": default_vdist["lut"]},
                    notes=(
                        "Run vdist-solver-fortran/current-phi workflow per grid or surface cell, "
                        "or use drift pre-sim with a command_template."
                    ),
                )
        else:
            _record_step(
                manifest,
                name="build_charging_lut_with_vdist_solver",
                status="pending_external",
                inputs={"field_snapshot": field_for_tables, "plasma_toml": plasma},
                outputs={"charging_lut": default_vdist["lut"]},
                notes="Provide a field snapshot before running vdist-solver-fortran/current-phi workflow.",
            )

    if execute and field_for_tables is not None:
        _record_step(
            manifest,
            name="build_vdist_runner",
            status="running",
            inputs={
                "vdist_targets": vdist_target_mode,
                "vdist_grid_runlist": grid_vdist["runlist"],
                "vdist_surface_runlist": surface_vdist["runlist"],
            },
            outputs={
                "vdist_runner": vdist_runner["job"],
                "vdist_runner_script": vdist_runner["script"],
                "vdist_runner_workdir": vdist_runner["workdir"],
            },
            notes="Writes the aggregate vdist job entry point for scheduler submission.",
        )
        _write_vdist_runner(output, targets=_target_names(vdist_target_mode), progress=progress)
        _last_step(manifest)["status"] = "done"

    if beach_representative_count is not None and int(beach_representative_count) > 0:
        _prepare_beach_case_plan(
            manifest,
            field_for_tables=field_for_tables,
            output=release_dir,
            representative_count=int(beach_representative_count),
            currents_path=_surface_vdist_currents_for_plan(output, vdist_target_mode),
            velocity_distribution_path=surface_velocity_distribution,
            velocity_metric=beach_velocity_metric,
            velocity_weight=beach_velocity_weight,
            feature_weight=beach_feature_weight,
            velocity_radial_bins=beach_velocity_radial_bins,
            neighbors=int(beach_assignment_neighbors),
            sigma=beach_assignment_sigma,
            command_template=beach_command_template,
            workdir=beach_workdir,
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
        _record_step(
            manifest,
            name="build_release_kernel_from_beach",
            status=_run_if(execute),
            inputs={
                "field_snapshot": field_for_tables,
                "charging_lut": charging_lut,
                "surface_charging_lut": surface_charging_lut,
                "beach": beach_history,
                "release_config": release_config,
            },
            outputs={"release_kernels": generated_release},
        )
        if execute:
            _progress(progress, f"building release kernels {generated_release}")
            release_gate_lut = surface_charging_lut or charging_lut
            build_simple_release_kernel(
                field_path=str(field_for_tables),
                config_path=str(release_config),
                output_path=str(generated_release),
                beach_path=str(beach_history),
                charging_lut_path=None if release_gate_lut is None else str(release_gate_lut),
                assignment_path=str(release_dir / "release_kernel_assignment.csv"),
            )
            release_kernel = generated_release
            manifest["inputs"]["release_kernels"] = str(release_kernel)
            _last_step(manifest)["status"] = "done"
    elif release_kernel is None:
        _record_step(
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
    _write_manifest(output / "prepare_manifest.json", manifest)
    return manifest


def _resolve_optional(value: object, base_dir: Path) -> Path | None:
    if value is None or str(value).strip() == "":
        return None
    path = Path(str(value))
    if not path.is_absolute():
        path = base_dir / path
    return path.resolve()


def _resolve_existing_default(path: Path, base_dir: Path) -> Path | None:
    candidate = path if path.is_absolute() else base_dir / path
    return candidate.resolve() if candidate.exists() else None


def _first_existing_default(base_dir: Path, *paths: Path) -> Path | None:
    for path in paths:
        candidate = _resolve_existing_default(path, base_dir)
        if candidate is not None:
            return candidate
    return None


def _existing_or_none(path: Path | None) -> Path | None:
    return path if path is not None and path.exists() else None


def _string_or_none(path: Path | None) -> str | None:
    return None if path is None else str(path)


def _float_list(value: object) -> list[float] | None:
    if value is None:
        return None
    if isinstance(value, (int, float)):
        return [float(value)]
    if isinstance(value, str):
        return [float(item) for item in value.split(",") if item.strip()]
    return [float(item) for item in value]


def _optional_int(value: object) -> int | None:
    if value is None or str(value).strip() == "":
        return None
    return int(value)


def _optional_float(value: object) -> float | None:
    if value is None or str(value).strip() == "":
        return None
    return float(value)


def _target_vdist_workdir(workdir: str | None, target: str) -> str:
    if workdir is None or str(workdir).strip() == "":
        return "work"
    return str(Path(str(workdir)) / target)


def _runlist_workdir_for_manifest(runlist_path: Path, workdir: str) -> Path:
    path = Path(workdir)
    if path.is_absolute():
        return path
    return runlist_path.parent / path


def _surface_vdist_currents_for_plan(output: Path, target_mode: str) -> Path:
    if target_mode == "both":
        return _vdist_paths(output, "surface")["currents"]
    return _vdist_paths(output, target_mode if target_mode in {"grid", "surface"} else "surface")["currents"]


def _target_names(target_mode: str) -> tuple[str, ...]:
    return ("grid", "surface") if target_mode == "both" else (target_mode,)


def _release_workdir_for_manifest(release_dir: Path, workdir: str | None) -> Path:
    if workdir is None or str(workdir).strip() == "":
        return release_dir / "work"
    path = Path(workdir)
    if path.is_absolute():
        return path
    return release_dir / path


def _vdist_paths(output: Path, target: str) -> dict[str, Path]:
    root = output / "vdist" / target
    lut_name = "charging_lut.h5" if target == "grid" else "surface_charging_lut.h5"
    return {
        "root": root,
        "jobs": root / "jobs.csv",
        "runlist": root / "runlist.csv",
        "execution": root / "execution.csv",
        "currents": root / "currents.csv",
        "lut": root / lut_name,
        "workdir": root / "work",
    }


def _vdist_runner_paths(output: Path) -> dict[str, Path]:
    root = output / "vdist"
    return {
        "root": root,
        "workdir": root / "work",
        "script": root / "run_vdist.sh",
        "job": root / "job.sh",
    }


def _write_vdist_runner(
    output: Path,
    *,
    targets: tuple[str, ...],
    progress: Callable[[str], None] | None = None,
) -> None:
    paths = _vdist_runner_paths(output)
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
            '    echo "skip $target: $runlist not found"',
            "    return 0",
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


def _prepare_beach_case_plan(
    manifest: dict[str, Any],
    *,
    field_for_tables: Path | None,
    output: Path,
    representative_count: int,
    currents_path: Path,
    velocity_distribution_path: Path | None,
    velocity_metric: str,
    velocity_weight: float | None,
    feature_weight: float | None,
    velocity_radial_bins: int | None,
    neighbors: int,
    sigma: float | None,
    command_template: str | None,
    workdir: str | None,
    release_config: Path | None,
    execute: bool,
    progress: Callable[[str], None] | None = None,
) -> None:
    plan_path = output / "beach_case_plan.csv"
    assignment_path = output / "release_kernel_assignment.csv"
    case_workdir = _release_workdir_for_manifest(output, workdir)
    outputs = {
        "beach_case_plan": plan_path,
        "release_kernel_assignment": assignment_path,
        "release_kernel_workdir": case_workdir,
    }
    if field_for_tables is None:
        _record_step(
            manifest,
            name="build_beach_case_plan",
            status="missing_input",
            inputs={
                "field_snapshot": field_for_tables,
                "representative_count": representative_count,
                "vdist_surface_currents": currents_path,
                "surface_velocity_distribution": velocity_distribution_path,
            },
            outputs=outputs,
            notes="Provide a field snapshot before selecting BEACH representative surface cases.",
        )
        return
    _record_step(
        manifest,
        name="build_beach_case_plan",
        status=_run_if(execute),
        inputs={
            "field_snapshot": field_for_tables,
            "representative_count": representative_count,
            "assignment_neighbors": neighbors,
            "assignment_sigma": sigma,
            "vdist_surface_currents": currents_path,
            "surface_velocity_distribution": velocity_distribution_path,
            "velocity_distance_metric": velocity_metric,
            "velocity_weight": velocity_weight,
            "feature_weight": feature_weight,
            "velocity_radial_bins": velocity_radial_bins,
            "command_template": command_template,
        },
        outputs=outputs,
        notes=(
            "Selects representative surface faces for expensive BEACH runs and writes "
            "distance-weighted assignments for non-representative faces."
        ),
    )
    if execute:
        _progress(progress, f"building BEACH representative case plan {plan_path}")
        build_beach_case_plan(
            field_path=str(field_for_tables),
            output_path=str(plan_path),
            assignment_path=str(assignment_path),
            representative_count=representative_count,
            currents_path=str(currents_path) if currents_path.exists() else None,
            velocity_distribution_path=(
                str(velocity_distribution_path)
                if velocity_distribution_path is not None and velocity_distribution_path.exists()
                else None
            ),
            velocity_distance_metric=velocity_metric,
            velocity_weight=velocity_weight,
            feature_weight=feature_weight,
            velocity_radial_bins=velocity_radial_bins,
            neighbors=neighbors,
            sigma=sigma,
        )
        _progress(progress, f"building BEACH case work directory {case_workdir}")
        build_beach_case_work(
            plan_path=plan_path,
            workdir=case_workdir,
            command_template=command_template,
            release_config_path=release_config,
            assignment_path=assignment_path,
        )
        _last_step(manifest)["status"] = "done"


def _prepare_vdist_target(
    manifest: dict[str, Any],
    *,
    field_for_tables: Path,
    output: Path,
    target: str,
    jobs_path: Path,
    runlist_path: Path,
    execution_path: Path,
    currents_path: Path,
    lut_path: Path,
    plasma: Path | None,
    vdist_command_template: str | None,
    vdist_workdir: str | None,
    vdist_psi_grid: list[float] | None,
    vdist_input_units: str,
    vdist_output_units: str,
    vdist_max_grid_targets: int | None,
    vdist_grid_selection: str,
    vdist_interpolation_neighbors: int,
    vdist_velocity_range_config: Any,
    execute: bool,
    run_vdist: bool,
    progress: Callable[[str], None] | None = None,
) -> None:
    target_workdir = _target_vdist_workdir(vdist_workdir, target)
    target_workdir_path = _runlist_workdir_for_manifest(runlist_path, target_workdir)
    _record_step(
        manifest,
        name=f"build_{target}_vdist_jobs",
        status=_run_if(execute),
        inputs={
            "field_snapshot": field_for_tables,
            "targets": target,
            "input_units": vdist_input_units,
            "max_grid_targets": vdist_max_grid_targets if target == "grid" else None,
            "grid_selection": vdist_grid_selection if target == "grid" else None,
        },
        outputs={"vdist_jobs": jobs_path},
        notes=f"Builds {target} targets with background phi/E context for vdist-solver-fortran.",
    )
    if execute:
        _progress(progress, f"building {target} vdist jobs {jobs_path}")
        build_vdist_jobs(
            field_path=str(field_for_tables),
            output_path=str(jobs_path),
            targets=target,
            velocity_range_config=vdist_velocity_range_config,
            input_unit_system=vdist_input_units,
            plasma_toml=None if plasma is None else str(plasma),
            max_grid_targets=vdist_max_grid_targets if target == "grid" else None,
            grid_selection=vdist_grid_selection,
        )
        _last_step(manifest)["status"] = "done"

    _record_step(
        manifest,
        name=f"build_{target}_vdist_runlist",
        status=_run_if(execute),
        inputs={
            "vdist_jobs": jobs_path,
            "command_template": vdist_command_template,
            "psi_grid": vdist_psi_grid,
            "input_units": vdist_input_units,
            "output_units": vdist_output_units,
        },
        outputs={
            "vdist_runlist": runlist_path,
            "vdist_workdir": target_workdir_path,
        },
        notes=f"Creates per-{target} current-phi job JSON files and job.sh scripts.",
    )
    if execute:
        _progress(progress, f"building {target} vdist runlist {runlist_path}")
        target_workdir_path.mkdir(parents=True, exist_ok=True)
        build_vdist_runlist(
            jobs_path=str(jobs_path),
            output_path=str(runlist_path),
            workdir=target_workdir,
            command_template=None if vdist_command_template is None else str(vdist_command_template),
            psi_grid=vdist_psi_grid,
            input_unit_system=vdist_input_units,
            plasma_toml=None if plasma is None else str(plasma),
        )
        _last_step(manifest)["status"] = "done"

    if execute and run_vdist:
        if vdist_command_template is None or str(vdist_command_template).strip() == "":
            raise ValueError("pre-sim requires [vdist] command_template or --vdist-command-template")
        _record_step(
            manifest,
            name=f"run_{target}_vdist_runlist",
            status="running",
            inputs={"vdist_runlist": runlist_path},
            outputs={"vdist_execution": execution_path},
            notes=f"Runs vdist-solver-fortran/current wrapper for each {target} target.",
        )
        _progress(progress, f"running {target} vdist runlist {runlist_path}")
        run_vdist_runlist(runlist_path=str(runlist_path), log_path=str(execution_path))
        _last_step(manifest)["status"] = "done"

        _record_step(
            manifest,
            name=f"collect_{target}_vdist_currents",
            status="running",
            inputs={"vdist_runlist": runlist_path},
            outputs={"vdist_currents": currents_path},
            notes=f"Collects {target} current CSV outputs into a dense current-phi table.",
        )
        _progress(progress, f"collecting {target} vdist currents {currents_path}")
        collect_vdist_currents(runlist_path=str(runlist_path), output_path=str(currents_path))
        _last_step(manifest)["status"] = "done"

        _record_step(
            manifest,
            name=f"import_{target}_vdist_currents",
            status="running",
            inputs={"vdist_currents": currents_path},
            outputs={"charging_lut": lut_path},
            notes=f"Converts {target} current sweeps into a canonical charging_lut product.",
        )
        _progress(progress, f"importing {target} vdist currents into {lut_path}")
        import_vdist_currents(
            input_path=str(currents_path),
            output_path=str(lut_path),
            input_unit_system=vdist_output_units,
            plasma_toml=None if plasma is None else str(plasma),
            field_path=str(field_for_tables) if target == "grid" else None,
            interpolation_neighbors=vdist_interpolation_neighbors,
        )
        _last_step(manifest)["status"] = "done"
    else:
        _record_step(
            manifest,
            name=f"build_{target}_charging_lut_with_vdist_solver",
            status="pending_external",
            inputs={"field_snapshot": field_for_tables, "plasma_toml": plasma},
            outputs={"charging_lut": lut_path},
            notes=(
                f"Run the {target} vdist-solver-fortran/current-phi workflow, "
                "or use drift pre-sim with a command_template."
            ),
        )


def _run_if(execute: bool) -> str:
    return "pending" if not execute else "running"


def _progress(progress: Callable[[str], None] | None, message: str) -> None:
    if progress is not None:
        progress(message)


def _record_step(
    manifest: dict[str, Any],
    *,
    name: str,
    status: str,
    inputs: dict[str, object],
    outputs: dict[str, object],
    notes: str | None = None,
) -> None:
    step = {
        "name": name,
        "status": status,
        "inputs": {key: _manifest_value(value) for key, value in inputs.items()},
        "outputs": {key: _manifest_value(value) for key, value in outputs.items()},
    }
    if notes is not None:
        step["notes"] = notes
    manifest["steps"].append(step)


def _last_step(manifest: dict[str, Any]) -> dict[str, Any]:
    return manifest["steps"][-1]


def _manifest_value(value: object) -> object:
    if isinstance(value, Path):
        return str(value)
    return value


def _write_manifest(path: Path, manifest: dict[str, Any]) -> None:
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def main(args: Any) -> int:
    progress = create_progress_reporter("prepare")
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
        beach_representative_count=args.beach_representative_count,
        beach_command_template=args.beach_command_template,
        beach_workdir=args.beach_workdir,
        execute=args.execute,
        run_vdist=args.run_vdist,
        n_particles=args.n_particles,
        progress=progress,
    )
    progress(f"wrote manifest {manifest['outputs']['manifest']}")
    print(f"wrote {manifest['outputs']['manifest']}")
    return 0


__all__ = ["main", "prepare_phase"]
