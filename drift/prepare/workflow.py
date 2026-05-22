from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

from drift.config import DRIFT_CONFIG_SECTIONS
from drift.config import load_toml as _load_toml
from drift.config import require_known_sections as _require_known_sections
from drift.config import section as _section
from drift.prepare.beach_case_plan import build_beach_case_plan
from drift.prepare.beach_case_work import build_beach_case_work
from drift.prepare.collect_vdist_currents import collect_vdist_currents
from drift.prepare.config_values import existing_or_none
from drift.prepare.config_values import existing_output_path
from drift.prepare.config_values import existing_workspace_path
from drift.prepare.config_values import float_list
from drift.prepare.config_values import optional_float
from drift.prepare.config_values import optional_int
from drift.prepare.config_values import resolve_optional_path
from drift.prepare.config_values import string_or_none
from drift.prepare.defaults import DEFAULT_MAX_VDIST_TARGETS
from drift.prepare.import_vdist_currents import import_vdist_currents
from drift.prepare.manifest import last_step
from drift.prepare.manifest import record_step
from drift.prepare.manifest import run_status
from drift.prepare.manifest import write_manifest
from drift.prepare.paths import target_names, vdist_paths, vdist_runner_paths
from drift.prepare.release_kernel import build_simple_release_kernel
from drift.prepare.run_vdist_runlist import run_vdist_runlist
from drift.prepare.vdist_jobs import build_vdist_jobs, velocity_range_config_from_mapping
from drift.prepare.vdist_runlist import build_vdist_runlist
from drift.progress import create_progress_reporter
from drift.io.mpiemses import load_mpiemses_field_snapshot
from drift.workspace import (
    PLASMA_TOML,
    RELEASE_CONFIG_FILE,
)


@dataclass(frozen=True)
class _PrepareOutputPaths:
    output: Path
    release_dir: Path
    generated_field: Path
    generated_release: Path
    grid_vdist: dict[str, Path]
    surface_vdist: dict[str, Path]
    vdist_runner: dict[str, Path]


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


@dataclass(frozen=True)
class _ResolvedPrepareInputs:
    emses_dir: Path | None
    plasma: Path | None
    field: Path | None
    charging_lut: Path | None
    surface_charging_lut: Path | None
    release_kernel: Path | None
    beach_history: Path | None
    release_config: Path | None
    surface_velocity_distribution: Path | None
    vdist_command_template: str | None
    vdist_workdir: str | None
    vdist_psi_grid: list[float] | None
    vdist_input_units: str
    vdist_output_units: str
    vdist_max_grid_targets: int
    vdist_max_surface_targets: int
    vdist_grid_selection: str
    vdist_surface_selection: str
    vdist_interpolation_neighbors: int
    vdist_velocity_range_config: Any
    vdist_target_mode: str
    beach_representative_count: int | None
    beach_assignment_neighbors: int
    beach_assignment_sigma: float | None
    beach_velocity_metric: str
    beach_velocity_weight: float | None
    beach_feature_weight: float | None
    beach_velocity_radial_bins: int | None
    beach_command_template: str | None
    beach_workdir: str | None


@dataclass(frozen=True)
class _ResolvedVdistSettings:
    command_template: str | None
    workdir: str | None
    psi_grid: list[float] | None
    input_units: str
    output_units: str
    max_grid_targets: int
    max_surface_targets: int
    grid_selection: str
    surface_selection: str
    interpolation_neighbors: int
    velocity_range_config: Any
    target_mode: str


@dataclass(frozen=True)
class _ResolvedBeachSettings:
    representative_count: int | None
    assignment_neighbors: int
    assignment_sigma: float | None
    velocity_metric: str
    velocity_weight: float | None
    feature_weight: float | None
    velocity_radial_bins: int | None
    command_template: str | None
    workdir: str | None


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

    resolved = _resolve_prepare_inputs(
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

    output_paths = _prepare_output_paths(output)
    _ensure_prepare_directories(output_paths)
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

    charging_lut, surface_charging_lut = _prepare_requested_vdist_luts(
        manifest,
        resolved=resolved,
        output_paths=output_paths,
        field_for_tables=field_for_tables,
        charging_lut=charging_lut,
        surface_charging_lut=surface_charging_lut,
        plasma=plasma,
        execute=execute,
        run_vdist=run_vdist,
        progress=progress,
    )

    if resolved.beach_representative_count is not None and int(resolved.beach_representative_count) > 0:
        _prepare_beach_case_plan(
            manifest,
            field_for_tables=field_for_tables,
            output=output_paths.release_dir,
            representative_count=int(resolved.beach_representative_count),
            currents_path=_surface_vdist_currents_for_plan(output, resolved.vdist_target_mode),
            velocity_distribution_path=resolved.surface_velocity_distribution,
            velocity_metric=resolved.beach_velocity_metric,
            velocity_weight=resolved.beach_velocity_weight,
            feature_weight=resolved.beach_feature_weight,
            velocity_radial_bins=resolved.beach_velocity_radial_bins,
            neighbors=int(resolved.beach_assignment_neighbors),
            sigma=resolved.beach_assignment_sigma,
            command_template=resolved.beach_command_template,
            workdir=resolved.beach_workdir,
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


def _target_vdist_workdir(workdir: str | None, target: str) -> str:
    if workdir is None or str(workdir).strip() == "":
        return "work"
    return str(Path(str(workdir)) / target)


def _resolve_product_input_path(
    *,
    explicit: object,
    section_value: object,
    fallback_output: Path,
    fallback_relative: str,
    base_dir: Path,
) -> Path | None:
    path = resolve_optional_path(explicit, base_dir)
    if path is not None:
        return path
    path = existing_or_none(resolve_optional_path(section_value, base_dir))
    if path is not None:
        return path
    return existing_output_path(fallback_output, fallback_relative)


def _resolve_prepare_inputs(
    *,
    config: dict[str, Any],
    base_dir: Path,
    workspace_dir: Path,
    output: Path,
    mpiemses_output: str | None,
    plasma_toml: str | None,
    field_path: str | None,
    charging_lut_path: str | None,
    surface_charging_lut_path: str | None,
    release_kernel_path: str | None,
    beach_path: str | None,
    release_config_path: str | None,
    vdist_targets: str,
    vdist_command_template: str | None,
    vdist_workdir: str | None,
    vdist_psi_grid: list[float] | None,
    vdist_input_units: str | None,
    vdist_max_grid_targets: int | None,
    vdist_max_surface_targets: int | None,
    beach_representative_count: int | None,
    beach_command_template: str | None,
    beach_workdir: str | None,
) -> _ResolvedPrepareInputs:
    fields = _section(config, "fields")
    charging = _section(config, "charging")
    source = _section(config, "source")
    beach_cases = _section(config, "beach_cases")
    vdist = _section(config, "vdist")
    vdist_velocity_range = _section(config, "vdist_velocity_range")

    emses_dir = (
        resolve_optional_path(mpiemses_output, base_dir)
        or resolve_optional_path(fields.get("emses_output_directory"), base_dir)
    )
    plasma = (
        resolve_optional_path(plasma_toml, base_dir)
        or existing_or_none(resolve_optional_path(fields.get("plasma_toml"), base_dir))
        or existing_workspace_path(workspace_dir, PLASMA_TOML)
    )
    field = _resolve_product_input_path(
        explicit=field_path,
        section_value=fields.get("field_snapshot"),
        fallback_output=output,
        fallback_relative="field_snapshot.h5",
        base_dir=base_dir,
    )
    resolved_charging_lut = _resolve_product_input_path(
        explicit=charging_lut_path,
        section_value=charging.get("charging_lut"),
        fallback_output=output,
        fallback_relative="vdist/grid/charging_lut.h5",
        base_dir=base_dir,
    )
    resolved_surface_charging_lut = _resolve_product_input_path(
        explicit=surface_charging_lut_path,
        section_value=charging.get("surface_charging_lut"),
        fallback_output=output,
        fallback_relative="vdist/surface/surface_charging_lut.h5",
        base_dir=base_dir,
    )
    release_kernel = _resolve_product_input_path(
        explicit=release_kernel_path,
        section_value=source.get("release_kernels"),
        fallback_output=output,
        fallback_relative="release_kernels/release_kernels.h5",
        base_dir=base_dir,
    )
    resolved_vdist = _resolve_vdist_settings(
        vdist=vdist,
        vdist_velocity_range=vdist_velocity_range,
        plasma=plasma,
        targets=vdist_targets,
        command_template=vdist_command_template,
        workdir=vdist_workdir,
        psi_grid=vdist_psi_grid,
        input_units=vdist_input_units,
        max_grid_targets=vdist_max_grid_targets,
        max_surface_targets=vdist_max_surface_targets,
    )
    resolved_beach = _resolve_beach_settings(
        beach_cases=beach_cases,
        representative_count=beach_representative_count,
        command_template=beach_command_template,
        workdir=beach_workdir,
    )
    return _ResolvedPrepareInputs(
        emses_dir=emses_dir,
        plasma=plasma,
        field=field,
        charging_lut=resolved_charging_lut,
        surface_charging_lut=resolved_surface_charging_lut,
        release_kernel=release_kernel,
        beach_history=resolve_optional_path(beach_path, base_dir),
        release_config=(
            resolve_optional_path(release_config_path, base_dir)
            or existing_workspace_path(workspace_dir, RELEASE_CONFIG_FILE)
        ),
        surface_velocity_distribution=resolve_optional_path(
            beach_cases.get("velocity_distribution"), base_dir
        ),
        vdist_command_template=resolved_vdist.command_template,
        vdist_workdir=resolved_vdist.workdir,
        vdist_psi_grid=resolved_vdist.psi_grid,
        vdist_input_units=resolved_vdist.input_units,
        vdist_output_units=resolved_vdist.output_units,
        vdist_max_grid_targets=resolved_vdist.max_grid_targets,
        vdist_max_surface_targets=resolved_vdist.max_surface_targets,
        vdist_grid_selection=resolved_vdist.grid_selection,
        vdist_surface_selection=resolved_vdist.surface_selection,
        vdist_interpolation_neighbors=resolved_vdist.interpolation_neighbors,
        vdist_velocity_range_config=resolved_vdist.velocity_range_config,
        vdist_target_mode=resolved_vdist.target_mode,
        beach_representative_count=resolved_beach.representative_count,
        beach_assignment_neighbors=resolved_beach.assignment_neighbors,
        beach_assignment_sigma=resolved_beach.assignment_sigma,
        beach_velocity_metric=resolved_beach.velocity_metric,
        beach_velocity_weight=resolved_beach.velocity_weight,
        beach_feature_weight=resolved_beach.feature_weight,
        beach_velocity_radial_bins=resolved_beach.velocity_radial_bins,
        beach_command_template=resolved_beach.command_template,
        beach_workdir=resolved_beach.workdir,
    )


def _resolve_vdist_settings(
    *,
    vdist: dict[str, Any],
    vdist_velocity_range: dict[str, Any],
    plasma: Path | None,
    targets: str,
    command_template: str | None,
    workdir: str | None,
    psi_grid: list[float] | None,
    input_units: str | None,
    max_grid_targets: int | None,
    max_surface_targets: int | None,
) -> _ResolvedVdistSettings:
    if command_template is None and vdist.get("command_template") is not None:
        command_template = str(vdist.get("command_template"))
    if workdir is None and vdist.get("workdir") is not None:
        workdir = str(vdist.get("workdir"))
    if psi_grid is None:
        psi_grid = float_list(vdist.get("psi_grid"))
    if input_units is None:
        input_units = str(vdist.get("input_unit_system", "emses" if plasma else "si"))
    output_units = str(vdist.get("output_unit_system", "emses" if plasma else "si"))
    if max_grid_targets is None:
        max_grid_targets = optional_int(vdist.get("max_grid_targets"))
    if max_grid_targets is None:
        max_grid_targets = DEFAULT_MAX_VDIST_TARGETS
    if max_surface_targets is None:
        max_surface_targets = optional_int(vdist.get("max_surface_targets"))
    if max_surface_targets is None:
        max_surface_targets = DEFAULT_MAX_VDIST_TARGETS
    interpolation_neighbors = optional_int(vdist.get("interpolation_neighbors"))
    if interpolation_neighbors is None:
        interpolation_neighbors = 4
    target_mode = str(targets).lower()
    target_names(target_mode)
    return _ResolvedVdistSettings(
        command_template=command_template,
        workdir=workdir,
        psi_grid=psi_grid,
        input_units=input_units,
        output_units=output_units,
        max_grid_targets=max_grid_targets,
        max_surface_targets=max_surface_targets,
        grid_selection=str(vdist.get("grid_selection", "feature_stratified")),
        surface_selection=str(vdist.get("surface_selection", "feature_stratified")),
        interpolation_neighbors=interpolation_neighbors,
        velocity_range_config=velocity_range_config_from_mapping(vdist_velocity_range),
        target_mode=target_mode,
    )


def _resolve_beach_settings(
    *,
    beach_cases: dict[str, Any],
    representative_count: int | None,
    command_template: str | None,
    workdir: str | None,
) -> _ResolvedBeachSettings:
    if representative_count is None:
        representative_count = optional_int(beach_cases.get("representative_count"))
    assignment_neighbors = optional_int(beach_cases.get("assignment_neighbors"))
    if assignment_neighbors is None:
        assignment_neighbors = 3
    if command_template is None and beach_cases.get("command_template") is not None:
        command_template = str(beach_cases.get("command_template"))
    if workdir is None and beach_cases.get("workdir") is not None:
        workdir = str(beach_cases.get("workdir"))
    return _ResolvedBeachSettings(
        representative_count=representative_count,
        assignment_neighbors=assignment_neighbors,
        assignment_sigma=optional_float(beach_cases.get("assignment_sigma")),
        velocity_metric=str(beach_cases.get("velocity_distance_metric", "hellinger")),
        velocity_weight=optional_float(beach_cases.get("velocity_weight")),
        feature_weight=optional_float(beach_cases.get("feature_weight")),
        velocity_radial_bins=optional_int(beach_cases.get("velocity_radial_bins")),
        command_template=command_template,
        workdir=workdir,
    )


def _prepare_output_paths(output: Path) -> _PrepareOutputPaths:
    release_dir = output / "release_kernels"
    return _PrepareOutputPaths(
        output=output,
        release_dir=release_dir,
        generated_field=output / "field_snapshot.h5",
        generated_release=release_dir / "release_kernels.h5",
        grid_vdist=vdist_paths(output, "grid"),
        surface_vdist=vdist_paths(output, "surface"),
        vdist_runner=vdist_runner_paths(output),
    )


def _ensure_prepare_directories(paths: _PrepareOutputPaths) -> None:
    for directory in (
        paths.vdist_runner["workdir"],
        paths.grid_vdist["root"],
        paths.grid_vdist["workdir"],
        paths.surface_vdist["root"],
        paths.surface_vdist["workdir"],
        paths.release_dir,
    ):
        directory.mkdir(parents=True, exist_ok=True)


def _initial_prepare_manifest(
    *,
    config_file: Path,
    output_paths: _PrepareOutputPaths,
    execute: bool,
    run_vdist: bool,
    resolved: _ResolvedPrepareInputs,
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


def _prepare_manifest_inputs(resolved: _ResolvedPrepareInputs) -> dict[str, str | None]:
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
    output_paths: _PrepareOutputPaths,
    resolved: _ResolvedPrepareInputs,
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
        "release_kernel_workdir": str(_release_workdir_for_manifest(output_paths.release_dir, resolved.beach_workdir)),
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
    output_paths: _PrepareOutputPaths,
    resolved: _ResolvedPrepareInputs,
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


def _runlist_workdir_for_manifest(runlist_path: Path, workdir: str) -> Path:
    path = Path(workdir)
    if path.is_absolute():
        return path
    return runlist_path.parent / path


def _surface_vdist_currents_for_plan(output: Path, target_mode: str) -> Path | None:
    if target_mode in {"both", "surface"}:
        return vdist_paths(output, "surface")["currents"]
    return None


def _prepare_requested_vdist_luts(
    manifest: dict[str, Any],
    *,
    resolved: _ResolvedPrepareInputs,
    output_paths: _PrepareOutputPaths,
    field_for_tables: Path | None,
    charging_lut: Path | None,
    surface_charging_lut: Path | None,
    plasma: Path | None,
    execute: bool,
    run_vdist: bool,
    progress: Callable[[str], None] | None,
) -> tuple[Path | None, Path | None]:
    vdist_requests = _vdist_requests(resolved, output_paths, charging_lut, surface_charging_lut)
    runner_targets = tuple(target for target, needed, _, _ in vdist_requests if needed)
    if not runner_targets:
        return charging_lut, surface_charging_lut

    if field_for_tables is None:
        _record_pending_vdist_inputs(
            manifest,
            output_paths=output_paths,
            needs_grid_vdist="grid" in runner_targets,
            needs_surface_vdist="surface" in runner_targets,
            plasma=plasma,
        )
        return charging_lut, surface_charging_lut

    for target, needed, paths, input_key in vdist_requests:
        if not needed:
            continue
        lut_path = paths["lut"]
        _prepare_vdist_target(
            manifest,
            field_for_tables=field_for_tables,
            target=target,
            jobs_path=paths["jobs"],
            runlist_path=paths["runlist"],
            execution_path=paths["execution"],
            currents_path=paths["currents"],
            lut_path=lut_path,
            plasma=plasma,
            vdist_command_template=resolved.vdist_command_template,
            vdist_workdir=resolved.vdist_workdir,
            vdist_psi_grid=resolved.vdist_psi_grid,
            vdist_input_units=resolved.vdist_input_units,
            vdist_output_units=resolved.vdist_output_units,
            vdist_max_grid_targets=resolved.vdist_max_grid_targets,
            vdist_max_surface_targets=resolved.vdist_max_surface_targets,
            vdist_grid_selection=resolved.vdist_grid_selection,
            vdist_surface_selection=resolved.vdist_surface_selection,
            vdist_interpolation_neighbors=resolved.vdist_interpolation_neighbors,
            vdist_velocity_range_config=resolved.vdist_velocity_range_config,
            execute=execute,
            run_vdist=run_vdist,
            progress=progress,
        )
        if execute and run_vdist:
            if input_key == "charging_lut":
                charging_lut = lut_path
            else:
                surface_charging_lut = lut_path
            manifest["inputs"][input_key] = str(lut_path)
            manifest["outputs"][input_key] = str(lut_path)

    if execute:
        _record_and_write_vdist_runner(
            manifest,
            output_paths=output_paths,
            target_mode=resolved.vdist_target_mode,
            targets=runner_targets,
            progress=progress,
        )
    return charging_lut, surface_charging_lut


def _vdist_requests(
    resolved: _ResolvedPrepareInputs,
    output_paths: _PrepareOutputPaths,
    charging_lut: Path | None,
    surface_charging_lut: Path | None,
) -> tuple[tuple[str, bool, dict[str, Path], str], ...]:
    needs_grid_vdist = resolved.vdist_target_mode in {"grid", "both"} and charging_lut is None
    needs_surface_vdist = resolved.vdist_target_mode in {"surface", "both"} and surface_charging_lut is None
    return (
        ("grid", needs_grid_vdist, output_paths.grid_vdist, "charging_lut"),
        ("surface", needs_surface_vdist, output_paths.surface_vdist, "surface_charging_lut"),
    )


def _record_pending_vdist_inputs(
    manifest: dict[str, Any],
    *,
    output_paths: _PrepareOutputPaths,
    needs_grid_vdist: bool,
    needs_surface_vdist: bool,
    plasma: Path | None,
) -> None:
    pending_outputs: dict[str, Path] = {}
    if needs_grid_vdist:
        pending_outputs["charging_lut"] = output_paths.grid_vdist["lut"]
    if needs_surface_vdist:
        pending_outputs["surface_charging_lut"] = output_paths.surface_vdist["lut"]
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
    output_paths: _PrepareOutputPaths,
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
            "vdist_grid_runlist": output_paths.grid_vdist["runlist"],
            "vdist_surface_runlist": output_paths.surface_vdist["runlist"],
        },
        outputs={
            "vdist_runner": output_paths.vdist_runner["job"],
            "vdist_runner_script": output_paths.vdist_runner["script"],
            "vdist_runner_workdir": output_paths.vdist_runner["workdir"],
        },
        notes="Writes the aggregate vdist job entry point for scheduler submission.",
    )
    _write_vdist_runner(output_paths.output, targets=targets, progress=progress)
    last_step(manifest)["status"] = "done"


def _release_workdir_for_manifest(release_dir: Path, workdir: str | None) -> Path:
    if workdir is None or str(workdir).strip() == "":
        return release_dir / "work"
    path = Path(workdir)
    if path.is_absolute():
        return path
    return release_dir / path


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


def _prepare_beach_case_plan(
    manifest: dict[str, Any],
    *,
    field_for_tables: Path | None,
    output: Path,
    representative_count: int,
    currents_path: Path | None,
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
    paths = _beach_case_plan_paths(output, workdir)
    if field_for_tables is None:
        record_step(
            manifest,
            name="build_beach_case_plan",
            status="missing_input",
            inputs={
                "field_snapshot": field_for_tables,
                "representative_count": representative_count,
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
            representative_count=representative_count,
            currents_path=currents_path,
            velocity_distribution_path=velocity_distribution_path,
            velocity_metric=velocity_metric,
            velocity_weight=velocity_weight,
            feature_weight=feature_weight,
            velocity_radial_bins=velocity_radial_bins,
            neighbors=neighbors,
            sigma=sigma,
            command_template=command_template,
            release_config=release_config,
            progress=progress,
        )
        last_step(manifest)["status"] = "done"


def _beach_case_plan_paths(output: Path, workdir: str | None) -> _BeachCasePlanPaths:
    return _BeachCasePlanPaths(
        plan_path=output / "beach_case_plan.csv",
        assignment_path=output / "release_kernel_assignment.csv",
        workdir=_release_workdir_for_manifest(output, workdir),
    )


def _execute_beach_case_plan(
    paths: _BeachCasePlanPaths,
    *,
    field_for_tables: Path,
    representative_count: int,
    currents_path: Path | None,
    velocity_distribution_path: Path | None,
    velocity_metric: str,
    velocity_weight: float | None,
    feature_weight: float | None,
    velocity_radial_bins: int | None,
    neighbors: int,
    sigma: float | None,
    command_template: str | None,
    release_config: Path | None,
    progress: Callable[[str], None] | None,
) -> None:
    _progress(progress, f"building BEACH representative case plan {paths.plan_path}")
    build_beach_case_plan(
        field_path=str(field_for_tables),
        output_path=str(paths.plan_path),
        assignment_path=str(paths.assignment_path),
        representative_count=representative_count,
        currents_path=str(currents_path) if currents_path is not None and currents_path.exists() else None,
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
    _progress(progress, f"building BEACH case work directory {paths.workdir}")
    build_beach_case_work(
        plan_path=paths.plan_path,
        workdir=paths.workdir,
        command_template=command_template,
        release_config_path=release_config,
        assignment_path=paths.assignment_path,
    )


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
    vdist_command_template: str | None,
    vdist_workdir: str | None,
    vdist_psi_grid: list[float] | None,
    vdist_input_units: str,
    vdist_output_units: str,
    vdist_max_grid_targets: int | None,
    vdist_max_surface_targets: int | None,
    vdist_grid_selection: str,
    vdist_surface_selection: str,
    vdist_interpolation_neighbors: int,
    vdist_velocity_range_config: Any,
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
        vdist_workdir=vdist_workdir,
    )
    _record_and_build_vdist_jobs(
        manifest,
        target_paths,
        field_for_tables=field_for_tables,
        plasma=plasma,
        vdist_input_units=vdist_input_units,
        vdist_max_grid_targets=vdist_max_grid_targets,
        vdist_max_surface_targets=vdist_max_surface_targets,
        vdist_grid_selection=vdist_grid_selection,
        vdist_surface_selection=vdist_surface_selection,
        vdist_velocity_range_config=vdist_velocity_range_config,
        execute=execute,
        progress=progress,
    )
    _record_and_build_vdist_runlist(
        manifest,
        target_paths,
        plasma=plasma,
        vdist_command_template=vdist_command_template,
        vdist_psi_grid=vdist_psi_grid,
        vdist_input_units=vdist_input_units,
        vdist_output_units=vdist_output_units,
        execute=execute,
        progress=progress,
    )
    if execute and run_vdist:
        _run_collect_import_vdist(
            manifest,
            target_paths,
            field_for_tables=field_for_tables,
            plasma=plasma,
            vdist_command_template=vdist_command_template,
            vdist_output_units=vdist_output_units,
            vdist_interpolation_neighbors=vdist_interpolation_neighbors,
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


def _record_and_build_vdist_jobs(
    manifest: dict[str, Any],
    target_paths: _VdistTargetPaths,
    *,
    field_for_tables: Path,
    plasma: Path | None,
    vdist_input_units: str,
    vdist_max_grid_targets: int | None,
    vdist_max_surface_targets: int | None,
    vdist_grid_selection: str,
    vdist_surface_selection: str,
    vdist_velocity_range_config: Any,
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
            "input_units": vdist_input_units,
            "max_grid_targets": vdist_max_grid_targets if target == "grid" else None,
            "max_surface_targets": vdist_max_surface_targets if target == "surface" else None,
            "grid_selection": vdist_grid_selection if target == "grid" else None,
            "surface_selection": vdist_surface_selection if target == "surface" else None,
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
            velocity_range_config=vdist_velocity_range_config,
            input_unit_system=vdist_input_units,
            plasma_toml=None if plasma is None else str(plasma),
            max_grid_targets=vdist_max_grid_targets if target == "grid" else None,
            grid_selection=vdist_grid_selection,
            max_surface_targets=vdist_max_surface_targets if target == "surface" else None,
            surface_selection=vdist_surface_selection,
        )
        last_step(manifest)["status"] = "done"


def _record_and_build_vdist_runlist(
    manifest: dict[str, Any],
    target_paths: _VdistTargetPaths,
    *,
    plasma: Path | None,
    vdist_command_template: str | None,
    vdist_psi_grid: list[float] | None,
    vdist_input_units: str,
    vdist_output_units: str,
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
            "command_template": vdist_command_template,
            "psi_grid": vdist_psi_grid,
            "input_units": vdist_input_units,
            "output_units": vdist_output_units,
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
            command_template=None if vdist_command_template is None else str(vdist_command_template),
            psi_grid=vdist_psi_grid,
            input_unit_system=vdist_input_units,
            plasma_toml=None if plasma is None else str(plasma),
        )
        last_step(manifest)["status"] = "done"


def _run_collect_import_vdist(
    manifest: dict[str, Any],
    target_paths: _VdistTargetPaths,
    *,
    field_for_tables: Path,
    plasma: Path | None,
    vdist_command_template: str | None,
    vdist_output_units: str,
    vdist_interpolation_neighbors: int,
    progress: Callable[[str], None] | None,
) -> None:
    target = target_paths.target
    if vdist_command_template is None or str(vdist_command_template).strip() == "":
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
        input_unit_system=vdist_output_units,
        plasma_toml=None if plasma is None else str(plasma),
        field_path=str(field_for_tables),
        interpolation_neighbors=vdist_interpolation_neighbors,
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
