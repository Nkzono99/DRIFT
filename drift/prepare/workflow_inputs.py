from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from drift.config import section as _section
from drift.prepare.beach_workflow import BeachCasePlanSettings
from drift.prepare.config_values import existing_or_none
from drift.prepare.config_values import existing_output_path
from drift.prepare.config_values import existing_workspace_path
from drift.prepare.config_values import float_list
from drift.prepare.config_values import optional_float
from drift.prepare.config_values import optional_int
from drift.prepare.config_values import resolve_optional_path
from drift.prepare.defaults import DEFAULT_MAX_VDIST_TARGETS
from drift.prepare.paths import target_names, vdist_paths, vdist_runner_paths
from drift.prepare.vdist.workflow import VdistPreparePaths
from drift.prepare.vdist.workflow import VdistPrepareSettings
from drift.prepare.vdist.velocity_range import velocity_range_config_from_mapping
from drift.workspace import PLASMA_TOML, RELEASE_CONFIG_FILE


@dataclass(frozen=True)
class PrepareOutputPaths:
    output: Path
    release_dir: Path
    generated_field: Path
    generated_release: Path
    grid_vdist: dict[str, Path]
    surface_vdist: dict[str, Path]
    vdist_runner: dict[str, Path]


@dataclass(frozen=True)
class ResolvedPrepareInputs:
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


def resolve_prepare_inputs(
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
) -> ResolvedPrepareInputs:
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
    return ResolvedPrepareInputs(
        emses_dir=emses_dir,
        plasma=plasma,
        field=_resolve_product_input_path(
            explicit=field_path,
            section_value=fields.get("field_snapshot"),
            fallback_output=output,
            fallback_relative="field_snapshot.h5",
            base_dir=base_dir,
        ),
        charging_lut=_resolve_product_input_path(
            explicit=charging_lut_path,
            section_value=charging.get("charging_lut"),
            fallback_output=output,
            fallback_relative="vdist/grid/charging_lut.h5",
            base_dir=base_dir,
        ),
        surface_charging_lut=_resolve_product_input_path(
            explicit=surface_charging_lut_path,
            section_value=charging.get("surface_charging_lut"),
            fallback_output=output,
            fallback_relative="vdist/surface/surface_charging_lut.h5",
            base_dir=base_dir,
        ),
        release_kernel=_resolve_product_input_path(
            explicit=release_kernel_path,
            section_value=source.get("release_kernels"),
            fallback_output=output,
            fallback_relative="release_kernels/release_kernels.h5",
            base_dir=base_dir,
        ),
        beach_history=resolve_optional_path(beach_path, base_dir),
        release_config=(
            resolve_optional_path(release_config_path, base_dir)
            or existing_workspace_path(workspace_dir, RELEASE_CONFIG_FILE)
        ),
        surface_velocity_distribution=resolve_optional_path(beach_cases.get("velocity_distribution"), base_dir),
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


def prepare_output_paths(output: Path) -> PrepareOutputPaths:
    release_dir = output / "release_kernels"
    return PrepareOutputPaths(
        output=output,
        release_dir=release_dir,
        generated_field=output / "field_snapshot.h5",
        generated_release=release_dir / "release_kernels.h5",
        grid_vdist=vdist_paths(output, "grid"),
        surface_vdist=vdist_paths(output, "surface"),
        vdist_runner=vdist_runner_paths(output),
    )


def ensure_prepare_directories(paths: PrepareOutputPaths) -> None:
    for directory in (
        paths.vdist_runner["workdir"],
        paths.grid_vdist["root"],
        paths.grid_vdist["workdir"],
        paths.surface_vdist["root"],
        paths.surface_vdist["workdir"],
        paths.release_dir,
    ):
        directory.mkdir(parents=True, exist_ok=True)


def surface_vdist_currents_for_plan(output: Path, target_mode: str) -> Path | None:
    if target_mode in {"both", "surface"}:
        return vdist_paths(output, "surface")["currents"]
    return None


def vdist_prepare_settings(resolved: ResolvedPrepareInputs) -> VdistPrepareSettings:
    return VdistPrepareSettings(
        target_mode=resolved.vdist_target_mode,
        command_template=resolved.vdist_command_template,
        workdir=resolved.vdist_workdir,
        psi_grid=resolved.vdist_psi_grid,
        input_units=resolved.vdist_input_units,
        output_units=resolved.vdist_output_units,
        max_grid_targets=resolved.vdist_max_grid_targets,
        max_surface_targets=resolved.vdist_max_surface_targets,
        grid_selection=resolved.vdist_grid_selection,
        surface_selection=resolved.vdist_surface_selection,
        interpolation_neighbors=resolved.vdist_interpolation_neighbors,
        velocity_range_config=resolved.vdist_velocity_range_config,
    )


def vdist_prepare_paths(output_paths: PrepareOutputPaths) -> VdistPreparePaths:
    return VdistPreparePaths(
        output=output_paths.output,
        grid=output_paths.grid_vdist,
        surface=output_paths.surface_vdist,
        runner=output_paths.vdist_runner,
    )


def beach_case_plan_settings(resolved: ResolvedPrepareInputs) -> BeachCasePlanSettings:
    if resolved.beach_representative_count is None:
        raise ValueError("beach representative count is required")
    return BeachCasePlanSettings(
        representative_count=int(resolved.beach_representative_count),
        velocity_metric=resolved.beach_velocity_metric,
        assignment_neighbors=int(resolved.beach_assignment_neighbors),
        assignment_sigma=resolved.beach_assignment_sigma,
        velocity_weight=resolved.beach_velocity_weight,
        feature_weight=resolved.beach_feature_weight,
        velocity_radial_bins=resolved.beach_velocity_radial_bins,
        command_template=resolved.beach_command_template,
        workdir=resolved.beach_workdir,
    )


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


__all__ = [
    "PrepareOutputPaths",
    "ResolvedPrepareInputs",
    "beach_case_plan_settings",
    "ensure_prepare_directories",
    "prepare_output_paths",
    "resolve_prepare_inputs",
    "surface_vdist_currents_for_plan",
    "vdist_prepare_paths",
    "vdist_prepare_settings",
]
