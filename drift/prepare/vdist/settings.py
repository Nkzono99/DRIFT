from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from drift.prepare.config_values import float_list
from drift.prepare.config_values import optional_int
from drift.prepare.defaults import DEFAULT_MAX_VDIST_TARGETS
from drift.prepare.paths import target_names
from .velocity_range import velocity_range_config_from_mapping


@dataclass(frozen=True)
class ResolvedVdistSettings:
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
    species_mode: str
    velocity_range_config: Any
    target_mode: str


def resolve_vdist_settings(
    *,
    vdist: dict[str, Any],
    vdist_velocity_range: dict[str, Any],
    plasma: Path | None,
    targets: str,
    command_template: str | None,
    workdir: str | None,
    psi_grid: list[float] | None,
    input_units: str | None,
    species_mode: str | None,
    max_grid_targets: int | None,
    max_surface_targets: int | None,
) -> ResolvedVdistSettings:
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
    if species_mode is None and vdist.get("species_mode") is not None:
        species_mode = str(vdist.get("species_mode"))
    if species_mode is None:
        species_mode = "auto"
    species_mode = str(species_mode).lower()
    if species_mode not in {"auto", "per_species", "combined"}:
        raise ValueError("[vdist] species_mode must be auto, per_species, or combined")
    target_mode = str(targets).lower()
    target_names(target_mode)
    return ResolvedVdistSettings(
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
        species_mode=species_mode,
        velocity_range_config=velocity_range_config_from_mapping(vdist_velocity_range),
        target_mode=target_mode,
    )


__all__ = ["ResolvedVdistSettings", "resolve_vdist_settings"]
