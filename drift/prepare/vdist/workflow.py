from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .target import prepare_vdist_target
from .target import record_and_write_vdist_runner
from .target import record_pending_vdist_inputs
from .target import use_generated_vdist_lut
from .target import vdist_requests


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
    species_mode: str
    velocity_range_config: Any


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
    requests = vdist_requests(settings, paths, charging_lut, surface_charging_lut)
    runner_targets = tuple(request.target for request in requests if request.needed)
    if not runner_targets:
        return charging_lut, surface_charging_lut

    if field_for_tables is None:
        record_pending_vdist_inputs(
            manifest,
            paths=paths,
            needs_grid_vdist="grid" in runner_targets,
            needs_surface_vdist="surface" in runner_targets,
            plasma=plasma,
        )
        return charging_lut, surface_charging_lut

    for request in requests:
        if not request.needed:
            continue
        lut_path = request.paths["lut"]
        prepare_vdist_target(
            manifest,
            field_for_tables=field_for_tables,
            request=request,
            plasma=plasma,
            settings=settings,
            execute=execute,
            run_vdist=run_vdist,
            progress=progress,
        )
        if execute and run_vdist:
            charging_lut, surface_charging_lut = use_generated_vdist_lut(
                manifest,
                request=request,
                lut_path=lut_path,
                charging_lut=charging_lut,
                surface_charging_lut=surface_charging_lut,
            )

    if execute:
        record_and_write_vdist_runner(
            manifest,
            paths=paths,
            target_mode=settings.target_mode,
            targets=runner_targets,
            progress=progress,
        )
    return charging_lut, surface_charging_lut


__all__ = [
    "VdistPreparePaths",
    "VdistPrepareSettings",
    "prepare_requested_vdist_luts",
]
