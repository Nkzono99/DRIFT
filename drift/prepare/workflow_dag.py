"""Steps derived from source declarations (no execution or filesystem mutation)."""
from __future__ import annotations

from dataclasses import dataclass

from .pipeline import PipelineDeclaration


def needs_surface_lut(release_config: dict) -> bool:
    return (release_config.get("launch", {}).get("charge_model") == "surface_equilibrium"
            or bool(release_config.get("source", {}).get("use_charging_lut_release_gate", False)))


@dataclass(frozen=True)
class Step:
    name: str
    category: str
    action: str
    dependencies: tuple[str, ...] = ()
    target: str = ""
    collection: bool = False


def derive_steps(pipeline: PipelineDeclaration, release_config: dict, config: dict | None = None) -> list[Step]:
    steps = []
    field = ()
    if pipeline.fields != "uniform":
        action = "import_fields" if pipeline.fields == "mpiemses" else "validate_field"
        steps.append(Step("fields", "fields", action))
        field = ("fields",)
    elif pipeline.uniform_grid_shape is not None or pipeline.release != "file" or pipeline.charging in {"oml_maxwell", "vdist"}:
        steps.append(Step("uniform_surface", "fields", "uniform_surface"))
        field = ("uniform_surface",)
    surface = needs_surface_lut(release_config) and pipeline.release != "file"
    if pipeline.charging == "vdist":
        from .vdist.autorange import enabled
        if enabled(config or {}):
            steps.append(Step("vdist_ranges", "charging", "vdist_range_jobs", field))
            field = (*field, "vdist_ranges")
        # vdist retains both products, also supplying surface currents to BEACH.
        for target in ("grid", "surface"):
            name = f"vdist_{target}"
            steps.append(Step(name, "charging", "vdist_jobs", field, target))
            steps.append(Step(f"charging_{target}", "charging", "collect_vdist", (name,), target, True))
    elif pipeline.charging in {"oml_maxwell", "file"}:
        steps.append(Step("charging", "charging", "oml" if pipeline.charging == "oml_maxwell" else "validate_charging",
                          field, "both" if surface else "grid", True))
    release_dependencies = field
    if surface:
        if pipeline.charging == "vdist":
            release_dependencies += ("charging_surface",)
        elif pipeline.charging != "fixed":
            release_dependencies += ("charging",)
    if pipeline.release == "beach":
        # Local field/geometry (and optional supplied velocity features) suffice
        # for representative selection, so vdist and BEACH can run in one wave.
        steps.append(Step("beach", "release", "beach_jobs", field))
        steps.append(Step("release", "release", "release_beach", tuple(dict.fromkeys((*release_dependencies, "beach"))), collection=True))
    else:
        steps.append(Step("release", "release", "validate_release" if pipeline.release == "file" else "release_model",
                          () if pipeline.release == "file" else release_dependencies, collection=True))
    return steps
