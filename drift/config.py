from __future__ import annotations

import tomllib
from typing import Any

DRIFT_CONFIG_SECTIONS = frozenset(
    {
        "run",
        "time",
        "fields",
        "dust",
        "charging",
        "photoemission",
        "forces",
        "gravity",
        "polarization",
        "image_force",
        "ion_drag",
        "near_surface",
        "collision",
        "domain",
        "source",
        "pipeline",
        "oml",
        "jobs",
        "vdist",
        "vdist_velocity_range",
        "beach_cases",
        "output",
        "parallel",
    }
)


def load_toml(path: str) -> dict[str, Any]:
    with open(path, "rb") as handle:
        return tomllib.load(handle)


def section(config: dict[str, Any], name: str) -> dict[str, Any]:
    value = config.get(name, {})
    if not isinstance(value, dict):
        raise ValueError(f"[{name}] must be a table")
    return value


def require_known_sections(config: dict[str, Any], allowed: frozenset[str], *, path: str = "TOML") -> None:
    unknown = sorted(str(name) for name in config if name not in allowed)
    if unknown:
        raise ValueError(f"{path} contains unsupported section(s): {', '.join(unknown)}")


def validate_prepare_config(config: dict[str, Any]) -> None:
    """Validate prepare-only declarations without extending the runtime parser."""
    from drift.prepare.pipeline import PipelineDeclaration

    require_known_sections(config, DRIFT_CONFIG_SECTIONS)
    PipelineDeclaration.from_config(config)
    jobs = section(config, "jobs")
    for kind, values in jobs.items():
        if kind not in {"vdist", "beach"}:
            raise ValueError(f"[jobs] unsupported kind: {kind}")
        if not isinstance(values, dict) or values.keys() - {"launcher_template"}:
            raise ValueError(f"[jobs.{kind}] accepts only launcher_template")
        if "launcher_template" in values and not isinstance(values["launcher_template"], str):
            raise ValueError(f"[jobs.{kind}] launcher_template must be a string")


__all__ = ["DRIFT_CONFIG_SECTIONS", "load_toml", "require_known_sections", "section", "validate_prepare_config"]
