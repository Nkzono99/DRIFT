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


__all__ = ["DRIFT_CONFIG_SECTIONS", "load_toml", "require_known_sections", "section"]
