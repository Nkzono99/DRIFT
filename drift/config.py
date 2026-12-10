from __future__ import annotations

import json
import re
import tomllib
from pathlib import Path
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
        "sweep",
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
        if kind not in {"vdist", "beach", "sim"}:
            raise ValueError(f"[jobs] unsupported kind: {kind}")
        allowed = {"launcher_template"}
        if kind in {"vdist", "sim"}:
            allowed.add("run_prefix")
        if kind == "sim":
            allowed.add("executable")
        if not isinstance(values, dict) or values.keys() - allowed:
            raise ValueError(f"[jobs.{kind}] accepts only {', '.join(sorted(allowed))}")
        for key in allowed & values.keys():
            if not isinstance(values[key], str):
                raise ValueError(f"[jobs.{kind}] {key} must be a string")
        if kind == "sim" and not values.get("executable", "drift-sim").strip():
            raise ValueError("[jobs.sim] executable must be nonempty")
    if "sweep" in config:
        from drift.prepare.sweep_config import sweep_settings
        sweep_settings(config)
    from drift.prepare.vdist.batch_workflow import backend
    selected_backend = backend(config)
    from drift.prepare.vdist.autorange import enabled, range_settings
    if enabled(config):
        if selected_backend != "batch":
            raise ValueError('mode="autorange" requires [vdist] backend="batch"')
        range_settings(config["vdist_velocity_range"])
    fields = section(config, "fields")
    if "emses_timestep" in fields and type(fields["emses_timestep"]) is not int:
        raise ValueError("[fields] emses_timestep must be an integer timestep index")


def write_toml(path: str | Path, config: dict[str, Any]) -> None:
    """Serialize TOML tables, quoted dotted parameter names, and array tables.

    Every value stays on its key's line: drift-sim reads drift.toml one ``key = value``
    line at a time, so arrays and inline tables are never split across lines.
    """
    lines = []

    def quote(key):
        return key if re.fullmatch(r"[A-Za-z0-9_-]+", key) else json.dumps(key)

    def scalar(value):
        if isinstance(value, list):
            return "[" + ", ".join(scalar(item) for item in value) + "]"
        if isinstance(value, dict):
            return "{ " + ", ".join(quote(k) + " = " + scalar(v) for k, v in value.items()) + " }"
        return json.dumps(value, ensure_ascii=False, allow_nan=False)

    def table(values, parts):
        for key, value in values.items():
            if not isinstance(value, dict):
                lines.append(quote(key) + " = " + scalar(value))
        for key, value in values.items():
            if isinstance(value, dict):
                child = [*parts, key]
                lines.extend(["", "[" + ".".join(quote(part) for part in child) + "]"])
                table(value, child)

    table(config, [])
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


__all__ = [
    "DRIFT_CONFIG_SECTIONS",
    "load_toml",
    "require_known_sections",
    "section",
    "validate_prepare_config",
    "write_toml",
]
