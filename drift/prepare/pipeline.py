"""Prepare source declarations; legacy inference does not change runtime keys."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from drift.config import section


@dataclass(frozen=True)
class PipelineDeclaration:
    fields: str
    charging: str
    release: str
    level: int | None = None

    @classmethod
    def from_config(cls, config: dict) -> "PipelineDeclaration":
        fields, charging, source = (section(config, key) for key in ("fields", "charging", "source"))
        mode = charging.get("mode", "fixed")
        path = source.get("release_kernels")
        inferred = {
            "fields": "mpiemses" if fields.get("emses_output_directory") else (
                "file" if fields.get("field_snapshot") else "uniform"),
            "charging": "fixed" if mode in {"fixed", "explicit"} else (
                "file" if charging.get("charging_lut") else "vdist"),
            "release": "file" if path and Path(path).is_file() else "model",
        }
        declaration = section(config, "pipeline")
        unknown = declaration.keys() - {"level", "fields", "charging", "release"}
        if unknown:
            raise ValueError(f"[pipeline] unsupported key(s): {', '.join(sorted(unknown))}")
        allowed = {"fields": {"uniform", "mpiemses", "file"},
                   "charging": {"fixed", "oml_maxwell", "vdist", "file"},
                   "release": {"model", "beach", "file"}}
        for key, choices in allowed.items():
            value = declaration.get(key, inferred[key])
            if not isinstance(value, str) or value not in choices:
                raise ValueError(f"[pipeline] {key} must be one of {', '.join(sorted(choices))}; got {value!r}")
            inferred[key] = value
        level = declaration.get("level")
        if level is not None and (type(level) is not int or not 0 <= level <= 3):
            raise ValueError("[pipeline] level must be an integer from 0 to 3")
        if inferred["charging"] == "fixed" and mode in {"equilibrium", "relaxation"}:
            raise ValueError(f'[pipeline] charging = "fixed" conflicts with [charging] mode = "{mode}"')
        return cls(**inferred, level=level)
