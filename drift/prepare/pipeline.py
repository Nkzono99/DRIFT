"""Prepare source declarations; legacy inference does not change runtime keys."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import math

from drift.config import section


@dataclass(frozen=True)
class PipelineDeclaration:
    fields: str
    charging: str
    release: str
    level: int | None = None
    release_config: str = "release_kernel.toml"
    uniform_grid_shape: tuple[int, int, int] | None = None

    @classmethod
    def from_config(cls, config: dict, *, base_dir: Path | None = None) -> "PipelineDeclaration":
        fields, charging, source = (section(config, key) for key in ("fields", "charging", "source"))
        mode = charging.get("mode", "fixed")
        if mode not in {"fixed", "equilibrium", "relaxation", "explicit", "current_balance", "stochastic"}:
            raise ValueError(f"[charging] unsupported mode: {mode!r}")
        threshold = charging.get("stochastic_max_mean_per_substep", 0.25)
        if "relaxation_time_s" in charging:
            tau = charging["relaxation_time_s"]
            if mode != "relaxation":
                raise ValueError("[charging] relaxation_time_s requires mode=relaxation")
            if isinstance(tau, bool) or not isinstance(tau, (int, float)) or not math.isfinite(tau) or tau <= 0:
                raise ValueError("[charging] relaxation_time_s must be finite and positive")
        if (isinstance(threshold, bool) or not isinstance(threshold, (int, float))
                or not math.isfinite(threshold) or threshold <= 0):
            raise ValueError("[charging] stochastic_max_mean_per_substep must be finite and positive")
        path = source.get("release_kernels")
        inferred = {
            "fields": "mpiemses" if fields.get("emses_output_directory") else (
                "file" if fields.get("field_snapshot") else "uniform"),
            "charging": "fixed" if mode in {"fixed", "explicit"} else (
                "file" if charging.get("charging_lut") else "vdist"),
            "release": "file" if path and ((base_dir or Path.cwd()) / path).is_file() else "model",
        }
        declaration = section(config, "pipeline")
        unknown = declaration.keys() - {"level", "fields", "charging", "release", "release_config", "uniform_grid_shape"}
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
        if inferred["charging"] == "fixed" and mode in {"equilibrium", "relaxation", "current_balance", "stochastic"}:
            raise ValueError(f'[pipeline] charging = "fixed" conflicts with [charging] mode = "{mode}"')
        release_config = declaration.get("release_config", "release_kernel.toml")
        if not isinstance(release_config, str) or not release_config.strip():
            raise ValueError("[pipeline] release_config must be a nonempty path string")
        shape = declaration.get("uniform_grid_shape")
        if shape is not None:
            if inferred["fields"] != "uniform":
                raise ValueError("[pipeline] uniform_grid_shape requires uniform fields")
            if not isinstance(shape, list) or len(shape) != 3 or any(type(n) is not int or n < 2 for n in shape):
                raise ValueError("[pipeline] uniform_grid_shape needs three integer cell counts >= 2")
        return cls(**inferred, level=level, release_config=release_config,
                   uniform_grid_shape=tuple(shape) if shape is not None else None)
