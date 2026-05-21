from __future__ import annotations

import json
from pathlib import Path
from typing import Any


def run_status(execute: bool) -> str:
    return "running" if execute else "pending"


def record_step(
    manifest: dict[str, Any],
    *,
    name: str,
    status: str,
    inputs: dict[str, object],
    outputs: dict[str, object],
    notes: str | None = None,
) -> None:
    step = {
        "name": name,
        "status": status,
        "inputs": {key: manifest_value(value) for key, value in inputs.items()},
        "outputs": {key: manifest_value(value) for key, value in outputs.items()},
    }
    if notes is not None:
        step["notes"] = notes
    manifest["steps"].append(step)


def last_step(manifest: dict[str, Any]) -> dict[str, Any]:
    return manifest["steps"][-1]


def manifest_value(value: object) -> object:
    if isinstance(value, Path):
        return str(value)
    return value


def write_manifest(path: Path, manifest: dict[str, Any]) -> None:
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")


__all__ = ["last_step", "manifest_value", "record_step", "run_status", "write_manifest"]
