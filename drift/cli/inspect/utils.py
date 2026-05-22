from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np


def summary_json(summary: dict[str, object]) -> str:
    return json.dumps(summary, indent=2, sort_keys=True)


def write_summary_if_requested(summary: dict[str, object], output_path: str | Path | None) -> None:
    if output_path is None:
        return
    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(summary_json(summary) + "\n", encoding="utf-8")


def print_summary(summary: dict[str, object]) -> None:
    print(summary_json(summary))


def numeric_range(values: object) -> dict[str, float]:
    array = np.asarray(values, dtype=np.float64)
    return {"min": float(np.min(array)), "max": float(np.max(array))}


def json_value(value: object) -> object:
    if isinstance(value, dict):
        return {str(key): json_value(item) for key, item in value.items()}
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, np.generic):
        return json_value(value.item())
    if isinstance(value, np.ndarray):
        return json_value(value.tolist())
    if isinstance(value, list):
        return [json_value(item) for item in value]
    if isinstance(value, tuple):
        return [json_value(item) for item in value]
    return value


__all__ = ["json_value", "numeric_range", "print_summary", "summary_json", "write_summary_if_requested"]
