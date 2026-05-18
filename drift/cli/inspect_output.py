from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from drift.analysis import Drift


def inspect_output(
    *,
    input_path: str,
    output_path: str | None = None,
    source_scales: list[float] | None = None,
) -> dict[str, object]:
    result = Drift(input_path)
    summary: dict[str, object] = {
        "input": str(Path(input_path)),
        "layout": "split" if Path(input_path).is_dir() else "combined",
        "diagnostics": _json_value(result.diagnostics()),
        "particle_count": _particle_count(result),
        "flux_totals": result.flux_totals(),
        "surface_totals": result.surface_totals(),
        "escape_boundaries": _records_to_dicts(result.escape_boundaries()),
        "source_to_sink_nonzero_count": int(result.source_to_sink(nonzero=True).shape[0]),
    }
    if source_scales:
        summary["source_scaling"] = _records_to_dicts(result.source_scaling(source_scales))
    if output_path is not None:
        output = Path(output_path)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return summary


def _particle_count(result: Drift) -> int:
    particles = result.particles()
    if "particle_id" not in particles:
        return 0
    return int(np.asarray(particles["particle_id"]).size)


def _records_to_dicts(records: np.ndarray) -> list[dict[str, object]]:
    if records.dtype.names is None:
        return []
    rows: list[dict[str, object]] = []
    for row in records:
        rows.append({name: _json_value(row[name]) for name in records.dtype.names})
    return rows


def _json_value(value: object) -> object:
    if isinstance(value, dict):
        return {str(key): _json_value(item) for key, item in value.items()}
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, np.generic):
        return _json_value(value.item())
    if isinstance(value, np.ndarray):
        return _json_value(value.tolist())
    if isinstance(value, list):
        return [_json_value(item) for item in value]
    if isinstance(value, tuple):
        return [_json_value(item) for item in value]
    return value


def main(args: Any) -> int:
    summary = inspect_output(
        input_path=args.input,
        output_path=args.output,
        source_scales=args.source_scale,
    )
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


__all__ = ["inspect_output", "main"]
