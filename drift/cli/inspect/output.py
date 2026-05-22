from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from drift.analysis import Drift
from drift.cli.inspect.utils import json_value, print_summary, write_summary_if_requested


def inspect_output(
    *,
    input_path: str,
    output_path: str | None = None,
    source_scales: list[float] | None = None,
) -> dict[str, object]:
    result = Drift(input_path)
    summary: dict[str, object] = {
        "input": str(Path(input_path)),
        "layout": "output_directory" if Path(input_path).is_dir() else "combined",
        "diagnostics": json_value(result.diagnostics()),
        "particle_count": _particle_count(result),
        "flux_totals": result.flux_totals(),
        "grid_accumulation_totals": result.grid_accumulation_totals(),
        "escape_boundaries": _records_to_dicts(result.escape_boundaries()),
    }
    if source_scales:
        summary["source_scaling"] = _records_to_dicts(result.source_scaling(source_scales))
    write_summary_if_requested(summary, output_path)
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
        rows.append({name: json_value(row[name]) for name in records.dtype.names})
    return rows


def main(args: Any) -> int:
    summary = inspect_output(
        input_path=args.input,
        output_path=args.output,
        source_scales=args.source_scale,
    )
    print_summary(summary)
    return 0


__all__ = ["inspect_output", "main"]
