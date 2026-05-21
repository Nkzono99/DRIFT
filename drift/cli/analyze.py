from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

import numpy as np

from drift.analysis import Drift


def main(args: Any) -> int:
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    summary_path = output / "summary.txt"
    input_path = Path(args.input)
    source_scales = _source_scales(getattr(args, "source_scale", None))
    result = Drift(input_path)
    diagnostics = result.diagnostics()
    lines = ["DRIFT diagnostics summary"]
    for name in sorted(diagnostics.keys()):
        lines.append(f"{name} = {_format_diagnostic_value(diagnostics[name])}")
    _write_record_rows(output / "escape_boundaries.csv", result.escape_boundaries())
    summary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    _write_flux_totals(output / "flux_totals.csv", result.flux_totals())
    _write_record_rows(output / "generated_grid.csv", result.generated_grid(nonzero=True))
    _write_record_rows(output / "impact_grid.csv", result.impact_grid(nonzero=True))
    if source_scales:
        _write_scaling_rows(output / "source_scaling.csv", result.source_scaling(source_scales))
    print(f"wrote {summary_path}")
    return 0


def _write_flux_totals(path: Path, totals: dict[str, float]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["quantity", "total"])
        for quantity in sorted(totals):
            writer.writerow([quantity, f"{totals[quantity]:.16e}"])


def _write_record_rows(path: Path, rows: np.ndarray) -> None:
    names = list(rows.dtype.names or [])
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(names)
        for row in rows:
            writer.writerow([_format_csv_value(row[name]) for name in names])


def _source_scales(value: object) -> list[float]:
    if value is None:
        return []
    if isinstance(value, (int, float)):
        values = [value]
    elif isinstance(value, str):
        values = [item for item in value.split(",") if item.strip()]
    else:
        values = list(value)
    return [float(item) for item in values]


def _write_scaling_rows(path: Path, rows: np.ndarray) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["scale", "quantity", "value", "scaling"])
        for row in rows:
            writer.writerow(
                [
                    f"{float(row['scale']):.16e}",
                    str(row["quantity"]),
                    f"{float(row['value']):.16e}",
                    str(row["scaling"]),
                ]
            )


def _format_csv_value(value: object) -> str:
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, np.generic):
        return _format_csv_value(value.item())
    if isinstance(value, float):
        return f"{value:.16e}"
    return str(value)


def _decode_string_array(value: object) -> list[str]:
    array = np.asarray(value).reshape(-1)
    return [
        item.decode("utf-8") if isinstance(item, bytes) else str(item)
        for item in array
    ]


def _format_diagnostic_value(value: object) -> str:
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, str):
        return value
    array = np.asarray(value)
    if array.ndim > 0:
        if array.dtype.kind in {"S", "O", "U"}:
            return "[" + ", ".join(_decode_string_array(array)) + "]"
        return np.array2string(array, precision=6, separator=", ")
    return f"{float(value):.16e}"


__all__ = ["main"]
