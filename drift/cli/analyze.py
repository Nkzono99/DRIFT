from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

import numpy as np

from drift.analysis import Drift
from drift.analysis.dataset import linear_cell_id


def main(args: Any) -> int:
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required for `drift analyze`") from exc

    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    summary_path = output / "summary.txt"
    input_path = Path(args.input)
    source_scales = _source_scales(getattr(args, "source_scale", None))
    with h5py.File(_product_path(input_path, "drift_diagnostics.h5"), "r") as handle:
        diagnostics = handle["diagnostics"]
        lines = ["DRIFT diagnostics summary"]
        for name in sorted(diagnostics.keys()):
            lines.append(f"{name} = {_format_diagnostic_value(diagnostics[name][()])}")
        _write_escape_boundaries(output / "escape_boundaries.csv", diagnostics)
    summary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    flux_path = _product_path(input_path, "dust_flux.h5", required=False)
    if flux_path is not None:
        with h5py.File(flux_path, "r") as handle:
            _write_flux_totals(output / "flux_totals.csv", handle)

    accumulation_path = _product_path(input_path, "accumulation_map.h5", required=False)
    if accumulation_path is not None:
        with h5py.File(accumulation_path, "r") as handle:
            group = handle["grid_accumulation"]
            _write_grid_table(
                output / "generated_grid.csv",
                group,
                [
                    "generated_count",
                    "generated_charge",
                    "generated_volume",
                ],
            )
            _write_grid_table(
                output / "impact_grid.csv",
                group,
                [
                    "impact_count",
                    "impact_charge",
                    "impact_volume",
                    "impact_speed_moment",
                ],
            )
    if source_scales:
        _write_scaling_rows(output / "source_scaling.csv", Drift(input_path).source_scaling(source_scales))
    print(f"wrote {summary_path}")
    return 0


def _product_path(path: Path, split_name: str, *, required: bool = True) -> Path | None:
    if path.is_dir():
        product = path / split_name
        if product.exists():
            return product
        if required:
            raise FileNotFoundError(f"split output product not found: {product}")
        return None
    if path.exists():
        return path
    if required:
        raise FileNotFoundError(f"input HDF5 product not found: {path}")
    return None


def _write_escape_boundaries(path: Path, diagnostics: object) -> None:
    if not all(name in diagnostics for name in ["escape_boundary_name", "escape_boundary_count", "escape_boundary_charge"]):
        return
    names = _decode_string_array(diagnostics["escape_boundary_name"][()])
    counts = np.asarray(diagnostics["escape_boundary_count"], dtype=np.float64)
    charges = np.asarray(diagnostics["escape_boundary_charge"], dtype=np.float64)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["boundary", "count", "charge"])
        for name, count, charge in zip(names, counts, charges):
            writer.writerow([name, f"{float(count):.16e}", f"{float(charge):.16e}"])


def _write_flux_totals(path: Path, handle: object) -> None:
    rows: list[tuple[str, float]] = []
    for group_name in ["dust_density", "dust_flux", "dust_charge_flux", "dust_volume_flux"]:
        if group_name not in handle:
            continue
        group = handle[group_name]
        for dataset_name in sorted(group.keys()):
            rows.append((f"{group_name}/{dataset_name}", float(np.sum(np.asarray(group[dataset_name])))))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["quantity", "total"])
        for quantity, total in rows:
            writer.writerow([quantity, f"{total:.16e}"])


def _write_grid_table(
    path: Path,
    group: object,
    names: list[str],
) -> None:
    available = [name for name in names if name in group]
    if not available:
        return
    shape = group[available[0]].shape
    if len(shape) != 4:
        return
    same_shape = [name for name in available if group[name].shape == shape]
    nx, ny, nz, nsize = shape
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["cell_id", "i", "j", "k", "size_bin", *same_shape])
        for i in range(nx):
            for j in range(ny):
                for k in range(nz):
                    cell_id = linear_cell_id(i, j, k, nx, ny)
                    for size in range(nsize):
                        writer.writerow(
                            [
                                cell_id,
                                i,
                                j,
                                k,
                                size,
                                *[f"{float(group[name][i, j, k, size]):.16e}" for name in same_shape],
                            ]
                        )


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
