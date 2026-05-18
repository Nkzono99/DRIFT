from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

import numpy as np


ScalingRow = tuple[float, str, float, str]

LINEAR_DIAGNOSTIC_NAMES = [
    "total_emission_rate",
    "total_impact_rate",
    "total_escape_rate",
    "active_rate",
    "particle_conservation_error",
]

INVARIANT_DIAGNOSTIC_NAMES = [
    "mean_flight_time",
    "mean_flight_distance",
    "mean_charge",
    "mean_velocity",
]

LINEAR_SURFACE_NAMES = [
    "generated_count",
    "generated_flux",
    "generated_charge",
    "generated_charge_flux",
    "generated_volume",
    "generated_volume_flux",
    "impact_count",
    "impact_flux",
    "impact_charge",
    "impact_charge_flux",
    "impact_volume",
    "impact_volume_flux",
    "sticking_count",
    "sticking_flux",
    "sticking_charge",
    "sticking_charge_flux",
    "sticking_volume",
    "sticking_volume_flux",
    "source_to_sink_matrix",
]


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
        scaling_rows = _scaled_diagnostic_rows(diagnostics, source_scales)
    summary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    flux_path = _product_path(input_path, "dust_flux.h5", required=False)
    if flux_path is not None:
        with h5py.File(flux_path, "r") as handle:
            _write_flux_totals(output / "flux_totals.csv", handle)
            scaling_rows.extend(_scaled_flux_rows(handle, source_scales))

    accumulation_path = _product_path(input_path, "accumulation_map.h5", required=False)
    if accumulation_path is not None:
        with h5py.File(accumulation_path, "r") as handle:
            group = handle["surface_accumulation"]
            _write_surface_table(
                output / "generated_surface.csv",
                group,
                [
                    "generated_count",
                    "generated_flux",
                    "generated_charge",
                    "generated_charge_flux",
                    "generated_volume",
                    "generated_volume_flux",
                ],
            )
            _write_surface_table(
                output / "impact_surface.csv",
                group,
                [
                    "impact_count",
                    "impact_flux",
                    "impact_charge",
                    "impact_charge_flux",
                    "impact_volume",
                    "impact_volume_flux",
                    "sticking_count",
                    "sticking_flux",
                    "sticking_charge",
                    "sticking_charge_flux",
                    "sticking_volume",
                    "sticking_volume_flux",
                    "mean_impact_velocity",
                    "mean_impact_charge",
                ],
            )
            _write_source_to_sink(output / "source_to_sink.csv", group)
            scaling_rows.extend(_scaled_surface_rows(group, source_scales))
    if source_scales:
        _write_scaling_rows(output / "source_scaling.csv", scaling_rows)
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


def _write_surface_table(path: Path, group: object, names: list[str]) -> None:
    available = [name for name in names if name in group]
    if not available:
        return
    shape = group[available[0]].shape
    if len(shape) != 2:
        return
    same_shape = [name for name in available if group[name].shape == shape]
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["face_id", "size_bin", *same_shape])
        for face in range(shape[0]):
            for size in range(shape[1]):
                writer.writerow(
                    [
                        face,
                        size,
                        *[f"{float(group[name][face, size]):.16e}" for name in same_shape],
                    ]
                )


def _write_source_to_sink(path: Path, group: object) -> None:
    if "source_to_sink_matrix" not in group:
        return
    matrix = np.asarray(group["source_to_sink_matrix"], dtype=np.float64)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["source_face", "sink_face", "count"])
        for source in range(matrix.shape[0]):
            for sink in range(matrix.shape[1]):
                value = float(matrix[source, sink])
                if value != 0.0:
                    writer.writerow([source, sink, f"{value:.16e}"])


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


def _scaled_diagnostic_rows(diagnostics: object, scales: list[float]) -> list[ScalingRow]:
    rows: list[ScalingRow] = []
    if not scales:
        return rows
    linear_values = {
        name: float(np.asarray(diagnostics[name][()]))
        for name in LINEAR_DIAGNOSTIC_NAMES
        if name in diagnostics
    }
    invariant_values = {
        name: float(np.asarray(diagnostics[name][()]))
        for name in INVARIANT_DIAGNOSTIC_NAMES
        if name in diagnostics
    }
    boundary_names: list[str] = []
    boundary_counts = np.asarray([], dtype=np.float64)
    boundary_charges = np.asarray([], dtype=np.float64)
    if all(
        name in diagnostics
        for name in ["escape_boundary_name", "escape_boundary_count", "escape_boundary_charge"]
    ):
        boundary_names = _decode_string_array(diagnostics["escape_boundary_name"][()])
        boundary_counts = np.asarray(diagnostics["escape_boundary_count"][()], dtype=np.float64).reshape(-1)
        boundary_charges = np.asarray(diagnostics["escape_boundary_charge"][()], dtype=np.float64).reshape(-1)
    for scale in scales:
        for name, value in linear_values.items():
            rows.append((scale, f"diagnostics/{name}", value * scale, "linear"))
        for name, value in invariant_values.items():
            rows.append((scale, f"diagnostics/{name}", value, "invariant"))
        for name, count, charge in zip(boundary_names, boundary_counts, boundary_charges):
            rows.append(
                (scale, f"diagnostics/escape_boundary_count/{name}", float(count) * scale, "linear")
            )
            rows.append(
                (scale, f"diagnostics/escape_boundary_charge/{name}", float(charge) * scale, "linear")
            )
    return rows


def _scaled_flux_rows(handle: object, scales: list[float]) -> list[ScalingRow]:
    rows: list[ScalingRow] = []
    if not scales:
        return rows
    totals: list[tuple[str, float]] = []
    for group_name in ["dust_density", "dust_flux", "dust_charge_flux", "dust_volume_flux"]:
        if group_name not in handle:
            continue
        group = handle[group_name]
        for dataset_name in sorted(group.keys()):
            total = float(np.sum(np.asarray(group[dataset_name], dtype=np.float64)))
            totals.append((f"{group_name}/{dataset_name}", total))
    for scale in scales:
        for quantity, total in totals:
            rows.append((scale, f"flux/{quantity}", total * scale, "linear"))
    return rows


def _scaled_surface_rows(group: object, scales: list[float]) -> list[ScalingRow]:
    rows: list[ScalingRow] = []
    if not scales:
        return rows
    totals: list[tuple[str, float]] = []
    for name in LINEAR_SURFACE_NAMES:
        if name not in group:
            continue
        total = float(np.sum(np.asarray(group[name], dtype=np.float64)))
        totals.append((f"surface_accumulation/{name}", total))
    for scale in scales:
        for quantity, total in totals:
            rows.append((scale, quantity, total * scale, "linear"))
    return rows


def _write_scaling_rows(path: Path, rows: list[ScalingRow]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["scale", "quantity", "value", "scaling"])
        for scale, quantity, value, scaling in rows:
            writer.writerow([f"{scale:.16e}", quantity, f"{value:.16e}", scaling])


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
