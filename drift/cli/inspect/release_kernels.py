from __future__ import annotations

from pathlib import Path
from typing import Any

import h5py
import numpy as np

from drift.cli.inspect.utils import print_summary, write_summary_if_requested


def inspect_release_kernels(
    *,
    input_path: str,
    output_path: str | None = None,
    field_path: str | None = None,
) -> dict[str, object]:
    path = Path(input_path)
    with h5py.File(path, "r") as handle:
        release = handle["release"]
        representatives = handle["representatives"]
        assignment = handle["assignment"]
        face_id = release["face_id"]
        diagnostics = release["diagnostics"] if "diagnostics" in release else None
        diagnostic_names = [] if diagnostics is None else sorted(diagnostics.keys())
        source_strength_density, source_strength = _source_strength_sums(
            release["J_emit"],
            release["source_weight"],
            release["source_area"],
        )
        summary: dict[str, object] = {
            "input": str(path),
            "field": None if field_path is None else str(Path(field_path)),
            "face_count": int(face_id.shape[0]),
            "size_bin_count": int(release["size_bin"].shape[0]),
            "face_id_min": _dataset_int_endpoint(face_id, minimum=True),
            "face_id_max": _dataset_int_endpoint(face_id, minimum=False),
            "radius": _dataset_range(release["radius"]),
            "radius_sampling": _decode_attr(release.attrs.get("radius_sampling"), "bin_center"),
            "has_radius_edges": "radius_edges" in release,
            "radius_edges": None if "radius_edges" not in release else _dataset_range(release["radius_edges"]),
            "J_emit": _dataset_range(release["J_emit"]),
            "source_weight": _dataset_range(release["source_weight"]),
            "source_area": _dataset_range(release["source_area"]),
            "launch_height": _dataset_range(release["launch_height"]),
            "total_source_strength_density": source_strength_density,
            "total_source_strength": source_strength,
            "representative_count": int(representatives["representative_id"].shape[0]),
            "assignment_count": int(assignment["face_id"].shape[0]),
            "representative_velocity": _dataset_range(representatives["velocity/value"]),
            "representative_charge": _dataset_range(representatives["charge/value"]),
            "assignment_weight": _dataset_range(assignment["weight"]),
            "assignment_distance": _dataset_range(assignment["distance"]),
            "diagnostic_names": diagnostic_names,
            "diagnostics": {
                name: _dataset_summary(diagnostics[name])
                for name in diagnostic_names
            },
        }
        if "launch_models" in handle and "launch_model_id" in release:
            summary.update(_launch_model_summary(handle["launch_models"], release["launch_model_id"]))
    write_summary_if_requested(summary, output_path)
    return summary


def _decode_attr(value: object, default: str) -> str:
    if value is None:
        return default
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


def _dataset_int_endpoint(dataset: h5py.Dataset, *, minimum: bool) -> int | None:
    values = _dataset_range(dataset)
    key = "min" if minimum else "max"
    value = values[key]
    return None if value is None else int(value)


def _dataset_range(dataset: h5py.Dataset) -> dict[str, float | None]:
    if dataset.size == 0:
        return {"min": None, "max": None}
    minimum: float | None = None
    maximum: float | None = None
    for chunk in _dataset_chunks(dataset):
        numeric = np.asarray(chunk, dtype=np.float64)
        if numeric.size == 0:
            continue
        chunk_min = float(np.min(numeric))
        chunk_max = float(np.max(numeric))
        minimum = chunk_min if minimum is None else min(minimum, chunk_min)
        maximum = chunk_max if maximum is None else max(maximum, chunk_max)
    return {"min": minimum, "max": maximum}


def _dataset_summary(dataset: h5py.Dataset) -> dict[str, object]:
    out: dict[str, object] = {"shape": [int(value) for value in dataset.shape]}
    if np.issubdtype(dataset.dtype, np.number) and dataset.size:
        out.update(_dataset_range(dataset))
    return out


def _launch_model_summary(group: h5py.Group, launch_model_id: h5py.Dataset) -> dict[str, object]:
    names = _decode_string_array(group["name"])
    speed_codes = np.asarray(group["speed/distribution_code"], dtype=np.int64)
    angle_codes = np.asarray(group["angle/distribution_code"], dtype=np.int64)
    return {
        "launch_model_count": int(group["model_id"].shape[0]),
        "launch_model_selector": _decode_attr(group.attrs.get("selector_kind"), "none"),
        "launch_model_id": _dataset_range(launch_model_id),
        "launch_models": {
            "name": names,
            "speed_distribution": [_speed_distribution_name(code) for code in speed_codes],
            "angle_distribution": [_angle_distribution_name(code) for code in angle_codes],
        },
    }


def _decode_string_array(dataset: h5py.Dataset) -> list[str]:
    values = np.asarray(dataset)
    return [value.decode("utf-8") if isinstance(value, bytes) else str(value) for value in values]


def _speed_distribution_name(code: object) -> str:
    names = {
        0: "constant",
        1: "lognormal",
        2: "energy_exponential",
        3: "maxwell_speed",
        4: "maxwell_flux",
        5: "histogram",
    }
    return names.get(int(code), f"unknown:{int(code)}")


def _angle_distribution_name(code: object) -> str:
    names = {
        0: "surface_normal",
        1: "cone",
        2: "cosine_power",
        3: "histogram",
    }
    return names.get(int(code), f"unknown:{int(code)}")


def _source_strength_sums(
    j_emit: h5py.Dataset,
    source_weight: h5py.Dataset,
    source_area: h5py.Dataset,
) -> tuple[float, float]:
    density_total = 0.0
    rate_total = 0.0
    nface = int(j_emit.shape[0])
    nsize = int(j_emit.shape[1]) if len(j_emit.shape) > 1 else 1
    rows_per_chunk = max(1, min(4096, (64 * 1024 * 1024) // max(16 * nsize + 8, 1)))
    for start in range(0, nface, rows_per_chunk):
        stop = min(nface, start + rows_per_chunk)
        density = np.asarray(j_emit[start:stop, :], dtype=np.float64) * np.asarray(
            source_weight[start:stop, :],
            dtype=np.float64,
        )
        density_total += float(np.sum(density))
        area = np.asarray(source_area[start:stop], dtype=np.float64)
        rate_total += float(np.sum(density * area[:, None]))
    return density_total, rate_total


def _dataset_chunks(dataset: h5py.Dataset):
    if dataset.ndim == 0:
        yield dataset[()]
        return
    first_axis = int(dataset.shape[0])
    trailing = max(1, int(np.prod(dataset.shape[1:])))
    rows_per_chunk = max(1, min(first_axis, (64 * 1024 * 1024) // max(8 * trailing, 1)))
    for start in range(0, first_axis, rows_per_chunk):
        stop = min(first_axis, start + rows_per_chunk)
        yield dataset[start:stop, ...]


def main(args: Any) -> int:
    summary = inspect_release_kernels(input_path=args.input, output_path=args.output, field_path=args.field)
    print_summary(summary)
    return 0


__all__ = ["inspect_release_kernels", "main"]
