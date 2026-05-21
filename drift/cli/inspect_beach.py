from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import h5py
import numpy as np


def inspect_beach(
    *,
    input_path: str,
    output_path: str | None = None,
    target_object_id: int | None = None,
    target_object_name: str | None = None,
) -> dict[str, object]:
    path = Path(input_path)
    if path.is_dir():
        raise ValueError("BEACH charge history input must be beach_charge_history.h5")
    with h5py.File(path, "r") as handle:
        mesh = handle["mesh"]
        charge = handle["charge_history/q_mesh"]
        time = handle["time/t"]
        object_id = np.asarray(mesh["object_id"], dtype=np.int64)
        element_area = np.asarray(mesh["element_area"], dtype=np.float64)
        unique_object_ids = np.unique(object_id)
        summary: dict[str, object] = {
            "input": str(path),
            "snapshots": int(time.shape[0]),
            "nodes": int(mesh["node_position"].shape[0]),
            "elements": int(element_area.size),
            "time_start": _dataset_endpoint(time, first=True),
            "time_end": _dataset_endpoint(time, first=False),
            "total_charge_first": _charge_endpoint_sum(charge, first=True),
            "total_charge_last": _charge_endpoint_sum(charge, first=False),
            "element_area_sum": _optional_float(np.sum(element_area)),
            "object_id_count": int(unique_object_ids.size),
            "object_ids": [int(value) for value in unique_object_ids[:32]],
        }
        object_group = handle["object"] if "object" in handle else None
        if object_group is not None and "object_name" in object_group:
            summary["object_names"] = _decode_names(np.asarray(object_group["object_name"]))[:32]
        if "snapshots" in handle and "selected_snapshot_ids" in handle["snapshots"]:
            selected = np.asarray(handle["snapshots/selected_snapshot_ids"])
            summary["selected_snapshot_ids"] = [int(value) for value in selected[:32]]
        if target_object_id is not None or target_object_name is not None:
            target_mask = _target_mask(
                object_id=object_id,
                object_group=object_group,
                target_object_id=target_object_id,
                target_object_name=target_object_name,
            )
            target_charge = _target_charge_series(charge, target_mask)
            summary["target"] = {
                "object_id": target_object_id,
                "object_name": target_object_name,
                "charge_first": _optional_float(target_charge[0] if target_charge.size else None),
                "charge_last": _optional_float(target_charge[-1] if target_charge.size else None),
                "charge_min": _optional_float(np.min(target_charge) if target_charge.size else None),
                "charge_max": _optional_float(np.max(target_charge) if target_charge.size else None),
            }
    if output_path is not None:
        output = Path(output_path)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return summary


def _optional_float(value: object | None) -> float | None:
    if value is None:
        return None
    return float(value)


def _dataset_endpoint(dataset: h5py.Dataset, *, first: bool) -> float | None:
    if dataset.shape[0] == 0:
        return None
    index = 0 if first else dataset.shape[0] - 1
    return _optional_float(dataset[index])


def _charge_endpoint_sum(dataset: h5py.Dataset, *, first: bool) -> float | None:
    if dataset.shape[0] == 0 or dataset.shape[1] == 0:
        return None
    index = 0 if first else dataset.shape[0] - 1
    return _optional_float(np.sum(dataset[index, :]))


def _decode_names(values: object) -> list[str]:
    array = np.asarray(values).reshape(-1)
    return [
        value.decode("utf-8") if isinstance(value, bytes) else str(value)
        for value in array
    ]


def _target_mask(
    *,
    object_id: np.ndarray,
    object_group: h5py.Group | None,
    target_object_id: int | None,
    target_object_name: str | None,
) -> np.ndarray:
    if target_object_id is not None:
        return object_id == int(target_object_id)
    if target_object_name is None:
        raise ValueError("object_id or object_name is required")
    if object_group is None or "object_name" not in object_group:
        raise ValueError("object_name metadata is required to select target_object_name")
    names = np.asarray(_decode_names(np.asarray(object_group["object_name"])), dtype=object)
    if names.shape == object_id.shape:
        return names == target_object_name
    if names.ndim != 1:
        raise ValueError("object_name metadata must be one-dimensional or per element")
    object_ids = np.where(names == target_object_name)[0]
    if object_ids.size == 0:
        raise ValueError(f"target object name {target_object_name!r} was not found")
    if "object_id" in object_group:
        metadata_ids = np.asarray(object_group["object_id"], dtype=np.int64)
        if metadata_ids.shape != names.shape:
            raise ValueError("object_id metadata must match object_name metadata")
        object_ids = metadata_ids[object_ids]
    return np.isin(object_id, object_ids)


def _target_charge_series(dataset: h5py.Dataset, mask: np.ndarray) -> np.ndarray:
    indices = np.flatnonzero(np.asarray(mask, dtype=bool))
    if dataset.shape[0] == 0:
        return np.zeros(0, dtype=np.float64)
    if indices.size == 0:
        return np.zeros(dataset.shape[0], dtype=np.float64)
    out = np.zeros(dataset.shape[0], dtype=np.float64)
    rows_per_chunk = max(1, min(1024, (64 * 1024 * 1024) // max(8 * indices.size, 1)))
    for start in range(0, dataset.shape[0], rows_per_chunk):
        stop = min(dataset.shape[0], start + rows_per_chunk)
        if indices.size == dataset.shape[1]:
            values = dataset[start:stop, :]
        else:
            values = dataset[start:stop, indices]
        out[start:stop] = np.sum(values, axis=1)
    return out


def main(args: Any) -> int:
    summary = inspect_beach(
        input_path=args.input,
        output_path=args.output,
        target_object_id=args.target_object_id,
        target_object_name=args.target_object_name,
    )
    text = json.dumps(summary, indent=2, sort_keys=True)
    print(text)
    return 0


__all__ = ["inspect_beach", "main"]
