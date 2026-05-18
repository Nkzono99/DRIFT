from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from drift.io.beach_history import BeachChargeHistory


def inspect_beach(
    *,
    input_path: str,
    output_path: str | None = None,
    target_object_id: int | None = None,
    target_object_name: str | None = None,
) -> dict[str, object]:
    history = BeachChargeHistory.read(input_path)
    summary: dict[str, object] = {
        "input": str(Path(input_path)),
        "snapshots": int(history.time.size),
        "nodes": int(history.node_position.shape[0]),
        "elements": int(history.element_area.size),
        "time_start": _optional_float(history.time[0] if history.time.size else None),
        "time_end": _optional_float(history.time[-1] if history.time.size else None),
        "total_charge_first": _optional_float(np.sum(history.q_mesh[0])) if history.q_mesh.size else None,
        "total_charge_last": _optional_float(np.sum(history.q_mesh[-1])) if history.q_mesh.size else None,
        "element_area_sum": _optional_float(np.sum(history.element_area)),
        "object_id_count": int(np.unique(history.object_id).size),
        "object_ids": [int(value) for value in np.unique(history.object_id)[:32]],
    }
    if history.object_name is not None:
        summary["object_names"] = _decode_names(history.object_name)[:32]
    if history.selected_snapshot_ids is not None:
        summary["selected_snapshot_ids"] = [int(value) for value in np.asarray(history.selected_snapshot_ids)[:32]]
    if target_object_id is not None or target_object_name is not None:
        target_charge = history.target_charge(
            object_id=target_object_id,
            object_name=target_object_name,
        )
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


def _decode_names(values: object) -> list[str]:
    array = np.asarray(values).reshape(-1)
    return [
        value.decode("utf-8") if isinstance(value, bytes) else str(value)
        for value in array
    ]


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
