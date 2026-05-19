from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from drift.io.release_kernel import ReleaseKernels
from drift.io.field_snapshot import FieldSnapshot


def inspect_release_kernels(
    *,
    input_path: str,
    output_path: str | None = None,
    field_path: str | None = None,
) -> dict[str, object]:
    kernel = ReleaseKernels.read(input_path)
    field = FieldSnapshot.read(field_path) if field_path is not None else None
    summary: dict[str, object] = {
        "input": str(Path(input_path)),
        "field": None if field_path is None else str(Path(field_path)),
        "face_count": int(kernel.face_id.size),
        "size_bin_count": int(kernel.size_bin.size),
        "face_id_min": int(np.min(kernel.face_id)) if kernel.face_id.size else None,
        "face_id_max": int(np.max(kernel.face_id)) if kernel.face_id.size else None,
        "radius": _range(kernel.radius),
        "radius_sampling": kernel.radius_sampling,
        "has_radius_edges": kernel.radius_edges is not None,
        "radius_edges": None if kernel.radius_edges is None else _range(kernel.radius_edges),
        "J_emit": _range(kernel.j_emit),
        "source_weight": _range(kernel.source_weight),
        "launch_height": _range(kernel.launch_height),
        "total_source_strength_density": float(kernel.total_source_strength),
        "total_source_strength": None if field is None else kernel.total_source_rate(field),
        "representative_count": int(kernel.representative_id.size),
        "assignment_count": int(kernel.assignment_face_id.size),
        "representative_velocity": _range(kernel.representative_velocity),
        "representative_charge": _range(kernel.representative_charge),
        "assignment_weight": _range(kernel.assignment_weight),
        "assignment_distance": _range(kernel.assignment_distance),
        "diagnostic_names": sorted(kernel.diagnostics.keys()),
        "diagnostics": {
            name: _array_summary(value)
            for name, value in sorted(kernel.diagnostics.items())
        },
    }
    if output_path is not None:
        output = Path(output_path)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return summary


def _range(values: object) -> dict[str, float]:
    array = np.asarray(values, dtype=np.float64)
    return {"min": float(np.min(array)), "max": float(np.max(array))}


def _array_summary(values: object) -> dict[str, object]:
    array = np.asarray(values)
    out: dict[str, object] = {"shape": [int(value) for value in array.shape]}
    if np.issubdtype(array.dtype, np.number) and array.size:
        numeric = np.asarray(array, dtype=np.float64)
        out["min"] = float(np.min(numeric))
        out["max"] = float(np.max(numeric))
    return out


def main(args: Any) -> int:
    summary = inspect_release_kernels(input_path=args.input, output_path=args.output, field_path=args.field)
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


__all__ = ["inspect_release_kernels", "main"]
