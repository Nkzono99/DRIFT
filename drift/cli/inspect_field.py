from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from drift.cli.inspect_utils import numeric_range, print_summary, write_summary_if_requested
from drift.io.field_snapshot import FieldSnapshot
from drift.workspace import FIELD_SUMMARY, FIELD_SNAPSHOT


def inspect_field(
    *,
    input_path: str | Path = FIELD_SNAPSHOT,
    output_path: str | Path | None = FIELD_SUMMARY,
) -> dict[str, object]:
    field = FieldSnapshot.read(input_path)
    lower, upper = field.bounds
    summary: dict[str, object] = {
        "input": str(Path(input_path)),
        "grid_shape": [int(value) for value in field.shape],
        "bounds_lower": _float_list(lower),
        "bounds_upper": _float_list(upper),
        "periodic_axes": [bool(value) for value in np.asarray(field.periodic_axes, dtype=bool)],
        "electric_offsets": {
            "Ex": _float_list(field.electric_x_offset),
            "Ey": _float_list(field.electric_y_offset),
            "Ez": _float_list(field.electric_z_offset),
        },
        "magnetic_offsets": {
            "Bx": _float_list(field.magnetic_x_offset),
            "By": _float_list(field.magnetic_y_offset),
            "Bz": _float_list(field.magnetic_z_offset),
        },
        "field_boundary_mode": _optional_int_list(field.field_boundary_mode),
        "particle_boundary_mode": _optional_int_list(field.particle_boundary_mode),
        "potential_boundary_mode": _optional_int_list(field.potential_boundary_mode),
        "surface": {
            "vertices": int(field.surface.vertices.shape[0]),
            "faces": int(field.surface.nfaces),
            "area_sum": float(np.sum(field.surface.face_area)) if field.surface.face_area.size else 0.0,
            "illuminated_faces": int(np.count_nonzero(field.surface.illumination_flag))
            if field.surface.illumination_flag.size
            else 0,
        },
        "charge": {
            "has_space_charge_density": field.space_charge_density is not None,
            "has_accumulated_charge_density": field.accumulated_charge_density is not None,
            "space_charge_sum": _optional_sum(field.space_charge_density),
            "accumulated_charge_sum": _optional_sum(field.accumulated_charge_density),
        },
        "field_ranges": {
            "phi": numeric_range(field.phi),
            "Ex": numeric_range(field.electric_x),
            "Ey": numeric_range(field.electric_y),
            "Ez": numeric_range(field.electric_z),
            "Bx": numeric_range(field.magnetic_x),
            "By": numeric_range(field.magnetic_y),
            "Bz": numeric_range(field.magnetic_z),
        },
    }
    write_summary_if_requested(summary, output_path)
    return summary


def _float_list(values: object) -> list[float]:
    return [float(value) for value in np.asarray(values, dtype=np.float64).reshape(-1)]


def _optional_int_list(values: object | None) -> list[int] | None:
    if values is None:
        return None
    return [int(value) for value in np.asarray(values, dtype=np.int64).reshape(-1)]


def _optional_sum(values: object | None) -> float | None:
    if values is None:
        return None
    return float(np.sum(np.asarray(values, dtype=np.float64)))


def main(args: Any) -> int:
    summary = inspect_field(input_path=args.input, output_path=args.output)
    print_summary(summary)
    return 0


__all__ = ["inspect_field", "main"]
