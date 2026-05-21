from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from drift.io.charging_lut import ChargingLUT


def inspect_charging_lut(*, input_path: str, output_path: str | None = None) -> dict[str, object]:
    lut = ChargingLUT.read(input_path)
    summary: dict[str, object] = {
        "input": str(Path(input_path)),
        "node_count": int(lut.node_count),
        "psi_count": int(lut.psi_grid.size),
        "psi_min": float(np.min(lut.psi_grid)) if lut.psi_grid.size else None,
        "psi_max": float(np.max(lut.psi_grid)) if lut.psi_grid.size else None,
        "j_e": _range(lut.electron_current_density),
        "j_i": _range(lut.ion_current_density),
        "j_photo": None if lut.photoelectron_current_density is None else _range(lut.photoelectron_current_density),
        "j_total": None if lut.total_current_density is None else _range(lut.total_current_density),
        "net_current_density": _range(
            lut.total_current_density
            if lut.total_current_density is not None
            else lut.electron_current_density + lut.ion_current_density
        ),
        "has_tau_Q": lut.tau_q is not None,
        "has_psi_eq": lut.psi_eq is not None,
        "has_j_photo": lut.photoelectron_current_density is not None,
        "has_equilibrium_status": lut.equilibrium_status is not None,
        "has_statistical_error": lut.statistical_error is not None,
        "tau_Q": None if lut.tau_q is None else _range(lut.tau_q),
        "psi_eq": None if lut.psi_eq is None else _range(lut.psi_eq),
        "equilibrium_status": None if lut.equilibrium_status is None else _range(lut.equilibrium_status),
        "statistical_error": None if lut.statistical_error is None else _range(lut.statistical_error),
    }
    if output_path is not None:
        output = Path(output_path)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return summary


def _range(values: object) -> dict[str, float]:
    array = np.asarray(values, dtype=np.float64)
    return {"min": float(np.min(array)), "max": float(np.max(array))}


def main(args: Any) -> int:
    summary = inspect_charging_lut(input_path=args.input, output_path=args.output)
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


__all__ = ["inspect_charging_lut", "main"]
