from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from drift.cli.inspect.utils import numeric_range, print_summary, write_summary_if_requested
from drift.charging.current_balance import equilibrium_summary, equilibrium_warning
from drift.io.charging_lut import ChargingLUT


def _integer_counts(values: np.ndarray) -> dict[str, int]:
    flattened = np.asarray(values, dtype=np.int64).reshape(-1)
    unique, counts = np.unique(flattened, return_counts=True)
    return {str(int(value)): int(count) for value, count in zip(unique, counts)}


def inspect_charging_lut(*, input_path: str, output_path: str | None = None) -> dict[str, object]:
    lut = ChargingLUT.read(input_path)
    summary: dict[str, object] = {
        "input": str(Path(input_path)),
        "node_count": int(lut.node_count),
        "psi_count": int(lut.psi_grid.size),
        "psi_min": float(np.min(lut.psi_grid)) if lut.psi_grid.size else None,
        "psi_max": float(np.max(lut.psi_grid)) if lut.psi_grid.size else None,
        "j_e": numeric_range(lut.electron_current_density),
        "j_i": numeric_range(lut.ion_current_density),
        "j_photo": None if lut.photoelectron_current_density is None else numeric_range(lut.photoelectron_current_density),
        "j_total": None if lut.total_current_density is None else numeric_range(lut.total_current_density),
        "net_current_density": numeric_range(
            lut.total_current_density
            if lut.total_current_density is not None
            else lut.electron_current_density + lut.ion_current_density
        ),
        "has_tau_Q": lut.tau_q is not None,
        "has_psi_eq": lut.psi_eq is not None,
        "has_j_photo": lut.photoelectron_current_density is not None,
        "has_equilibrium_status": lut.equilibrium_status is not None,
        "has_solver_status": lut.solver_status is not None,
        "has_statistical_error": lut.statistical_error is not None,
        "tau_Q": None if lut.tau_q is None else numeric_range(lut.tau_q),
        "psi_eq": None if lut.psi_eq is None else numeric_range(lut.psi_eq),
        "equilibrium_status": None if lut.equilibrium_status is None else numeric_range(lut.equilibrium_status),
        "equilibrium_status_counts": None
        if lut.equilibrium_status is None
        else _integer_counts(lut.equilibrium_status),
        "equilibrium_summary": None if lut.equilibrium_status is None else equilibrium_summary(lut.equilibrium_status),
        "solver_status": None if lut.solver_status is None else numeric_range(lut.solver_status),
        "solver_status_counts": None if lut.solver_status is None else _integer_counts(lut.solver_status),
        "statistical_error": None if lut.statistical_error is None else numeric_range(lut.statistical_error),
    }
    if summary["equilibrium_summary"] is not None:
        summary["equilibrium_warning"] = equilibrium_warning(summary["equilibrium_summary"], label=str(input_path))
    write_summary_if_requested(summary, output_path)
    return summary


def main(args: Any) -> int:
    summary = inspect_charging_lut(input_path=args.input, output_path=args.output)
    print_summary(summary)
    return 0


__all__ = ["inspect_charging_lut", "main"]
