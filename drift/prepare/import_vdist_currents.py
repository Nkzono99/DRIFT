from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

import numpy as np

from drift.io.emses_units import EmsesUnitSystem
from drift.io.charging_lut import ChargingLUT


def import_vdist_currents(
    *,
    input_path: str,
    output_path: str,
    input_unit_system: str = "si",
    plasma_toml: str | None = None,
) -> None:
    rows = _read_rows(Path(input_path))
    if not rows:
        raise ValueError("vdist current table has no rows")
    units = _vdist_units(input_unit_system=input_unit_system, plasma_toml=plasma_toml)
    if units is not None:
        rows = [_convert_vdist_row_to_si(row, units) for row in rows]
    node_ids = sorted({row["node"] for row in rows})
    if node_ids != list(range(len(node_ids))):
        raise ValueError("vdist node ids must be dense integers from 0 to n_node-1")
    psi_grid = np.asarray(sorted({row["psi"] for row in rows}), dtype=np.float64)
    if psi_grid.size == 0:
        raise ValueError("vdist current table has no psi values")
    psi_index = {float(value): index for index, value in enumerate(psi_grid)}
    shape = (len(node_ids), psi_grid.size)
    j_e = np.full(shape, np.nan, dtype=np.float64)
    j_i = np.full(shape, np.nan, dtype=np.float64)
    statistical_error = np.full(shape, np.nan, dtype=np.float64)
    tau_q = np.full(len(node_ids), np.nan, dtype=np.float64)
    psi_eq = np.full(len(node_ids), np.nan, dtype=np.float64)
    has_error = False
    has_tau = False
    has_psi_eq = False
    for row in rows:
        node = int(row["node"])
        psi_slot = psi_index[float(row["psi"])]
        j_e[node, psi_slot] = row["j_e"]
        j_i[node, psi_slot] = row["j_i"]
        if row.get("statistical_error") is not None:
            statistical_error[node, psi_slot] = row["statistical_error"]
            has_error = True
        if row.get("tau_Q") is not None:
            tau_q[node] = row["tau_Q"]
            has_tau = True
        if row.get("psi_eq") is not None:
            psi_eq[node] = row["psi_eq"]
            has_psi_eq = True
    if np.isnan(j_e).any() or np.isnan(j_i).any():
        raise ValueError("vdist current table must contain every node/psi pair")
    lut = ChargingLUT.from_arrays(
        psi_grid=psi_grid,
        j_e=j_e,
        j_i=j_i,
        tau_q=None if not has_tau else np.nan_to_num(tau_q, nan=0.0),
        psi_eq=None if not has_psi_eq else np.nan_to_num(psi_eq, nan=0.0),
        statistical_error=None if not has_error else np.nan_to_num(statistical_error, nan=0.0),
    )
    lut.write(output_path)


def _read_rows(path: Path) -> list[dict[str, float]]:
    with path.open("r", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None:
            raise ValueError("vdist current table is missing a header")
        return [_parse_row(row) for row in reader]


def _parse_row(row: dict[str, str]) -> dict[str, float]:
    node_text = _first_present(row, ["node", "target_id", "cell_id", "face_id"])
    psi_text = _first_present(row, ["psi", "phi_d_minus_phi_A", "potential"])
    electron_text = _first_present(row, ["j_e", "electron_current_density", "Ie_density"])
    ion_text = _first_present(row, ["j_i", "ion_current_density", "Ii_density"])
    parsed = {
        "node": float(_required(node_text, "node/target_id")),
        "psi": float(_required(psi_text, "psi")),
        "j_e": float(_required(electron_text, "j_e/electron_current_density")),
        "j_i": float(_required(ion_text, "j_i/ion_current_density")),
    }
    for output_name, candidates in [
        ("tau_Q", ["tau_Q", "tau_q", "charging_time"]),
        ("psi_eq", ["psi_eq", "equilibrium_psi"]),
        ("statistical_error", ["statistical_error", "stderr", "error"]),
    ]:
        value = _first_present(row, candidates)
        if value is not None:
            parsed[output_name] = float(value)
    node = int(parsed["node"])
    if float(node) != parsed["node"] or node < 0:
        raise ValueError("node/target_id must be a nonnegative integer")
    parsed["node"] = float(node)
    return parsed


def _first_present(row: dict[str, str], names: list[str]) -> str | None:
    for name in names:
        value = row.get(name)
        if value is not None and str(value).strip() != "":
            return value
    return None


def _required(value: str | None, name: str) -> str:
    if value is None:
        raise ValueError(f"vdist current table is missing required column: {name}")
    return value


def _vdist_units(*, input_unit_system: str, plasma_toml: str | None) -> EmsesUnitSystem | None:
    name = str(input_unit_system).lower()
    if name in {"si", "physical"}:
        return None
    if name not in {"emses", "normalized", "simulation"}:
        raise ValueError("vdist input_unit_system must be 'si' or 'emses'")
    if plasma_toml is None:
        raise ValueError("plasma_toml is required when importing EMSES-unit vdist currents")
    return EmsesUnitSystem.from_toml_file(plasma_toml)


def _convert_vdist_row_to_si(row: dict[str, float], units: EmsesUnitSystem) -> dict[str, float]:
    converted = dict(row)
    converted["psi"] = converted["psi"] * units.potential
    converted["j_e"] = converted["j_e"] * units.current_density
    converted["j_i"] = converted["j_i"] * units.current_density
    if "tau_Q" in converted:
        converted["tau_Q"] = converted["tau_Q"] * units.time
    if "psi_eq" in converted:
        converted["psi_eq"] = converted["psi_eq"] * units.potential
    return converted


def main(args: Any) -> int:
    import_vdist_currents(
        input_path=args.input,
        output_path=args.output,
        input_unit_system=getattr(args, "input_units", "si"),
        plasma_toml=getattr(args, "plasma_toml", None),
    )
    print(f"wrote {args.output}")
    return 0


__all__ = ["import_vdist_currents", "main"]
