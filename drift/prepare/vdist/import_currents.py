from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from drift.io.emses_units import EmsesUnitSystem
from drift.io.charging_lut import ChargingLUT
from drift.prepare.csv_table import read_csv_rows
from .units import resolve_vdist_units

REQUIRED_COLUMNS = ("node", "target_kind", "target_id", "psi", "j_e", "j_i")
METADATA_COLUMNS = ("job_id",)
OPTIONAL_COLUMNS = (
    "j_photo",
    "j_total",
    "tau_Q",
    "psi_eq",
    "equilibrium_status",
    "solver_status",
    "statistical_error",
)
ALLOWED_COLUMNS = REQUIRED_COLUMNS + METADATA_COLUMNS + OPTIONAL_COLUMNS


def import_vdist_currents(
    *,
    input_path: str,
    output_path: str,
    input_unit_system: str = "si",
    plasma_toml: str | None = None,
    field_path: str | None = None,
    interpolation_neighbors: int = 4,
) -> None:
    rows = _read_rows(Path(input_path))
    if not rows:
        raise ValueError("vdist current table has no rows")
    units = resolve_vdist_units(
        input_unit_system=input_unit_system,
        plasma_toml=plasma_toml,
        operation="importing",
    )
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
    j_photo = np.full(shape, np.nan, dtype=np.float64)
    j_total = np.full(shape, np.nan, dtype=np.float64)
    statistical_error = np.full(shape, np.nan, dtype=np.float64)
    solver_status = np.full(shape, -1, dtype=np.int32)
    tau_q = np.full(len(node_ids), np.nan, dtype=np.float64)
    psi_eq = np.full(len(node_ids), np.nan, dtype=np.float64)
    equilibrium_status = np.full(len(node_ids), -1, dtype=np.int32)
    psi_eq_provided = np.zeros(len(node_ids), dtype=bool)
    equilibrium_status_provided = np.zeros(len(node_ids), dtype=bool)
    target_id = np.arange(len(node_ids), dtype=np.int64)
    has_photo = False
    has_total = False
    has_error = False
    has_solver_status = False
    has_tau = False
    for row in rows:
        node = int(row["node"])
        psi_slot = psi_index[float(row["psi"])]
        if row.get("target_id") is not None:
            target_id[node] = int(row["target_id"])
        j_e[node, psi_slot] = row["j_e"]
        j_i[node, psi_slot] = row["j_i"]
        if row.get("j_photo") is not None:
            j_photo[node, psi_slot] = row["j_photo"]
            has_photo = True
        if row.get("j_total") is not None:
            j_total[node, psi_slot] = row["j_total"]
            has_total = True
        if row.get("statistical_error") is not None:
            statistical_error[node, psi_slot] = row["statistical_error"]
            has_error = True
        if row.get("solver_status") is not None:
            solver_status[node, psi_slot] = _integer_value(row["solver_status"], "solver_status")
            has_solver_status = True
        if row.get("tau_Q") is not None:
            tau_q[node] = row["tau_Q"]
            has_tau = True
        if row.get("psi_eq") is not None:
            value = float(row["psi_eq"])
            if psi_eq_provided[node] and not np.isclose(psi_eq[node], value, rtol=0.0, atol=0.0):
                raise ValueError("psi_eq must be consistent for each node")
            psi_eq[node] = value
            psi_eq_provided[node] = True
        if row.get("equilibrium_status") is not None:
            value = _integer_value(row["equilibrium_status"], "equilibrium_status")
            if equilibrium_status_provided[node] and equilibrium_status[node] != value:
                raise ValueError("equilibrium_status must be consistent for each node")
            equilibrium_status[node] = value
            equilibrium_status_provided[node] = True
    if np.isnan(j_e).any() or np.isnan(j_i).any():
        raise ValueError("vdist current table must contain every node/psi pair")
    if has_photo:
        j_photo = np.nan_to_num(j_photo, nan=0.0)
    if has_total:
        j_total = np.nan_to_num(j_total, nan=0.0)
    else:
        j_total = j_e + j_i + (j_photo if has_photo else 0.0)
    if not np.all(psi_eq_provided) or not np.all(equilibrium_status_provided):
        computed_psi, computed_status = _equilibrium_from_current_density(psi_grid, j_total)
        if not np.all(psi_eq_provided):
            psi_eq[~psi_eq_provided] = computed_psi[~psi_eq_provided]
        if not np.all(equilibrium_status_provided):
            equilibrium_status[~equilibrium_status_provided] = computed_status[~equilibrium_status_provided]
    lut = ChargingLUT.from_arrays(
        psi_grid=psi_grid,
        j_e=j_e,
        j_i=j_i,
        j_photo=None if not has_photo else j_photo,
        j_total=j_total,
        tau_q=None if not has_tau else np.nan_to_num(tau_q, nan=0.0),
        psi_eq=psi_eq,
        equilibrium_status=equilibrium_status,
        solver_status=None if not has_solver_status else solver_status,
        statistical_error=None if not has_error else np.nan_to_num(statistical_error, nan=0.0),
    )
    if field_path is not None:
        if _looks_like_grid_targets(rows):
            from .lut_interpolation import interpolate_grid_charging_lut

            lut = interpolate_grid_charging_lut(
                field_path=field_path,
                sparse_lut=lut,
                target_id=target_id,
                neighbors=interpolation_neighbors,
            )
        elif _looks_like_surface_targets(rows):
            from .lut_interpolation import interpolate_surface_charging_lut

            lut = interpolate_surface_charging_lut(
                field_path=field_path,
                sparse_lut=lut,
                target_id=target_id,
                neighbors=interpolation_neighbors,
            )
    lut.write(output_path)


def _read_rows(path: Path) -> list[dict[str, object]]:
    rows = read_csv_rows(
        path,
        label="vdist current table",
        required=REQUIRED_COLUMNS,
        allowed=ALLOWED_COLUMNS,
        require_rows=False,
        plural_missing=True,
    )
    return [_parse_row(row) for row in rows]


def _parse_row(row: dict[str, str]) -> dict[str, object]:
    target_kind = row["target_kind"].strip().lower()
    if target_kind not in {"grid", "surface"}:
        raise ValueError("target_kind must be 'grid' or 'surface'")
    parsed = {
        "node": float(_required(row.get("node"), "node")),
        "target_kind": target_kind,
        "target_id": float(_required(row.get("target_id"), "target_id")),
        "psi": float(_required(row.get("psi"), "psi")),
        "j_e": float(_required(row.get("j_e"), "j_e")),
        "j_i": float(_required(row.get("j_i"), "j_i")),
    }
    for output_name in OPTIONAL_COLUMNS:
        value = row.get(output_name)
        if value is not None:
            stripped = value.strip()
            if stripped != "":
                parsed[output_name] = float(stripped)
    node = int(parsed["node"])
    if float(node) != parsed["node"] or node < 0:
        raise ValueError("node must be a nonnegative integer")
    parsed["node"] = float(node)
    target = int(parsed["target_id"])
    if float(target) != parsed["target_id"] or target < 0:
        raise ValueError("target_id must be a nonnegative integer")
    parsed["target_id"] = float(target)
    return parsed


def _required(value: str | None, name: str) -> str:
    if value is None or value.strip() == "":
        raise ValueError(f"vdist current table is missing required column: {name}")
    return value


def _integer_value(value: object, name: str) -> int:
    integer = int(value)
    if float(integer) != float(value):
        raise ValueError(f"{name} must be an integer")
    return integer


def _convert_vdist_row_to_si(row: dict[str, object], units: EmsesUnitSystem) -> dict[str, object]:
    converted = dict(row)
    converted["psi"] = converted["psi"] * units.potential
    converted["j_e"] = converted["j_e"] * units.current_density
    converted["j_i"] = converted["j_i"] * units.current_density
    if "j_photo" in converted:
        converted["j_photo"] = converted["j_photo"] * units.current_density
    if "j_total" in converted:
        converted["j_total"] = converted["j_total"] * units.current_density
    if "tau_Q" in converted:
        converted["tau_Q"] = converted["tau_Q"] * units.time
    if "psi_eq" in converted:
        converted["psi_eq"] = converted["psi_eq"] * units.potential
    return converted


def _equilibrium_from_current_density(psi_grid: np.ndarray, current_density: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    psi_eq = np.zeros(current_density.shape[0], dtype=np.float64)
    status = np.zeros(current_density.shape[0], dtype=np.int32)
    for node, current in enumerate(current_density):
        exact = np.where(current == 0.0)[0]
        if exact.size:
            psi_eq[node] = float(psi_grid[int(exact[0])])
            status[node] = 0
            continue
        signs = np.sign(current)
        crossings = np.where(signs[:-1] * signs[1:] < 0.0)[0]
        if crossings.size:
            slopes = current[crossings + 1] - current[crossings]
            stable = np.where(slopes < 0.0)[0]
            slot = int(crossings[int(stable[0])]) if stable.size else int(crossings[0])
            x0 = psi_grid[slot]
            x1 = psi_grid[slot + 1]
            y0 = current[slot]
            y1 = current[slot + 1]
            psi_eq[node] = float(x0 - y0 * (x1 - x0) / (y1 - y0))
            status[node] = 2 if crossings.size > 1 else 0
            continue
        nearest = int(np.argmin(np.abs(current)))
        psi_eq[node] = float(psi_grid[nearest])
        status[node] = 1
    return psi_eq, status


def _looks_like_grid_targets(rows: list[dict[str, object]]) -> bool:
    return {str(row["target_kind"]).lower() for row in rows} == {"grid"}


def _looks_like_surface_targets(rows: list[dict[str, object]]) -> bool:
    return {str(row["target_kind"]).lower() for row in rows} == {"surface"}


def main(args: Any) -> int:
    import_vdist_currents(
        input_path=args.input,
        output_path=args.output,
        input_unit_system=getattr(args, "input_units", "si"),
        plasma_toml=getattr(args, "plasma_toml", None),
        field_path=getattr(args, "field", None),
        interpolation_neighbors=getattr(args, "interpolation_neighbors", 4),
    )
    print(f"wrote {args.output}")
    return 0


__all__ = ["import_vdist_currents", "main", "REQUIRED_COLUMNS"]
