from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any

from drift.prepare.csv_table import read_csv_rows


BASE_COLUMNS = [
    "node",
    "job_id",
    "target_kind",
    "target_id",
    "psi",
    "j_e",
    "j_i",
    "j_photo",
    "j_total",
    "tau_Q",
    "psi_eq",
    "equilibrium_status",
    "solver_status",
    "statistical_error",
]

REQUIRED_RUNLIST_COLUMNS = ["job_id", "target_kind", "target_id", "output_csv"]
REQUIRED_CURRENT_COLUMNS = ["psi"]
CURRENT_COLUMNS = ["j", "j_e", "j_i"]
OPTIONAL_CURRENT_COLUMNS = [
    "j_photo",
    "j_total",
    "tau_Q",
    "psi_eq",
    "equilibrium_status",
    "solver_status",
    "statistical_error",
]


def collect_vdist_currents(
    *,
    runlist_path: str,
    output_path: str,
    allow_missing: bool = False,
) -> None:
    runlist = _read_runlist(Path(runlist_path))
    rows: list[dict[str, str]] = []
    species_rows: dict[tuple[str, str], dict[str, object]] = {}
    species_node_by_target: dict[str, int] = {}
    node = 0
    saw_species_jobs = False
    saw_legacy_jobs = False
    for job in runlist:
        current_path = Path(job["output_csv"])
        if not current_path.exists():
            if allow_missing:
                continue
            raise FileNotFoundError(f"vdist current output not found: {current_path}")
        current_rows = _read_current_rows(current_path)
        if _is_species_job(job):
            saw_species_jobs = True
            if saw_legacy_jobs:
                raise ValueError("vdist runlist must not mix per-species and aggregate current jobs")
            _add_species_job_rows(species_rows, species_node_by_target, job, current_rows)
        else:
            saw_legacy_jobs = True
            if saw_species_jobs:
                raise ValueError("vdist runlist must not mix per-species and aggregate current jobs")
            for current in current_rows:
                row = _legacy_row(job, current, node)
                rows.append(row)
            node += 1
    if species_rows:
        rows.extend(_finalize_species_rows(species_rows))
    if not rows:
        raise ValueError("no vdist current rows were collected")
    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=BASE_COLUMNS, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in BASE_COLUMNS})


def _read_runlist(path: Path) -> list[dict[str, str]]:
    return read_csv_rows(path, label="vdist runlist", required=REQUIRED_RUNLIST_COLUMNS)


def _read_current_rows(path: Path) -> list[dict[str, str]]:
    rows = read_csv_rows(
        path,
        label="vdist current output",
        required=REQUIRED_CURRENT_COLUMNS,
        allowed=tuple(REQUIRED_CURRENT_COLUMNS + CURRENT_COLUMNS + OPTIONAL_CURRENT_COLUMNS),
        include_path_in_header_error=True,
        include_path_in_missing_error=True,
        include_path_in_unknown_error=True,
        include_path_in_empty_error=True,
    )
    for row in rows:
        has_species_current = _has_value(row, "j")
        has_aggregate_current = _has_value(row, "j_e") and _has_value(row, "j_i")
        if not has_species_current and not has_aggregate_current:
            raise ValueError(f"vdist current output must contain either j or j_e and j_i: {path}")
    return rows


def _is_species_job(job: dict[str, str]) -> bool:
    return _has_value(job, "species_charge") or _has_value(job, "species_name") or _has_value(job, "species_index")


def _has_value(row: dict[str, str], name: str) -> bool:
    value = row.get(name)
    return value is not None and str(value).strip() != ""


def _legacy_row(job: dict[str, str], current: dict[str, str], node: int) -> dict[str, str]:
    if not (_has_value(current, "j_e") and _has_value(current, "j_i")):
        raise ValueError("aggregate vdist current jobs must write j_e and j_i columns")
    row = dict(current)
    row["node"] = str(node)
    row["job_id"] = str(int(job["job_id"]))
    row["target_kind"] = job["target_kind"]
    row["target_id"] = job["target_id"]
    return row


def _add_species_job_rows(
    accumulator: dict[tuple[str, str], dict[str, object]],
    node_by_target: dict[str, int],
    job: dict[str, str],
    current_rows: list[dict[str, str]],
) -> None:
    target_key = str(job.get("target_job_id") or job.get("job_id") or job.get("target_id"))
    node = node_by_target.setdefault(target_key, len(node_by_target))
    charge = float(job["species_charge"])
    for current in current_rows:
        psi = str(current["psi"])
        key = (target_key, psi)
        row = accumulator.setdefault(
            key,
            {
                "node": str(node),
                "job_id": str(int(float(target_key))),
                "target_kind": job["target_kind"],
                "target_id": job["target_id"],
                "psi": psi,
                "j_e": 0.0,
                "j_i": 0.0,
                "j_photo": 0.0,
                "solver_status": "",
                "statistical_error_sq": 0.0,
            },
        )
        if _has_value(current, "j"):
            if charge < 0.0:
                row["j_e"] = float(row["j_e"]) + float(current["j"])
            else:
                row["j_i"] = float(row["j_i"]) + float(current["j"])
        else:
            row["j_e"] = float(row["j_e"]) + float(current["j_e"])
            row["j_i"] = float(row["j_i"]) + float(current["j_i"])
        if _has_value(current, "j_photo"):
            row["j_photo"] = float(row["j_photo"]) + float(current["j_photo"])
        if _has_value(current, "solver_status"):
            status = int(float(current["solver_status"]))
            row["solver_status"] = str(status) if row["solver_status"] == "" else str(max(int(row["solver_status"]), status))
        if _has_value(current, "statistical_error"):
            row["statistical_error_sq"] = float(row["statistical_error_sq"]) + float(current["statistical_error"]) ** 2


def _finalize_species_rows(rows: dict[tuple[str, str], dict[str, object]]) -> list[dict[str, str]]:
    finalized: list[dict[str, str]] = []
    for _key, row in sorted(rows.items(), key=lambda item: (int(item[1]["node"]), float(item[1]["psi"]))):
        output = {
            "node": str(row["node"]),
            "job_id": str(row["job_id"]),
            "target_kind": str(row["target_kind"]),
            "target_id": str(row["target_id"]),
            "psi": str(row["psi"]),
            "j_e": str(float(row["j_e"])),
            "j_i": str(float(row["j_i"])),
            "solver_status": str(row["solver_status"]),
        }
        if float(row["j_photo"]) != 0.0:
            output["j_photo"] = str(float(row["j_photo"]))
        if float(row["statistical_error_sq"]) > 0.0:
            output["statistical_error"] = str(math.sqrt(float(row["statistical_error_sq"])))
        finalized.append(output)
    return finalized


def main(args: Any) -> int:
    collect_vdist_currents(
        runlist_path=args.runlist,
        output_path=args.output,
        allow_missing=args.allow_missing,
    )
    print(f"wrote {args.output}")
    return 0


__all__ = ["BASE_COLUMNS", "collect_vdist_currents", "main"]
