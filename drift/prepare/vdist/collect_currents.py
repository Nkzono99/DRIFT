from __future__ import annotations

import csv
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
    "statistical_error",
]

REQUIRED_RUNLIST_COLUMNS = ["job_id", "target_kind", "target_id", "output_csv"]
REQUIRED_CURRENT_COLUMNS = ["psi", "j_e", "j_i"]
OPTIONAL_CURRENT_COLUMNS = [
    "j_photo",
    "j_total",
    "tau_Q",
    "psi_eq",
    "equilibrium_status",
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
    node = 0
    for job in runlist:
        current_path = Path(job["output_csv"])
        if not current_path.exists():
            if allow_missing:
                continue
            raise FileNotFoundError(f"vdist current output not found: {current_path}")
        for current in _read_current_rows(current_path):
            row = dict(current)
            row["node"] = str(node)
            row["job_id"] = str(int(job["job_id"]))
            row["target_kind"] = job["target_kind"]
            row["target_id"] = job["target_id"]
            rows.append(row)
        node += 1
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
    return read_csv_rows(
        path,
        label="vdist current output",
        required=REQUIRED_CURRENT_COLUMNS,
        allowed=tuple(REQUIRED_CURRENT_COLUMNS + OPTIONAL_CURRENT_COLUMNS),
        include_path_in_header_error=True,
        include_path_in_missing_error=True,
        include_path_in_unknown_error=True,
        include_path_in_empty_error=True,
    )


def main(args: Any) -> int:
    collect_vdist_currents(
        runlist_path=args.runlist,
        output_path=args.output,
        allow_missing=args.allow_missing,
    )
    print(f"wrote {args.output}")
    return 0


__all__ = ["BASE_COLUMNS", "collect_vdist_currents", "main"]
