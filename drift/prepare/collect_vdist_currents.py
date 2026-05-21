from __future__ import annotations

import csv
from pathlib import Path
from typing import Any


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
    with path.open("r", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None:
            raise ValueError("vdist runlist is missing a header")
        for name in REQUIRED_RUNLIST_COLUMNS:
            if name not in reader.fieldnames:
                raise ValueError(f"vdist runlist is missing required column: {name}")
        rows = [dict(row) for row in reader]
    if not rows:
        raise ValueError("vdist runlist has no rows")
    return rows


def _read_current_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None:
            raise ValueError(f"vdist current output is missing a header: {path}")
        allowed = set(REQUIRED_CURRENT_COLUMNS).union(OPTIONAL_CURRENT_COLUMNS)
        unknown = [name for name in reader.fieldnames if name not in allowed]
        if unknown:
            raise ValueError(f"vdist current output {path} has unknown columns: {', '.join(unknown)}")
        for name in REQUIRED_CURRENT_COLUMNS:
            if name not in reader.fieldnames:
                raise ValueError(f"vdist current output {path} is missing required column: {name}")
        rows = [dict(row) for row in reader]
    if not rows:
        raise ValueError(f"vdist current output has no rows: {path}")
    return rows


def main(args: Any) -> int:
    collect_vdist_currents(
        runlist_path=args.runlist,
        output_path=args.output,
        allow_missing=args.allow_missing,
    )
    print(f"wrote {args.output}")
    return 0


__all__ = ["BASE_COLUMNS", "collect_vdist_currents", "main"]
