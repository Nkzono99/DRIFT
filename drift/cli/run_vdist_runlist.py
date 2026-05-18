from __future__ import annotations

import csv
import subprocess
from pathlib import Path
from typing import Any


LOG_COLUMNS = ["job_id", "target_kind", "target_id", "return_code", "workdir", "command"]
REQUIRED_COLUMNS = ["job_id", "target_kind", "target_id", "workdir", "command"]


def run_vdist_runlist(
    *,
    runlist_path: str,
    log_path: str,
    dry_run: bool = False,
    keep_going: bool = False,
) -> None:
    jobs = _read_runlist(Path(runlist_path))
    log = Path(log_path)
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=LOG_COLUMNS)
        writer.writeheader()
        for job in jobs:
            command = str(job.get("command", "")).strip()
            if command == "":
                return_code = 0
            elif dry_run:
                return_code = 0
            else:
                workdir = Path(job["workdir"])
                workdir.mkdir(parents=True, exist_ok=True)
                completed = subprocess.run(command, shell=True, cwd=workdir, check=False)
                return_code = int(completed.returncode)
            writer.writerow(
                {
                    "job_id": job["job_id"],
                    "target_kind": job["target_kind"],
                    "target_id": job["target_id"],
                    "return_code": return_code,
                    "workdir": job["workdir"],
                    "command": command,
                }
            )
            if return_code != 0 and not keep_going:
                raise RuntimeError(f"vdist runlist job failed: job_id={job['job_id']} return_code={return_code}")


def _read_runlist(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None:
            raise ValueError("vdist runlist is missing a header")
        for name in REQUIRED_COLUMNS:
            if name not in reader.fieldnames:
                raise ValueError(f"vdist runlist is missing required column: {name}")
        rows = [dict(row) for row in reader]
    if not rows:
        raise ValueError("vdist runlist has no rows")
    return rows


def main(args: Any) -> int:
    run_vdist_runlist(
        runlist_path=args.runlist,
        log_path=args.log,
        dry_run=args.dry_run,
        keep_going=args.keep_going,
    )
    print(f"wrote {args.log}")
    return 0


__all__ = ["LOG_COLUMNS", "run_vdist_runlist", "main"]
