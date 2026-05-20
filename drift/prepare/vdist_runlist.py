from __future__ import annotations

import csv
import json
import os
import shlex
import subprocess
from pathlib import Path
from typing import Any

from drift.io.emses_units import EmsesUnitSystem


RUNLIST_HEADER = [
    "job_id",
    "target_kind",
    "target_id",
    "input_json",
    "output_csv",
    "workdir",
    "command",
]

INTEGER_FIELDS = {"target_id", "i", "j", "k", "face_id", "illumination_flag"}


def build_vdist_runlist(
    *,
    jobs_path: str,
    output_path: str,
    workdir: str | None = None,
    command_template: str | None = None,
    psi_grid: list[float] | None = None,
    input_unit_system: str = "si",
    plasma_toml: str | None = None,
) -> None:
    jobs = _read_jobs(Path(jobs_path))
    if not jobs:
        raise ValueError("vdist job table has no rows")
    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    root = _workdir(output, workdir)
    root.mkdir(parents=True, exist_ok=True)
    command = "" if command_template is None else str(command_template)
    units = _vdist_units(input_unit_system=input_unit_system, plasma_toml=plasma_toml)
    unit_system = "emses" if units is not None else "si"
    psi = [] if psi_grid is None else [_convert_psi_to_input_units(float(value), units) for value in psi_grid]
    with output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(RUNLIST_HEADER)
        for job_id, row in enumerate(jobs):
            job_dir = root / f"job_{job_id:06d}"
            job_dir.mkdir(parents=True, exist_ok=True)
            input_json = job_dir / "input.json"
            output_csv = job_dir / "currents.csv"
            expanded_command = _format_command(command, row, job_id, input_json, output_csv, job_dir)
            run_command = _write_job_script(job_dir, expanded_command)
            payload = {
                "schema": "drift.vdist_job",
                "version": "0.1.0-dev",
                "job_id": job_id,
                "unit_system": unit_system,
                "target": _parse_row(row),
                "psi_grid": psi,
                "expected_output": str(output_csv),
            }
            input_json.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            writer.writerow(
                [
                    job_id,
                    row.get("target_kind", ""),
                    row.get("target_id", ""),
                    str(input_json),
                    str(output_csv),
                    str(job_dir),
                    run_command,
                ]
            )


def _read_jobs(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None:
            raise ValueError("vdist job table is missing a header")
        return [dict(row) for row in reader]


def _workdir(output: Path, workdir: str | None) -> Path:
    if workdir is None or str(workdir).strip() == "":
        return output.parent / "work"
    root = Path(workdir)
    if not root.is_absolute():
        root = output.parent / root
    return root


def _vdist_units(*, input_unit_system: str, plasma_toml: str | None) -> EmsesUnitSystem | None:
    name = str(input_unit_system).lower()
    if name == "si":
        return None
    if name not in {"emses", "normalized", "simulation"}:
        raise ValueError("vdist input_unit_system must be 'si' or 'emses'")
    if plasma_toml is None:
        raise ValueError("plasma_toml is required when writing EMSES-unit vdist runlists")
    return EmsesUnitSystem.from_toml_file(plasma_toml)


def _convert_psi_to_input_units(value: float, units: EmsesUnitSystem | None) -> float:
    if units is None:
        return float(value)
    return float(value) / units.potential


def _parse_row(row: dict[str, str]) -> dict[str, object]:
    parsed: dict[str, object] = {}
    for key, value in row.items():
        text = "" if value is None else str(value).strip()
        if key == "velocity_range_json":
            parsed["velocity_range"] = None if text == "" else json.loads(text)
            continue
        if text == "":
            parsed[key] = None
            continue
        if key in INTEGER_FIELDS:
            parsed[key] = int(text)
            continue
        try:
            parsed[key] = float(text)
        except ValueError:
            parsed[key] = text
    return parsed


def _format_command(
    template: str,
    row: dict[str, str],
    job_id: int,
    input_json: Path,
    output_csv: Path,
    workdir: Path,
) -> str:
    if template.strip() == "":
        return ""
    values = {
        key: "" if value is None else str(value)
        for key, value in row.items()
    }
    values.update(
        {
            "job_id": str(job_id),
            "input_json": str(input_json),
            "output_csv": str(output_csv),
            "workdir": str(workdir),
            "input_json_q": _shell_quote(str(input_json)),
            "output_csv_q": _shell_quote(str(output_csv)),
            "workdir_q": _shell_quote(str(workdir)),
        }
    )
    try:
        return template.format(**values)
    except KeyError as exc:
        raise ValueError(f"unknown vdist command-template placeholder: {exc.args[0]}") from exc


def _shell_quote(value: str) -> str:
    if os.name == "nt":
        return subprocess.list2cmdline([value])
    return shlex.quote(value)


def _write_job_script(job_dir: Path, command: str) -> str:
    if command.strip() == "":
        return ""
    script = job_dir / "job.sh"
    script.write_text("#!/usr/bin/env bash\nset -euo pipefail\n" + command + "\n", encoding="utf-8")
    script.chmod(0o755)
    return "./job.sh"


def _parse_psi_values(values: object) -> list[float] | None:
    if values is None:
        return None
    if isinstance(values, str):
        return [float(item) for item in values.split(",") if item.strip()]
    return [float(value) for value in values]


def main(args: Any) -> int:
    build_vdist_runlist(
        jobs_path=args.jobs,
        output_path=args.output,
        workdir=args.workdir,
        command_template=args.command_template,
        psi_grid=_parse_psi_values(args.psi),
        input_unit_system=getattr(args, "input_units", "si"),
        plasma_toml=getattr(args, "plasma_toml", None),
    )
    print(f"wrote {args.output}")
    return 0


__all__ = ["RUNLIST_HEADER", "build_vdist_runlist", "main"]
