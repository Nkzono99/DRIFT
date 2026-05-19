from __future__ import annotations

import csv
import json
import os
import shlex
import subprocess
from pathlib import Path
from typing import Any


def build_beach_case_work(
    *,
    plan_path: str | Path,
    workdir: str | Path,
    command_template: str | None = None,
    release_config_path: str | Path | None = None,
    assignment_path: str | Path | None = None,
) -> list[Path]:
    rows = _read_plan(Path(plan_path))
    if not rows:
        raise ValueError("BEACH case plan has no rows")
    root = Path(workdir)
    root.mkdir(parents=True, exist_ok=True)
    command = "" if command_template is None else str(command_template)
    case_dirs: list[Path] = []
    for row in rows:
        case_id = _int(row, "case_id")
        case_dir = root / f"case_{case_id:06d}"
        case_dir.mkdir(parents=True, exist_ok=True)
        input_json = case_dir / "input.json"
        output_h5 = case_dir / "beach_charge_history.h5"
        expanded_command = _format_command(command, row, input_json, output_h5, case_dir)
        _write_job_script(case_dir, expanded_command)
        payload = {
            "schema": "drift.beach_case",
            "version": "0.1.0-dev",
            "case_id": case_id,
            "representative_face": _int(row, "representative_face"),
            "target_id": _int(row, "target_id"),
            "target": _parse_case_row(row),
            "expected_output": str(output_h5),
        }
        if release_config_path is not None:
            payload["release_config"] = str(release_config_path)
        if assignment_path is not None:
            payload["assignment"] = str(assignment_path)
        input_json.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        case_dirs.append(case_dir)
    return case_dirs


def _read_plan(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None:
            raise ValueError("BEACH case plan is missing a header")
        return [dict(row) for row in reader]


def _parse_case_row(row: dict[str, str]) -> dict[str, object]:
    parsed: dict[str, object] = {}
    for key, value in row.items():
        text = "" if value is None else str(value).strip()
        if text == "":
            parsed[key] = None
            continue
        if key in {"case_id", "representative_face", "target_id", "illumination_flag", "assigned_face_count"}:
            parsed[key] = int(float(text))
            continue
        try:
            parsed[key] = float(text)
        except ValueError:
            parsed[key] = text
    return parsed


def _format_command(
    template: str,
    row: dict[str, str],
    input_json: Path,
    output_h5: Path,
    workdir: Path,
) -> str:
    if template.strip() == "":
        return ""
    values = {key: "" if value is None else str(value) for key, value in row.items()}
    values.update(
        {
            "input_json": str(input_json),
            "output_h5": str(output_h5),
            "output": str(output_h5),
            "workdir": str(workdir),
            "input_json_q": _shell_quote(str(input_json)),
            "output_h5_q": _shell_quote(str(output_h5)),
            "output_q": _shell_quote(str(output_h5)),
            "workdir_q": _shell_quote(str(workdir)),
        }
    )
    try:
        return template.format(**values)
    except KeyError as exc:
        raise ValueError(f"unknown BEACH command-template placeholder: {exc.args[0]}") from exc


def _write_job_script(case_dir: Path, command: str) -> None:
    if command.strip() == "":
        return
    script = case_dir / "job.sh"
    script.write_text("#!/usr/bin/env bash\nset -euo pipefail\n" + command + "\n", encoding="utf-8")
    script.chmod(0o755)


def _shell_quote(value: str) -> str:
    if os.name == "nt":
        return subprocess.list2cmdline([value])
    return shlex.quote(value)


def _int(row: dict[str, str], key: str) -> int:
    return int(float(row[key]))


def main(args: Any) -> int:
    case_dirs = build_beach_case_work(
        plan_path=args.plan,
        workdir=args.workdir,
        command_template=args.command_template,
        release_config_path=args.release_config,
        assignment_path=args.assignment,
    )
    print(f"wrote {len(case_dirs)} BEACH case directories")
    return 0


__all__ = ["build_beach_case_work", "main"]
