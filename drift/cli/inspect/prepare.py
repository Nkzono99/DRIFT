from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path
from typing import Any

from drift.cli.inspect.utils import print_summary, write_summary_if_requested


def inspect_prepare(*, input_path: str, output_path: str | None = None) -> dict[str, object]:
    manifest_path = Path(input_path)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("schema") == "drift.prepare_state":
        from drift.prepare.state_workflow import Workflow

        summary = Workflow(manifest["config"]).report()
        write_summary_if_requested(summary, output_path)
        return summary
    steps = list(manifest.get("steps", []))
    status_counts = Counter(str(step.get("status", "unknown")) for step in steps)
    summary: dict[str, object] = {
        "input": str(manifest_path),
        "schema": manifest.get("schema"),
        "version": manifest.get("version"),
        "config": manifest.get("config"),
        "execute": bool(manifest.get("execute", False)),
        "step_count": len(steps),
        "status_counts": dict(sorted(status_counts.items())),
        "pending_steps": _steps_with_status(steps, "pending_external"),
        "missing_steps": _steps_with_status(steps, "missing_input"),
        "failed_steps": [
            str(step.get("name", ""))
            for step in steps
            if str(step.get("status", "")).startswith("failed")
        ],
        "outputs": _output_statuses(manifest.get("outputs", {})),
        "pending_step_details": _step_details(steps, "pending_external"),
        "missing_step_details": _step_details(steps, "missing_input"),
        "external_job_counts": _external_job_counts(manifest.get("outputs", {})),
        "next_actions": _next_actions(steps, manifest.get("outputs", {})),
    }
    write_summary_if_requested(summary, output_path)
    return summary


def _steps_with_status(steps: list[object], status: str) -> list[str]:
    return [
        str(step.get("name", ""))
        for step in steps
        if isinstance(step, dict) and step.get("status") == status
    ]


def _step_details(steps: list[object], status: str) -> list[dict[str, object]]:
    details: list[dict[str, object]] = []
    for step in steps:
        if not isinstance(step, dict) or step.get("status") != status:
            continue
        details.append(
            {
                "name": str(step.get("name", "")),
                "inputs": step.get("inputs", {}),
                "outputs": step.get("outputs", {}),
                "notes": step.get("notes"),
            }
        )
    return details


def _output_statuses(outputs: object) -> dict[str, dict[str, object]]:
    if not isinstance(outputs, dict):
        return {}
    statuses: dict[str, dict[str, object]] = {}
    for name, value in outputs.items():
        if value is None:
            statuses[str(name)] = {"path": None, "exists": False}
            continue
        path = Path(str(value))
        statuses[str(name)] = {
            "path": str(path),
            "exists": path.exists(),
            "is_dir": path.is_dir() if path.exists() else False,
        }
    return statuses


def _external_job_counts(outputs: object) -> dict[str, int]:
    if not isinstance(outputs, dict):
        return {}
    keys = (
        "vdist_grid_runlist",
        "vdist_surface_runlist",
        "beach_case_plan",
        "release_kernel_assignment",
    )
    counts: dict[str, int] = {}
    for key in keys:
        value = outputs.get(key)
        if value is None:
            continue
        path = Path(str(value))
        if path.exists() and path.is_file():
            counts[key] = _csv_data_row_count(path)
    return counts


def _csv_data_row_count(path: Path) -> int:
    with path.open("r", encoding="utf-8", newline="") as stream:
        return sum(1 for _row in csv.DictReader(stream))


def _next_actions(steps: list[object], outputs: object) -> list[str]:
    actions: list[str] = []
    pending = _steps_with_status(steps, "pending_external")
    missing = _steps_with_status(steps, "missing_input")
    if pending:
        actions.append("complete external prepare steps: " + ", ".join(pending))
    if missing:
        actions.append("provide missing inputs for steps: " + ", ".join(missing))
    if isinstance(outputs, dict):
        runner = outputs.get("vdist_runner")
        if runner is not None and Path(str(runner)).exists():
            actions.append(f"run or submit vdist runner: {runner}")
        release_workdir = outputs.get("release_kernel_workdir")
        if release_workdir is not None and Path(str(release_workdir)).exists():
            actions.append(f"run or submit BEACH case jobs under: {release_workdir}")
    if not actions:
        actions.append("no pending prepare action detected")
    return actions


def main(args: Any) -> int:
    summary = inspect_prepare(input_path=args.input, output_path=args.output)
    print_summary(summary)
    return 0


__all__ = ["inspect_prepare", "main"]
