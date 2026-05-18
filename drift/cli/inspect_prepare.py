from __future__ import annotations

import json
from collections import Counter
from pathlib import Path
from typing import Any


def inspect_prepare(*, input_path: str, output_path: str | None = None) -> dict[str, object]:
    manifest_path = Path(input_path)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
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
    }
    if output_path is not None:
        output = Path(output_path)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return summary


def _steps_with_status(steps: list[object], status: str) -> list[str]:
    return [
        str(step.get("name", ""))
        for step in steps
        if isinstance(step, dict) and step.get("status") == status
    ]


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


def main(args: Any) -> int:
    summary = inspect_prepare(input_path=args.input, output_path=args.output)
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


__all__ = ["inspect_prepare", "main"]
