from __future__ import annotations

from typing import Any

from drift.prepare.workflow import run_prepare_command


def run_prepare_like(args: Any, *, label: str, run_vdist: bool) -> int:
    return run_prepare_command(args, label=label, execute=True, run_vdist=run_vdist)


__all__ = ["run_prepare_like"]
