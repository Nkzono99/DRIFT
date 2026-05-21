from __future__ import annotations

from typing import Any

from drift.cli.prepare_runner import run_prepare_like


def main(args: Any) -> int:
    return run_prepare_like(args, label="pre-sim", run_vdist=True)


__all__ = ["main"]
