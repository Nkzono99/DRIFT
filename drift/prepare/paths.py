from __future__ import annotations

from pathlib import Path


def target_names(value: str) -> tuple[str, ...]:
    text = str(value).lower()
    if text == "both":
        return ("grid", "surface")
    if text in {"grid", "surface"}:
        return (text,)
    raise ValueError("targets must be 'grid', 'surface', or 'both'")


def vdist_paths(output: Path, target: str) -> dict[str, Path]:
    root = output / "vdist" / target
    lut_name = "charging_lut.h5" if target == "grid" else "surface_charging_lut.h5"
    return {
        "root": root,
        "jobs": root / "jobs.csv",
        "runlist": root / "runlist.csv",
        "execution": root / "execution.csv",
        "currents": root / "currents.csv",
        "lut": root / lut_name,
        "workdir": root / "work",
    }


def vdist_runner_paths(output: Path) -> dict[str, Path]:
    root = output / "vdist"
    return {
        "root": root,
        "workdir": root / "work",
        "script": root / "run_vdist.sh",
        "job": root / "job.sh",
    }


__all__ = ["target_names", "vdist_paths", "vdist_runner_paths"]
