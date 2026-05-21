from __future__ import annotations

from pathlib import Path
from typing import Any

from drift.prepare.collect_vdist_currents import collect_vdist_currents
from drift.prepare.import_vdist_currents import import_vdist_currents
from drift.prepare.release_kernel import build_simple_release_kernel
from drift.workspace import (
    FIELD_SNAPSHOT,
    PREPARE_DIR,
    PREPARE_RELEASE_KERNELS,
    RELEASE_CONFIG_FILE,
)


def build_charging_kernels(
    *,
    prepare_dir: str | Path = PREPARE_DIR,
    targets: str = "both",
    allow_missing: bool = False,
    plasma_toml: str | Path | None = None,
    vdist_output_units: str = "si",
    field_path: str | Path | None = FIELD_SNAPSHOT,
    interpolation_neighbors: int = 4,
) -> list[Path]:
    output = Path(prepare_dir)
    built: list[Path] = []
    for target in _targets(targets):
        paths = _vdist_paths(output, target)
        if not paths["runlist"].exists():
            continue
        collect_vdist_currents(
            runlist_path=str(paths["runlist"]),
            output_path=str(paths["currents"]),
            allow_missing=allow_missing,
        )
        import_vdist_currents(
            input_path=str(paths["currents"]),
            output_path=str(paths["lut"]),
            input_unit_system=vdist_output_units,
            plasma_toml=None if plasma_toml is None else str(plasma_toml),
            field_path=str(field_path) if target == "grid" and field_path is not None and Path(field_path).exists() else None,
            interpolation_neighbors=interpolation_neighbors,
        )
        built.append(paths["lut"])
    return built


def build_release_kernels(
    *,
    field_path: str | Path = FIELD_SNAPSHOT,
    beach_path: str | Path,
    release_config_path: str | Path = RELEASE_CONFIG_FILE,
    output_path: str | Path = PREPARE_RELEASE_KERNELS,
    prepare_dir: str | Path = PREPARE_DIR,
    charging_lut_path: str | Path | None = None,
) -> Path:
    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    gate_lut = (
        Path(charging_lut_path)
        if charging_lut_path is not None
        else _default_release_gate_lut(Path(prepare_dir))
    )
    build_simple_release_kernel(
        field_path=str(field_path),
        config_path=str(release_config_path),
        output_path=str(output),
        beach_path=str(beach_path),
        charging_lut_path=None if gate_lut is None else str(gate_lut),
        assignment_path=str(Path(prepare_dir) / "release_kernels" / "release_kernel_assignment.csv"),
    )
    return output


def _default_release_gate_lut(prepare_dir: Path) -> Path | None:
    surface_lut = prepare_dir / "vdist" / "surface" / "surface_charging_lut.h5"
    grid_lut = prepare_dir / "vdist" / "grid" / "charging_lut.h5"
    if surface_lut.exists():
        return surface_lut
    if grid_lut.exists():
        return grid_lut
    return None


def _default_beach_path(prepare_dir: Path) -> Path | None:
    workdir = prepare_dir / "release_kernels" / "work"
    if not workdir.exists():
        return None
    candidates: list[Path] = []
    for case_dir in sorted(workdir.glob("case_*")):
        history = case_dir / "beach_charge_history.h5"
        if history.exists():
            candidates.append(history)
        elif (case_dir / "mesh_triangles.csv").exists():
            candidates.append(case_dir)
    if len(candidates) > 1:
        return workdir
    return candidates[0] if candidates else None


def _targets(value: str) -> tuple[str, ...]:
    text = str(value).lower()
    if text == "both":
        return ("grid", "surface")
    if text in {"grid", "surface"}:
        return (text,)
    raise ValueError("targets must be 'grid', 'surface', or 'both'")


def _vdist_paths(output: Path, target: str) -> dict[str, Path]:
    root = output / "vdist" / target
    lut_name = "charging_lut.h5" if target == "grid" else "surface_charging_lut.h5"
    return {
        "runlist": root / "runlist.csv",
        "currents": root / "currents.csv",
        "lut": root / lut_name,
    }


def main(args: Any) -> int:
    built: list[Path] = []
    release_output = args.output
    if release_output is None:
        release_output = Path(args.prepare) / "release_kernels" / "release_kernels.h5"
    if args.command in {"build-kernels", "build-charging-kernels"}:
        built.extend(
            build_charging_kernels(
                prepare_dir=args.prepare,
                targets=args.vdist_targets,
                allow_missing=args.allow_missing,
                plasma_toml=args.plasma_toml,
                vdist_output_units=args.vdist_output_units,
                field_path=args.field,
            )
        )
    if args.command == "build-release-kernels" and not args.beach:
        args.beach = _default_beach_path(Path(args.prepare))
        if not args.beach:
            raise ValueError("build-release-kernels requires --beach or a standard BEACH output under prepare/release_kernels/work")
    if args.command in {"build-kernels", "build-release-kernels"}:
        beach_path = args.beach or _default_beach_path(Path(args.prepare))
        if beach_path is None:
            if args.command == "build-release-kernels":
                raise ValueError("build-release-kernels requires --beach")
            beach_path = None
    else:
        beach_path = None
    if args.command in {"build-kernels", "build-release-kernels"} and beach_path is not None:
        built.append(
            build_release_kernels(
                field_path=args.field,
                beach_path=beach_path,
                release_config_path=args.release_config,
                output_path=release_output,
                prepare_dir=args.prepare,
                charging_lut_path=args.charging_lut,
            )
        )
    if not built:
        print("no kernels built")
    for path in built:
        print(f"wrote {path}")
    return 0


__all__ = ["build_charging_kernels", "build_release_kernels", "main"]
