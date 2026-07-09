from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from drift.prepare.paths import target_names, vdist_paths
from drift.prepare.release import build_simple_release_kernel
from drift.prepare.vdist import collect_vdist_currents
from drift.prepare.vdist import import_vdist_currents
from drift.workspace import (
    FIELD_SNAPSHOT,
    PREPARE_DIR,
    PREPARE_RELEASE_KERNELS,
    RELEASE_CONFIG_FILE,
)


@dataclass(frozen=True)
class _BuildKernelMode:
    charging: bool
    release: bool
    require_beach: bool


_BUILD_KERNEL_MODES = {
    "build-kernels": _BuildKernelMode(charging=True, release=True, require_beach=False),
    "build-charging-kernels": _BuildKernelMode(charging=True, release=False, require_beach=False),
    "build-release-kernels": _BuildKernelMode(charging=False, release=True, require_beach=False),
}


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
    for target in target_names(targets):
        paths = vdist_paths(output, target)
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
            field_path=str(field_path) if field_path is not None and Path(field_path).exists() else None,
            interpolation_neighbors=interpolation_neighbors,
        )
        built.append(paths["lut"])
    return built


def build_release_kernels(
    *,
    field_path: str | Path = FIELD_SNAPSHOT,
    beach_path: str | Path | None = None,
    release_config_path: str | Path = RELEASE_CONFIG_FILE,
    output_path: str | Path = PREPARE_RELEASE_KERNELS,
    prepare_dir: str | Path = PREPARE_DIR,
    charging_lut_path: str | Path | None = None,
    require_beach: bool = False,
) -> Path:
    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    assignment_path = Path(prepare_dir) / "release_kernels" / "release_kernel_assignment.csv"
    build_simple_release_kernel(
        field_path=str(field_path),
        config_path=str(release_config_path),
        output_path=str(output),
        beach_path=None if beach_path is None else str(beach_path),
        charging_lut_path=None if charging_lut_path is None else str(charging_lut_path),
        assignment_path=str(assignment_path) if assignment_path.exists() else None,
        require_beach=require_beach,
    )
    return output


def _default_beach_path(prepare_dir: Path) -> Path | None:
    workdir = prepare_dir / "release_kernels" / "work"
    if not workdir.exists():
        return None
    has_history = any((case_dir / "beach_charge_history.h5").exists() for case_dir in workdir.glob("case_*"))
    return workdir if has_history else None


def _mode_for_command(command: str) -> _BuildKernelMode:
    try:
        return _BUILD_KERNEL_MODES[command]
    except KeyError as exc:
        raise ValueError(f"unsupported kernel build command: {command}") from exc


def _release_output_path(args: Any) -> Path:
    if args.output is not None:
        return Path(args.output)
    return Path(args.prepare) / "release_kernels" / "release_kernels.h5"


def _resolve_beach_path(args: Any, mode: _BuildKernelMode) -> Path | str | None:
    if not mode.release:
        return None
    beach_path = args.beach or _default_beach_path(Path(args.prepare))
    if beach_path is None and mode.require_beach:
        raise ValueError("build-release-kernels requires --beach or standard BEACH outputs under prepare/release_kernels/work")
    return beach_path


def _should_build_release(args: Any, mode: _BuildKernelMode, beach_path: Path | str | None) -> bool:
    if not mode.release:
        return False
    if args.command == "build-release-kernels" or beach_path is not None:
        return True
    return Path(args.field).exists() and Path(args.release_config).exists()


def main(args: Any) -> int:
    mode = _mode_for_command(args.command)
    built: list[Path] = []
    if mode.charging:
        built.extend(
            build_charging_kernels(
                prepare_dir=args.prepare,
                targets=args.vdist_targets,
                allow_missing=args.allow_missing,
                plasma_toml=args.plasma_toml,
                vdist_output_units=args.vdist_output_units,
                field_path=args.field,
                interpolation_neighbors=args.interpolation_neighbors,
            )
        )
    beach_path = _resolve_beach_path(args, mode)
    if _should_build_release(args, mode, beach_path):
        built.append(
            build_release_kernels(
                field_path=args.field,
                beach_path=beach_path,
                release_config_path=args.release_config,
                output_path=_release_output_path(args),
                prepare_dir=args.prepare,
                charging_lut_path=args.charging_lut,
                require_beach=mode.require_beach,
            )
        )
    if not built:
        print("no kernels built")
    for path in built:
        print(f"wrote {path}")
    return 0


__all__ = ["build_charging_kernels", "build_release_kernels", "main"]
