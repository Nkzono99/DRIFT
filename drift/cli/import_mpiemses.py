from __future__ import annotations

import shutil
import sys
import time
from pathlib import Path
from typing import Any

from drift.io.mpiemses import (
    discover_mpiemses_output_directory,
    discover_mpiemses_plasma_inp,
    discover_mpiemses_plasma_toml,
    load_mpiemses_field_snapshot,
)
from drift.workspace import FIELD_SNAPSHOT, PLASMA_TOML


def main(args: Any) -> int:
    progress = _progress_reporter()
    emses_root = _emses_root_from_args(args)
    progress(f"searching MPIEMSES3D output under {emses_root}")
    output_directory = discover_mpiemses_output_directory(emses_root)
    progress(f"using output directory {output_directory}")
    plasma_toml = (
        Path(args.plasma_toml).expanduser().resolve()
        if args.plasma_toml
        else discover_mpiemses_plasma_toml(emses_root)
    )
    if plasma_toml is None:
        plasma_inp = discover_mpiemses_plasma_inp(emses_root)
        if plasma_inp is not None:
            raise ValueError(
                f"plasma.toml was not found under {emses_root}; found {plasma_inp}. "
                "Run inp2toml first or pass --plasma-toml."
            )
        raise ValueError(f"plasma.toml was not found under {emses_root}; pass --plasma-toml.")
    progress(f"using plasma.toml {plasma_toml}")
    progress(f"using timestep index {args.timestep}")
    progress(f"using surface mesh target length {args.surface_mesh_target_length:g} grid units")
    output = Path(getattr(args, "output", None) or FIELD_SNAPSHOT)
    output.parent.mkdir(parents=True, exist_ok=True)
    field = load_mpiemses_field_snapshot(
        output_directory=output_directory,
        plasma_toml=plasma_toml,
        timestep=args.timestep,
        charge_components=not args.skip_charge_components,
        surface_mesh_target_length=args.surface_mesh_target_length,
        progress=progress,
    )
    progress(f"writing {output}")
    field.write(output)
    plasma_output = Path(getattr(args, "plasma_output", None) or PLASMA_TOML)
    if plasma_toml is not None:
        plasma_output.parent.mkdir(parents=True, exist_ok=True)
        if plasma_toml.resolve() != plasma_output.resolve():
            shutil.copy2(plasma_toml, plasma_output)
        print(f"copied {plasma_toml} -> {plasma_output}")
    if not getattr(args, "no_update_config", False):
        config = Path(getattr(args, "config", None) or "drift.toml")
        if config.exists():
            _update_drift_config(
                config,
                {
                    "mode": "grid",
                    "field_snapshot": _path_for_config(output),
                    "plasma_toml": _path_for_config(plasma_output),
                    "emses_output_directory": _path_for_config(output_directory),
                },
            )
            print(f"updated {config}")
    print(f"read {output_directory}")
    print(f"wrote {output}")
    return 0


def _emses_root_from_args(args: Any) -> Path:
    value = getattr(args, "emses_directory", None) or getattr(args, "output_directory", None)
    if value is None or str(value).strip() == "":
        raise ValueError("import-mpiemses requires an MPIEMSES3D simulation root directory")
    return Path(value).expanduser().resolve()


def _progress_reporter():
    start = time.monotonic()

    def report(message: str) -> None:
        elapsed = time.monotonic() - start
        print(f"[import-mpiemses {elapsed:7.1f}s] {message}", file=sys.stderr, flush=True)

    return report


def _path_for_config(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(Path.cwd().resolve()))
    except ValueError:
        return str(path.resolve())


def _update_drift_config(path: Path, fields: dict[str, str]) -> None:
    lines = path.read_text(encoding="utf-8").splitlines()
    output: list[str] = []
    in_fields = False
    seen_fields = False
    pending = dict(fields)
    inserted = False

    for line in lines:
        stripped = line.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            if in_fields and not inserted:
                output.extend(_field_lines(pending))
                inserted = True
            in_fields = stripped == "[fields]"
            seen_fields = seen_fields or in_fields
            output.append(line)
            continue
        if in_fields:
            key = stripped.split("=", 1)[0].strip() if "=" in stripped and not stripped.startswith("#") else None
            if key in pending:
                output.append(f'{key} = "{pending.pop(key)}"')
                continue
        output.append(line)

    if in_fields and not inserted:
        output.extend(_field_lines(pending))
    elif not seen_fields:
        if output and output[-1].strip():
            output.append("")
        output.append("[fields]")
        output.extend(_field_lines(pending))

    path.write_text("\n".join(output) + "\n", encoding="utf-8")


def _field_lines(fields: dict[str, str]) -> list[str]:
    order = ["mode", "field_snapshot", "plasma_toml", "emses_output_directory"]
    return [f'{key} = "{fields[key]}"' for key in order if key in fields]


__all__ = ["main"]
