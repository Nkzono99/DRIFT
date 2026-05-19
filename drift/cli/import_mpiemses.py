from __future__ import annotations

import shutil
from pathlib import Path
from typing import Any

from drift.io.mpiemses import (
    discover_mpiemses_output_directory,
    discover_mpiemses_plasma_toml,
    load_mpiemses_field_snapshot,
)
from drift.workspace import FIELD_SNAPSHOT, PLASMA_TOML


def main(args: Any) -> int:
    emses_root = _emses_root_from_args(args)
    output_directory = discover_mpiemses_output_directory(emses_root)
    plasma_toml = (
        Path(args.plasma_toml).expanduser().resolve()
        if args.plasma_toml
        else discover_mpiemses_plasma_toml(emses_root)
    )
    output = Path(getattr(args, "output", None) or FIELD_SNAPSHOT)
    output.parent.mkdir(parents=True, exist_ok=True)
    field = load_mpiemses_field_snapshot(
        output_directory=output_directory,
        plasma_toml=plasma_toml,
        timestep=args.timestep,
        charge_components=not args.skip_charge_components,
    )
    field.write(output)
    if plasma_toml is not None:
        plasma_output = Path(getattr(args, "plasma_output", None) or PLASMA_TOML)
        plasma_output.parent.mkdir(parents=True, exist_ok=True)
        if plasma_toml.resolve() != plasma_output.resolve():
            shutil.copy2(plasma_toml, plasma_output)
        print(f"copied {plasma_toml} -> {plasma_output}")
    print(f"read {output_directory}")
    print(f"wrote {output}")
    return 0


def _emses_root_from_args(args: Any) -> Path:
    value = getattr(args, "emses_directory", None) or getattr(args, "output_directory", None)
    if value is None or str(value).strip() == "":
        raise ValueError("import-mpiemses requires an MPIEMSES3D simulation root directory")
    return Path(value).expanduser().resolve()


__all__ = ["main"]
