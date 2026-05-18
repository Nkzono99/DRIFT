from __future__ import annotations

from typing import Any

from drift.io.mpiemses import load_mpiemses_field_snapshot


def main(args: Any) -> int:
    field = load_mpiemses_field_snapshot(
        output_directory=args.output_directory,
        plasma_toml=args.plasma_toml,
        timestep=args.timestep,
        charge_components=not args.skip_charge_components,
    )
    field.write(args.output)
    print(f"wrote {args.output}")
    return 0


__all__ = ["main"]
