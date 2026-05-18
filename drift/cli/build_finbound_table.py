from __future__ import annotations

from pathlib import Path
from typing import Any, Optional

from drift.io.field_snapshot import FieldSnapshot
from drift.io.mpiemses import write_finbound_table


def build_finbound_table(
    *,
    plasma_toml: str,
    output_path: str,
    field_path: Optional[str] = None,
) -> int:
    domain_shape = None
    if field_path is not None:
        domain_shape = FieldSnapshot.read(field_path).shape
    return write_finbound_table(output_path, plasma_toml, domain_shape=domain_shape)


def main(args: Any) -> int:
    count = build_finbound_table(
        plasma_toml=args.plasma_toml,
        output_path=args.output,
        field_path=args.field,
    )
    print(f"wrote {Path(args.output)} with {count} finbound primitives")
    return 0


__all__ = ["build_finbound_table", "main"]
