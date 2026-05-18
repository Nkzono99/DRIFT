from __future__ import annotations

from typing import Any

from drift.io.field_snapshot import FieldSnapshot
from drift.io.surface_table import write_surface_table


def build_surface_table(*, field_path: str, output_path: str) -> None:
    write_surface_table(output_path, FieldSnapshot.read(field_path))


def main(args: Any) -> int:
    build_surface_table(field_path=args.field, output_path=args.output)
    print(f"wrote {args.output}")
    return 0


__all__ = ["build_surface_table", "main"]
