from __future__ import annotations

from typing import Any

from drift.io.field_snapshot import FieldSnapshot
from drift.io.field_table import write_field_table


def build_field_table(*, field_path: str, output_path: str) -> None:
    field = FieldSnapshot.read(field_path)
    write_field_table(output_path, field)


def main(args: Any) -> int:
    build_field_table(field_path=args.field, output_path=args.output)
    print(f"wrote {args.output}")
    return 0


__all__ = ["build_field_table", "main"]
