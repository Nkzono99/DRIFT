from __future__ import annotations

import csv
from pathlib import Path


def read_csv_rows(
    path: str | Path,
    *,
    label: str,
    required: tuple[str, ...] | list[str] = (),
    allowed: tuple[str, ...] | list[str] | None = None,
    require_rows: bool = True,
    plural_missing: bool = False,
    include_path_in_header_error: bool = False,
    include_path_in_missing_error: bool = False,
    include_path_in_unknown_error: bool = False,
    include_path_in_empty_error: bool = False,
) -> list[dict[str, str]]:
    table = Path(path)
    with table.open("r", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None:
            suffix = f": {table}" if include_path_in_header_error else ""
            raise ValueError(f"{label} is missing a header{suffix}")
        missing = [name for name in required if name not in reader.fieldnames]
        if missing:
            suffix = f": {table}" if include_path_in_missing_error else ""
            if plural_missing or len(missing) > 1:
                raise ValueError(f"{label} is missing required columns: {', '.join(missing)}{suffix}")
            raise ValueError(f"{label} is missing required column: {missing[0]}{suffix}")
        if allowed is not None:
            unknown = [name for name in reader.fieldnames if name not in set(allowed)]
            if unknown:
                location = f" {table}" if include_path_in_unknown_error else ""
                raise ValueError(f"{label}{location} has unknown columns: {', '.join(unknown)}")
        rows = [dict(row) for row in reader]
    if require_rows and not rows:
        suffix = f": {table}" if include_path_in_empty_error else ""
        raise ValueError(f"{label} has no rows{suffix}")
    return rows


__all__ = ["read_csv_rows"]
