from __future__ import annotations

from pathlib import Path


def resolve_optional_path(value: object, base_dir: Path) -> Path | None:
    if value is None or str(value).strip() == "":
        return None
    path = Path(str(value))
    if not path.is_absolute():
        path = base_dir / path
    return path.resolve()


def existing_workspace_path(workspace_dir: Path, path: Path) -> Path | None:
    candidate = path if path.is_absolute() else workspace_dir / path
    return candidate.resolve() if candidate.exists() else None


def existing_output_path(output: Path, relative_path: str) -> Path | None:
    candidate = output / relative_path
    return candidate.resolve() if candidate.exists() else None


def existing_or_none(path: Path | None) -> Path | None:
    return path if path is not None and path.exists() else None


def string_or_none(path: Path | None) -> str | None:
    return None if path is None else str(path)


def float_list(value: object) -> list[float] | None:
    if value is None:
        return None
    if isinstance(value, (int, float)):
        return [float(value)]
    if isinstance(value, str):
        return [float(item) for item in value.split(",") if item.strip()]
    return [float(item) for item in value]


def optional_int(value: object) -> int | None:
    if value is None or str(value).strip() == "":
        return None
    return int(value)


def optional_float(value: object) -> float | None:
    if value is None or str(value).strip() == "":
        return None
    return float(value)


__all__ = [
    "existing_or_none",
    "existing_output_path",
    "existing_workspace_path",
    "float_list",
    "optional_float",
    "optional_int",
    "resolve_optional_path",
    "string_or_none",
]
