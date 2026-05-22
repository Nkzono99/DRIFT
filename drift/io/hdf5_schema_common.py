from __future__ import annotations

import numpy as np

from drift.io.metadata import SCHEMA_STATUS, SCHEMA_VERSION, UNIT_SYSTEM


def require_group(handle: object, name: str) -> None:
    if name not in handle:
        raise KeyError(f"missing required group: /{name}")


def require_dataset(group: object, name: str) -> None:
    if name not in group:
        raise KeyError(f"missing required dataset: {group.name}/{name}")


def require_rank(dataset: object, rank: int, path: str) -> None:
    if dataset.ndim != rank:
        raise ValueError(f"{path} must be rank {rank}; got rank {dataset.ndim}")


def decode_attr(value: object, default: str) -> str:
    if value is None:
        return default
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


def decode_string_array(value: object) -> list[str]:
    array = np.asarray(value).reshape(-1)
    return [
        item.decode("utf-8") if isinstance(item, bytes) else str(item)
        for item in array
    ]


def validate_product_metadata(handle: object, schema: str, product: str) -> None:
    names = {"schema", "schema_version", "schema_status", "product", "unit_system"}
    for name in names:
        if name not in handle.attrs:
            raise ValueError(f"/ attr {name} is required")
    expected = {
        "schema": schema,
        "schema_version": SCHEMA_VERSION,
        "schema_status": SCHEMA_STATUS,
        "product": product,
        "unit_system": UNIT_SYSTEM,
    }
    for name, value in expected.items():
        observed = decode_attr(handle.attrs[name], "")
        if observed != value:
            raise ValueError(f"/ attr {name} must be {value!r}; got {observed!r}")


__all__ = [
    "decode_attr",
    "decode_string_array",
    "require_dataset",
    "require_group",
    "require_rank",
    "validate_product_metadata",
]
