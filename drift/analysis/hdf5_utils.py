from __future__ import annotations

from typing import Any

import numpy as np


def read_group(group: object) -> dict[str, Any]:
    return {name: read_dataset(dataset) for name, dataset in group.items()}


def read_dataset(dataset: object) -> Any:
    return decode_strings(dataset[()])


def dataset_sum(dataset: object) -> float:
    if dataset.shape == ():
        return float(np.asarray(dataset[()]))
    total = 0.0
    try:
        chunks = dataset.iter_chunks()
    except TypeError:
        chunks = contiguous_chunks(dataset.shape)
    for selection in chunks:
        total += float(np.sum(np.asarray(dataset[selection], dtype=np.float64)))
    return total


def contiguous_chunks(shape: tuple[int, ...], *, target_values: int = 262_144) -> list[tuple[slice, ...]]:
    if not shape:
        return [()]
    tail = int(np.prod(shape[1:], dtype=np.int64)) if len(shape) > 1 else 1
    first_chunk = max(1, min(int(shape[0]), target_values // max(1, tail)))
    return [
        (slice(start, min(start + first_chunk, int(shape[0]))), *[slice(None) for _ in shape[1:]])
        for start in range(0, int(shape[0]), first_chunk)
    ]


def decode_strings(value: Any) -> Any:
    array = np.asarray(value)
    if array.dtype.kind == "S":
        return np.char.decode(array, "utf-8")
    if array.dtype.kind == "O":
        if array.shape == ():
            item = array.item()
            if isinstance(item, bytes):
                return item.decode("utf-8")
            return item
        decoded = [
            item.decode("utf-8") if isinstance(item, bytes) else item
            for item in array.reshape(-1)
        ]
        return np.asarray(decoded, dtype=object).reshape(array.shape)
    return value


__all__ = [
    "contiguous_chunks",
    "dataset_sum",
    "decode_strings",
    "read_dataset",
    "read_group",
]
