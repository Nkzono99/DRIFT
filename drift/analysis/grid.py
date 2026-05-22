from __future__ import annotations

import numpy as np


def grid_accumulation_grid(dataset: object, name: str, *, size_bin: int | None = None) -> np.ndarray:
    if len(dataset.shape) != 4:
        raise ValueError(f"grid accumulation dataset must have shape (x, y, z, size_bin): {name}")
    nx, ny, nz, nsize = dataset.shape
    if size_bin is not None and not 0 <= int(size_bin) < nsize:
        raise IndexError(f"size_bin out of range for {name}: {int(size_bin)}")
    output = np.zeros((nx, ny, nz), dtype=np.float64)
    slab_cells = max(1, ny * nz * nsize)
    x_chunk = max(1, min(nx, 262_144 // slab_cells))
    for x_start in range(0, nx, x_chunk):
        x_stop = min(nx, x_start + x_chunk)
        if size_bin is None:
            values = np.asarray(dataset[x_start:x_stop, :, :, :], dtype=np.float64)
            output[x_start:x_stop, :, :] = np.sum(values, axis=3)
        else:
            output[x_start:x_stop, :, :] = np.asarray(dataset[x_start:x_stop, :, :, int(size_bin)], dtype=np.float64)
    return output


def grid_rows(group: object, names: list[str], *, nonzero: bool) -> np.ndarray:
    available = [name for name in names if name in group]
    if not available:
        return np.zeros(0, dtype=[("cell_id", np.int64), ("size_bin", np.int64)])
    shape = group[available[0]].shape
    if len(shape) != 4:
        raise ValueError("grid accumulation datasets must have shape (x, y, z, size_bin)")
    same_shape = [name for name in available if group[name].shape == shape]
    nx, ny, nz, nsize = shape
    dtype = [
        ("cell_id", np.int64),
        ("i", np.int64),
        ("j", np.int64),
        ("k", np.int64),
        ("size_bin", np.int64),
        *[(name, np.float64) for name in same_shape],
    ]
    rows: list[np.ndarray] = []
    chunk_cells = 262_144
    slab_cells = max(1, ny * nz * nsize)
    x_chunk = max(1, min(nx, chunk_cells // slab_cells))
    for x_start in range(0, nx, x_chunk):
        x_stop = min(nx, x_start + x_chunk)
        selection = (slice(x_start, x_stop), slice(None), slice(None), slice(None))
        arrays = {name: np.asarray(group[name][selection], dtype=np.float64) for name in same_shape}
        chunk_shape = (x_stop - x_start, ny, nz, nsize)
        if nonzero and arrays:
            mask = np.zeros(chunk_shape, dtype=bool)
            for array in arrays.values():
                mask |= array != 0.0
            flat = np.flatnonzero(mask.reshape(-1))
        else:
            flat = np.arange(np.prod(chunk_shape), dtype=np.int64)
        if flat.size:
            rows.append(_grid_rows_from_chunk(flat, arrays, x_start=x_start, nx=nx, ny=ny, shape=chunk_shape, dtype=dtype))
    if not rows:
        return np.zeros(0, dtype=dtype)
    return np.concatenate(rows)


def linear_cell_id(i: int, j: int, k: int, nx: int, ny: int) -> int:
    return int(i + j * nx + k * nx * ny)


def _grid_rows_from_chunk(
    flat: np.ndarray,
    arrays: dict[str, np.ndarray],
    *,
    x_start: int,
    nx: int,
    ny: int,
    shape: tuple[int, int, int, int],
    dtype: list[tuple[str, object]],
) -> np.ndarray:
    rows = np.zeros(flat.size, dtype=dtype)
    i_local, j, k, size = np.unravel_index(flat, shape)
    i = i_local + int(x_start)
    rows["cell_id"] = i + j * nx + k * nx * ny
    rows["i"] = i
    rows["j"] = j
    rows["k"] = k
    rows["size_bin"] = size
    for name, array in arrays.items():
        rows[name] = array.reshape(-1)[flat]
    return rows


__all__ = ["grid_accumulation_grid", "grid_rows", "linear_cell_id"]
