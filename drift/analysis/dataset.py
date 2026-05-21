from __future__ import annotations

from pathlib import Path
from typing import Any

import h5py
import numpy as np


LINEAR_DIAGNOSTIC_NAMES = [
    "total_emission_rate",
    "total_impact_rate",
    "total_escape_rate",
    "active_rate",
    "particle_conservation_error",
]

INVARIANT_DIAGNOSTIC_NAMES = [
    "mean_flight_time",
    "mean_flight_distance",
    "mean_charge",
    "mean_velocity",
]

LINEAR_GRID_ACCUMULATION_NAMES = [
    "generated_count",
    "generated_charge",
    "generated_volume",
    "impact_count",
    "impact_charge",
    "impact_volume",
    "impact_speed_moment",
]


class Drift:
    """Convenience reader for the combined DRIFT dust output product."""

    def __init__(self, path: str | Path):
        self.path = Path(path)

    def product_path(self, *, required: bool = True) -> Path | None:
        product = self.path / "dust_output.h5" if self.path.is_dir() else self.path
        if product.exists():
            return product
        if required:
            raise FileNotFoundError(f"DRIFT output product not found: {product}")
        return None

    def diagnostics(self) -> dict[str, Any]:
        return self._read_group("diagnostics")

    def particles(self) -> dict[str, Any]:
        return self._read_group("particles")

    def trajectory(
        self,
        *,
        particle_index: int | None = None,
        particle_id: int | None = None,
        trim: bool = True,
    ) -> dict[str, Any]:
        with h5py.File(self.product_path(), "r") as handle:
            if "trajectory" not in handle:
                raise KeyError("trajectory not recorded; set [output] particle_records > 0")
            trajectory = handle["trajectory"]
            if particle_index is None and particle_id is not None:
                ids = np.asarray(handle["particles/particle_id"])
                matches = np.flatnonzero(ids == int(particle_id))
                if matches.size == 0:
                    raise KeyError(f"particle_id not found: {particle_id}")
                particle_index = int(matches[0])
            if particle_index is None:
                return _read_group(trajectory)
            index = int(particle_index)
            count = int(trajectory["record_count"][index]) if "record_count" in trajectory else None
            out: dict[str, Any] = {}
            for name, dataset in trajectory.items():
                if dataset.shape == ():
                    value = dataset[()]
                elif name != "record_count" and trim and count is not None and len(dataset.shape) > 1:
                    value = dataset[index, :count]
                else:
                    value = dataset[index]
                out[name] = _decode_strings(value)
            return out

    def flux(self, group: str = "dust_flux", name: str | None = None) -> Any:
        with h5py.File(self.product_path(), "r") as handle:
            if name is None:
                return _read_group(handle[group])
            return _read_dataset(handle[group][name])

    def flux_totals(self) -> dict[str, float]:
        totals: dict[str, float] = {}
        with h5py.File(self.product_path(), "r") as handle:
            for group_name in ["dust_density", "dust_flux", "dust_charge_flux", "dust_volume_flux"]:
                if group_name not in handle:
                    continue
                group = handle[group_name]
                for dataset_name in group:
                    totals[f"{group_name}/{dataset_name}"] = _dataset_sum(group[dataset_name])
        return totals

    def grid_accumulation(self, name: str | None = None) -> Any:
        with h5py.File(self.product_path(), "r") as handle:
            group = handle["grid_accumulation"]
            if name is None:
                return _read_group(group)
            return _read_dataset(group[name])

    def grid_accumulation_grid(self, name: str, *, size_bin: int | None = None) -> np.ndarray:
        with h5py.File(self.product_path(), "r") as handle:
            dataset = handle["grid_accumulation"][name]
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

    def generated_grid(self, *, nonzero: bool = False) -> np.ndarray:
        return self._grid_rows(
            [
                "generated_count",
                "generated_charge",
                "generated_volume",
            ],
            nonzero=nonzero,
        )

    def impact_grid(self, *, nonzero: bool = False) -> np.ndarray:
        return self._grid_rows(
            [
                "impact_count",
                "impact_charge",
                "impact_volume",
                "impact_speed_moment",
            ],
            nonzero=nonzero,
        )

    def grid_accumulation_totals(self) -> dict[str, float]:
        totals: dict[str, float] = {}
        with h5py.File(self.product_path(), "r") as handle:
            group = handle["grid_accumulation"]
            for name, dataset in group.items():
                if np.issubdtype(dataset.dtype, np.number):
                    totals[name] = _dataset_sum(dataset)
        return totals

    def escape_boundaries(self) -> np.ndarray:
        diagnostics = self.diagnostics()
        names = np.asarray(diagnostics.get("escape_boundary_name", []), dtype=object).reshape(-1)
        counts = np.asarray(
            diagnostics.get("escape_boundary_count", np.zeros(names.size)),
            dtype=np.float64,
        ).reshape(-1)
        charges = np.asarray(
            diagnostics.get("escape_boundary_charge", np.zeros(names.size)),
            dtype=np.float64,
        ).reshape(-1)
        nrow = min(names.size, counts.size, charges.size)
        rows = np.zeros(
            nrow,
            dtype=[("boundary", "O"), ("count", np.float64), ("charge", np.float64)],
        )
        rows["boundary"] = names[:nrow]
        rows["count"] = counts[:nrow]
        rows["charge"] = charges[:nrow]
        return rows

    def summary(self) -> dict[str, Any]:
        diagnostics = self.diagnostics()
        summary = dict(diagnostics)
        try:
            summary["flux_totals"] = self.flux_totals()
        except FileNotFoundError:
            summary["flux_totals"] = {}
        return summary

    def source_scaling(self, scales: float | list[float] | tuple[float, ...] | np.ndarray) -> np.ndarray:
        scale_values = _coerce_scales(scales)
        rows: list[tuple[float, str, float, str]] = []
        diagnostics = self.diagnostics()
        escape = self.escape_boundaries()
        try:
            flux_totals = self.flux_totals()
        except FileNotFoundError:
            flux_totals = {}
        try:
            grid_accumulation_totals = self.grid_accumulation_totals()
        except FileNotFoundError:
            grid_accumulation_totals = {}
        for scale in scale_values:
            for name in LINEAR_DIAGNOSTIC_NAMES:
                if name in diagnostics:
                    value = _as_float(diagnostics[name]) * scale
                    rows.append((scale, f"diagnostics/{name}", value, "linear"))
            for name in INVARIANT_DIAGNOSTIC_NAMES:
                if name in diagnostics:
                    value = _as_float(diagnostics[name])
                    rows.append((scale, f"diagnostics/{name}", value, "invariant"))
            for row in escape:
                boundary = str(row["boundary"])
                rows.append(
                    (scale, f"diagnostics/escape_boundary_count/{boundary}", float(row["count"]) * scale, "linear")
                )
                rows.append(
                    (scale, f"diagnostics/escape_boundary_charge/{boundary}", float(row["charge"]) * scale, "linear")
                )
            for quantity, total in flux_totals.items():
                rows.append((scale, f"flux/{quantity}", total * scale, "linear"))
            for name in LINEAR_GRID_ACCUMULATION_NAMES:
                if name in grid_accumulation_totals:
                    value = grid_accumulation_totals[name] * scale
                    rows.append((scale, f"grid_accumulation/{name}", value, "linear"))
        return np.asarray(
            rows,
            dtype=[
                ("scale", np.float64),
                ("quantity", object),
                ("value", np.float64),
                ("scaling", object),
            ],
        )

    def _read_group(self, group_name: str) -> dict[str, Any]:
        with h5py.File(self.product_path(), "r") as handle:
            return _read_group(handle[group_name])

    def _grid_rows(self, names: list[str], *, nonzero: bool) -> np.ndarray:
        with h5py.File(self.product_path(), "r") as handle:
            group = handle["grid_accumulation"]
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


def _read_group(group: object) -> dict[str, Any]:
    return {name: _read_dataset(dataset) for name, dataset in group.items()}


def _read_dataset(dataset: object) -> Any:
    return _decode_strings(dataset[()])


def _dataset_sum(dataset: object) -> float:
    if dataset.shape == ():
        return float(np.asarray(dataset[()]))
    total = 0.0
    try:
        chunks = dataset.iter_chunks()
    except TypeError:
        chunks = _contiguous_chunks(dataset.shape)
    for selection in chunks:
        total += float(np.sum(np.asarray(dataset[selection], dtype=np.float64)))
    return total


def _contiguous_chunks(shape: tuple[int, ...], *, target_values: int = 262_144) -> list[tuple[slice, ...]]:
    if not shape:
        return [()]
    tail = int(np.prod(shape[1:], dtype=np.int64)) if len(shape) > 1 else 1
    first_chunk = max(1, min(int(shape[0]), target_values // max(1, tail)))
    return [
        (slice(start, min(start + first_chunk, int(shape[0]))), *[slice(None) for _ in shape[1:]])
        for start in range(0, int(shape[0]), first_chunk)
    ]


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


def linear_cell_id(i: int, j: int, k: int, nx: int, ny: int) -> int:
    return int(i + j * nx + k * nx * ny)


def _coerce_scales(scales: float | list[float] | tuple[float, ...] | np.ndarray) -> list[float]:
    array = np.asarray(scales, dtype=np.float64).reshape(-1)
    if array.size == 0:
        raise ValueError("at least one source scale is required")
    return [float(value) for value in array]


def _as_float(value: Any) -> float:
    return float(np.asarray(value, dtype=np.float64))


def _decode_strings(value: Any) -> Any:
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


__all__ = ["Drift"]
