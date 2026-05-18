from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np


def _require_h5py():
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required to read DRIFT HDF5 products") from exc
    return h5py


class Drift:
    """Convenience reader for combined or split DRIFT output products."""

    def __init__(self, path: str | Path):
        self.path = Path(path)

    def product_path(self, split_name: str, *, required: bool = True) -> Path | None:
        if self.path.is_dir():
            product = self.path / split_name
            if product.exists():
                return product
            if required:
                raise FileNotFoundError(f"split output product not found: {product}")
            return None
        if self.path.exists():
            return self.path
        if required:
            raise FileNotFoundError(f"DRIFT output product not found: {self.path}")
        return None

    def diagnostics(self) -> dict[str, Any]:
        return self._read_group("drift_diagnostics.h5", "diagnostics")

    def particles(self) -> dict[str, Any]:
        return self._read_group("dust_trajectories.h5", "particles")

    def trajectory(
        self,
        *,
        particle_index: int | None = None,
        particle_id: int | None = None,
        trim: bool = True,
    ) -> dict[str, Any]:
        h5py = _require_h5py()
        with h5py.File(self.product_path("dust_trajectories.h5"), "r") as handle:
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
                value = _read_dataset(dataset)
                if np.asarray(value).ndim > 0:
                    value = value[index]
                    if trim and count is not None and name != "record_count":
                        value = value[:count]
                out[name] = value
            return out

    def flux(self, group: str = "dust_flux", name: str | None = None) -> Any:
        h5py = _require_h5py()
        with h5py.File(self.product_path("dust_flux.h5"), "r") as handle:
            if name is None:
                return _read_group(handle[group])
            return _read_dataset(handle[group][name])

    def flux_totals(self) -> dict[str, float]:
        h5py = _require_h5py()
        totals: dict[str, float] = {}
        with h5py.File(self.product_path("dust_flux.h5"), "r") as handle:
            for group_name in ["dust_density", "dust_flux", "dust_charge_flux", "dust_volume_flux"]:
                if group_name not in handle:
                    continue
                group = handle[group_name]
                for dataset_name in group:
                    totals[f"{group_name}/{dataset_name}"] = float(np.sum(np.asarray(group[dataset_name])))
        return totals

    def surface_accumulation(self, name: str | None = None) -> Any:
        h5py = _require_h5py()
        with h5py.File(self.product_path("accumulation_map.h5"), "r") as handle:
            group = handle["surface_accumulation"]
            if name is None:
                return _read_group(group)
            return _read_dataset(group[name])

    def source_to_sink(self, *, nonzero: bool = False) -> np.ndarray:
        matrix = np.asarray(self.surface_accumulation("source_to_sink_matrix"), dtype=np.float64)
        if not nonzero:
            return matrix
        source, sink = np.nonzero(matrix)
        rows = np.zeros(
            source.size,
            dtype=[("source_face", np.int64), ("sink_face", np.int64), ("count", np.float64)],
        )
        rows["source_face"] = source
        rows["sink_face"] = sink
        rows["count"] = matrix[source, sink]
        return rows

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

    def _read_group(self, split_name: str, group_name: str) -> dict[str, Any]:
        h5py = _require_h5py()
        with h5py.File(self.product_path(split_name), "r") as handle:
            return _read_group(handle[group_name])


def _read_group(group: object) -> dict[str, Any]:
    return {name: _read_dataset(dataset) for name, dataset in group.items()}


def _read_dataset(dataset: object) -> Any:
    return _decode_strings(dataset[()])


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
