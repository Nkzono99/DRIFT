from __future__ import annotations

from pathlib import Path
from typing import Any

import h5py
import numpy as np

from drift.analysis.grid import grid_accumulation_grid as read_grid_accumulation_grid
from drift.analysis.grid import grid_rows
from drift.analysis.grid import linear_cell_id
from drift.analysis.hdf5_utils import dataset_sum
from drift.analysis.hdf5_utils import decode_strings
from drift.analysis.hdf5_utils import read_dataset
from drift.analysis.hdf5_utils import read_group
from drift.analysis.source_scaling import source_scaling_rows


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
                return read_group(trajectory)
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
                out[name] = decode_strings(value)
            return out

    def flux(self, group: str = "dust_flux", name: str | None = None) -> Any:
        with h5py.File(self.product_path(), "r") as handle:
            if name is None:
                return read_group(handle[group])
            return read_dataset(handle[group][name])

    def flux_totals(self) -> dict[str, float]:
        totals: dict[str, float] = {}
        with h5py.File(self.product_path(), "r") as handle:
            for group_name in ["dust_density", "dust_flux", "dust_charge_flux", "dust_volume_flux"]:
                if group_name not in handle:
                    continue
                group = handle[group_name]
                for dataset_name in group:
                    totals[f"{group_name}/{dataset_name}"] = dataset_sum(group[dataset_name])
        return totals

    def grid_accumulation(self, name: str | None = None) -> Any:
        with h5py.File(self.product_path(), "r") as handle:
            group = handle["grid_accumulation"]
            if name is None:
                return read_group(group)
            return read_dataset(group[name])

    def grid_accumulation_grid(self, name: str, *, size_bin: int | None = None) -> np.ndarray:
        with h5py.File(self.product_path(), "r") as handle:
            return read_grid_accumulation_grid(handle["grid_accumulation"][name], name, size_bin=size_bin)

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
                    totals[name] = dataset_sum(dataset)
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
        return source_scaling_rows(
            scales,
            diagnostics=diagnostics,
            escape_boundaries=escape,
            flux_totals=flux_totals,
            grid_accumulation_totals=grid_accumulation_totals,
        )

    def _read_group(self, group_name: str) -> dict[str, Any]:
        with h5py.File(self.product_path(), "r") as handle:
            return read_group(handle[group_name])

    def _grid_rows(self, names: list[str], *, nonzero: bool) -> np.ndarray:
        with h5py.File(self.product_path(), "r") as handle:
            return grid_rows(handle["grid_accumulation"], names, nonzero=nonzero)


__all__ = ["Drift", "linear_cell_id"]
