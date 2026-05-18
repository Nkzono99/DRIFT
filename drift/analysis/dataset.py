from __future__ import annotations

from pathlib import Path
from typing import Any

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

LINEAR_SURFACE_NAMES = [
    "generated_count",
    "generated_flux",
    "generated_charge",
    "generated_charge_flux",
    "generated_volume",
    "generated_volume_flux",
    "impact_count",
    "impact_flux",
    "impact_charge",
    "impact_charge_flux",
    "impact_volume",
    "impact_volume_flux",
    "sticking_count",
    "sticking_flux",
    "sticking_charge",
    "sticking_charge_flux",
    "sticking_volume",
    "sticking_volume_flux",
    "source_to_sink_matrix",
]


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

    def generated_surface(self, *, nonzero: bool = False) -> np.ndarray:
        return self._surface_rows(
            [
                "generated_count",
                "generated_flux",
                "generated_charge",
                "generated_charge_flux",
                "generated_volume",
                "generated_volume_flux",
            ],
            nonzero=nonzero,
        )

    def impact_surface(self, *, nonzero: bool = False) -> np.ndarray:
        return self._surface_rows(
            [
                "impact_count",
                "impact_flux",
                "impact_charge",
                "impact_charge_flux",
                "impact_volume",
                "impact_volume_flux",
                "sticking_count",
                "sticking_flux",
                "sticking_charge",
                "sticking_charge_flux",
                "sticking_volume",
                "sticking_volume_flux",
                "mean_impact_velocity",
                "mean_impact_charge",
            ],
            nonzero=nonzero,
        )

    def surface_totals(self) -> dict[str, float]:
        data = self.surface_accumulation()
        totals: dict[str, float] = {}
        for name, value in data.items():
            array = np.asarray(value)
            if np.issubdtype(array.dtype, np.number):
                totals[name] = float(np.sum(array))
        return totals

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
            surface_totals = self.surface_totals()
        except FileNotFoundError:
            surface_totals = {}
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
            for name in LINEAR_SURFACE_NAMES:
                if name in surface_totals:
                    value = surface_totals[name] * scale
                    rows.append((scale, f"surface_accumulation/{name}", value, "linear"))
        return np.asarray(
            rows,
            dtype=[
                ("scale", np.float64),
                ("quantity", object),
                ("value", np.float64),
                ("scaling", object),
            ],
        )

    def _read_group(self, split_name: str, group_name: str) -> dict[str, Any]:
        h5py = _require_h5py()
        with h5py.File(self.product_path(split_name), "r") as handle:
            return _read_group(handle[group_name])

    def _surface_rows(self, names: list[str], *, nonzero: bool) -> np.ndarray:
        h5py = _require_h5py()
        with h5py.File(self.product_path("accumulation_map.h5"), "r") as handle:
            group = handle["surface_accumulation"]
            available = [name for name in names if name in group]
            if not available:
                return np.zeros(0, dtype=[("face_id", np.int64), ("size_bin", np.int64)])
            shape = group[available[0]].shape
            if len(shape) != 2:
                raise ValueError("surface accumulation datasets must have shape (face, size_bin)")
            same_shape = [name for name in available if group[name].shape == shape]
            nface, nsize = shape
            rows = np.zeros(
                nface * nsize,
                dtype=[
                    ("face_id", np.int64),
                    ("size_bin", np.int64),
                    *[(name, np.float64) for name in same_shape],
                ],
            )
            face_id = np.repeat(np.arange(nface, dtype=np.int64), nsize)
            size_bin = np.tile(np.arange(nsize, dtype=np.int64), nface)
            rows["face_id"] = face_id
            rows["size_bin"] = size_bin
            for name in same_shape:
                rows[name] = np.asarray(group[name], dtype=np.float64).reshape(-1)
        if not nonzero or not same_shape:
            return rows
        mask = np.zeros(rows.shape, dtype=bool)
        for name in same_shape:
            mask |= rows[name] != 0.0
        return rows[mask]


def _read_group(group: object) -> dict[str, Any]:
    return {name: _read_dataset(dataset) for name, dataset in group.items()}


def _read_dataset(dataset: object) -> Any:
    return _decode_strings(dataset[()])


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
