from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Optional, Union

import h5py
import numpy as np

from drift.io.metadata import CHARGING_LUT_UNITS, annotate_units, write_product_metadata

EPSILON_0 = 8.8541878128e-12


def _optional(group: object, name: str):
    if name not in group:
        return None
    return np.asarray(group[name])


def _normalized_node_weights(node_indices: object, weights: object, node_count: int) -> tuple[np.ndarray, np.ndarray]:
    nodes = np.asarray(node_indices, dtype=np.int64).reshape(-1)
    raw_weights = np.asarray(weights, dtype=np.float64).reshape(-1)
    if nodes.size != raw_weights.size:
        raise ValueError("node_indices and weights must have the same size")
    if nodes.size == 0:
        raise ValueError("node_indices must not be empty")
    nodes = np.clip(nodes, 0, max(0, node_count - 1))
    raw_weights = np.maximum(raw_weights, 0.0)
    total = float(np.sum(raw_weights))
    if total <= 0.0:
        raw_weights = np.full(nodes.size, 1.0 / nodes.size, dtype=np.float64)
    else:
        raw_weights = raw_weights / total
    return nodes, raw_weights


def _weighted_rows(values: np.ndarray, node_indices: np.ndarray, weights: np.ndarray) -> np.ndarray:
    return np.tensordot(weights, values[node_indices], axes=(0, 0))


def _node_size_value(values: np.ndarray, node: int, size_bin: int) -> float:
    if values.ndim == 1:
        return float(values[node])
    if values.ndim == 2:
        return float(values[node, int(np.clip(size_bin, 0, values.shape[1] - 1))])
    raise ValueError("size-dependent LUT values must have shape (node,) or (node, size_bin)")


def _weighted_node_size_value(values: np.ndarray, node_indices: np.ndarray, weights: np.ndarray, size_bin: int) -> float:
    if values.ndim == 1:
        return float(np.dot(weights, values[node_indices]))
    if values.ndim == 2:
        slot = int(np.clip(size_bin, 0, values.shape[1] - 1))
        return float(np.dot(weights, values[node_indices, slot]))
    raise ValueError("size-dependent LUT values must have shape (node,) or (node, size_bin)")


def _equilibrium_psi_from_current(psi_grid: np.ndarray, current: np.ndarray) -> float:
    exact = np.where(current == 0.0)[0]
    if exact.size:
        return float(psi_grid[int(exact[0])])

    signs = np.sign(current)
    crossings = np.where(signs[:-1] * signs[1:] < 0.0)[0]
    if crossings.size:
        i = int(crossings[0])
        x0 = psi_grid[i]
        x1 = psi_grid[i + 1]
        y0 = current[i]
        y1 = current[i + 1]
        return float(x0 - y0 * (x1 - x0) / (y1 - y0))

    return float(psi_grid[int(np.argmin(np.abs(current)))])


@dataclass(frozen=True)
class ChargingLUT:
    psi_grid: np.ndarray
    electron_current_density: np.ndarray
    ion_current_density: np.ndarray
    photoelectron_current_density: Optional[np.ndarray] = None
    total_current_density: Optional[np.ndarray] = None
    tau_q: Optional[np.ndarray] = None
    psi_eq: Optional[np.ndarray] = None
    equilibrium_status: Optional[np.ndarray] = None
    solver_status: Optional[np.ndarray] = None
    statistical_error: Optional[np.ndarray] = None

    @classmethod
    def from_arrays(
        cls,
        *,
        psi_grid: object,
        j_e: object,
        j_i: object,
        j_photo: Optional[object] = None,
        j_total: Optional[object] = None,
        tau_q: Optional[object] = None,
        psi_eq: Optional[object] = None,
        equilibrium_status: Optional[object] = None,
        solver_status: Optional[object] = None,
        statistical_error: Optional[object] = None,
    ) -> "ChargingLUT":
        psi = np.asarray(psi_grid, dtype=np.float64)
        electron = np.asarray(j_e, dtype=np.float64)
        ion = np.asarray(j_i, dtype=np.float64)
        if psi.ndim != 1:
            raise ValueError("psi_grid must be 1D")
        if electron.shape != ion.shape:
            raise ValueError("j_e and j_i must have the same shape")
        if electron.ndim != 2 or electron.shape[1] != psi.size:
            raise ValueError("j_e and j_i must have shape (node, psi)")
        photo = None if j_photo is None else np.asarray(j_photo, dtype=np.float64)
        total = None if j_total is None else np.asarray(j_total, dtype=np.float64)
        for name, value in [("j_photo", photo), ("j_total", total)]:
            if value is not None and value.shape != electron.shape:
                raise ValueError(f"{name} must have the same shape as j_e")
        status = None if equilibrium_status is None else np.asarray(equilibrium_status, dtype=np.int32)
        if status is not None and status.shape != (electron.shape[0],):
            raise ValueError("equilibrium_status must have shape (node,)")
        solver = None if solver_status is None else np.asarray(solver_status, dtype=np.int32)
        if solver is not None and solver.shape != electron.shape:
            raise ValueError("solver_status must have shape (node, psi)")
        return cls(
            psi_grid=np.ascontiguousarray(psi),
            electron_current_density=np.ascontiguousarray(electron),
            ion_current_density=np.ascontiguousarray(ion),
            photoelectron_current_density=None if photo is None else np.ascontiguousarray(photo),
            total_current_density=None if total is None else np.ascontiguousarray(total),
            tau_q=None if tau_q is None else np.asarray(tau_q, dtype=np.float64),
            psi_eq=None if psi_eq is None else np.asarray(psi_eq, dtype=np.float64),
            equilibrium_status=None if status is None else np.ascontiguousarray(status),
            solver_status=None if solver is None else np.ascontiguousarray(solver),
            statistical_error=None if statistical_error is None else np.asarray(statistical_error, dtype=np.float64),
        )

    @classmethod
    def read(cls, path: Union[str, Path]) -> "ChargingLUT":
        with h5py.File(path, "r") as handle:
            group = handle["charging_lut"]
            return cls.from_arrays(
                psi_grid=np.asarray(group["psi_grid"]),
                j_e=np.asarray(group["j_e"]),
                j_i=np.asarray(group["j_i"]),
                j_photo=_optional(group, "j_photo"),
                j_total=_optional(group, "j_total"),
                tau_q=_optional(group, "tau_Q"),
                psi_eq=_optional(group, "psi_eq"),
                equilibrium_status=_optional(group, "equilibrium_status"),
                solver_status=_optional(group, "solver_status"),
                statistical_error=_optional(group, "statistical_error"),
            )

    def write(self, path: Union[str, Path]) -> None:
        with h5py.File(path, "w") as handle:
            write_product_metadata(handle, schema="drift.charging_lut", product="charging_lut.h5")
            group = handle.create_group("charging_lut")
            group.create_dataset("psi_grid", data=self.psi_grid)
            group.create_dataset("j_e", data=self.electron_current_density)
            group.create_dataset("j_i", data=self.ion_current_density)
            if self.photoelectron_current_density is not None:
                group.create_dataset("j_photo", data=self.photoelectron_current_density)
            if self.total_current_density is not None:
                group.create_dataset("j_total", data=self.total_current_density)
            if self.tau_q is not None:
                group.create_dataset("tau_Q", data=self.tau_q)
            if self.psi_eq is not None:
                group.create_dataset("psi_eq", data=self.psi_eq)
            if self.equilibrium_status is not None:
                group.create_dataset("equilibrium_status", data=self.equilibrium_status)
                from drift.charging.current_balance import equilibrium_summary

                group.attrs["equilibrium_summary_json"] = json.dumps(equilibrium_summary(self.equilibrium_status))
            if self.solver_status is not None:
                group.create_dataset("solver_status", data=self.solver_status)
            if self.statistical_error is not None:
                group.create_dataset("statistical_error", data=self.statistical_error)
            annotate_units(handle, CHARGING_LUT_UNITS)

    @property
    def node_count(self) -> int:
        return int(self.electron_current_density.shape[0])

    def equilibrium_psi(
        self,
        node_index: int,
        radius: float,
        *,
        size_bin: int = 0,
        photoemission_current: Optional[Callable[[np.ndarray], np.ndarray]] = None,
    ) -> float:
        node = int(np.clip(node_index, 0, self.node_count - 1))
        if self.psi_eq is not None and photoemission_current is None:
            return _node_size_value(self.psi_eq, node, size_bin)

        area = np.pi * float(radius) ** 2
        if self.total_current_density is not None:
            current_density = self.total_current_density[node, :]
        else:
            current_density = self.electron_current_density[node, :] + self.ion_current_density[node, :]
            if self.photoelectron_current_density is not None:
                current_density = current_density + self.photoelectron_current_density[node, :]
        current = area * current_density
        if photoemission_current is not None:
            current = current + photoemission_current(self.psi_grid)

        return _equilibrium_psi_from_current(self.psi_grid, current)

    def equilibrium_psi_weighted(
        self,
        node_indices: object,
        weights: object,
        radius: float,
        *,
        size_bin: int = 0,
        photoemission_current: Optional[Callable[[np.ndarray], np.ndarray]] = None,
    ) -> float:
        nodes, normalized = _normalized_node_weights(node_indices, weights, self.node_count)
        if self.psi_eq is not None and photoemission_current is None:
            return _weighted_node_size_value(self.psi_eq, nodes, normalized, size_bin)

        area = np.pi * float(radius) ** 2
        if self.total_current_density is not None:
            current_density = _weighted_rows(self.total_current_density, nodes, normalized)
        else:
            current_density = _weighted_rows(self.electron_current_density, nodes, normalized) + _weighted_rows(
                self.ion_current_density,
                nodes,
                normalized,
            )
            if self.photoelectron_current_density is not None:
                current_density = current_density + _weighted_rows(
                    self.photoelectron_current_density,
                    nodes,
                    normalized,
                )
        current = area * current_density
        if photoemission_current is not None:
            current = current + photoemission_current(self.psi_grid)
        return _equilibrium_psi_from_current(self.psi_grid, current)

    def equilibrium_charge(
        self,
        node_index: int,
        radius: float,
        *,
        size_bin: int = 0,
        photoemission_current: Optional[Callable[[np.ndarray], np.ndarray]] = None,
    ) -> tuple[float, float]:
        psi = self.equilibrium_psi(
            node_index,
            radius,
            size_bin=size_bin,
            photoemission_current=photoemission_current,
        )
        return 4.0 * np.pi * EPSILON_0 * float(radius) * psi, psi

    def equilibrium_charge_weighted(
        self,
        node_indices: object,
        weights: object,
        radius: float,
        *,
        size_bin: int = 0,
        photoemission_current: Optional[Callable[[np.ndarray], np.ndarray]] = None,
    ) -> tuple[float, float]:
        psi = self.equilibrium_psi_weighted(
            node_indices,
            weights,
            radius,
            size_bin=size_bin,
            photoemission_current=photoemission_current,
        )
        return 4.0 * np.pi * EPSILON_0 * float(radius) * psi, psi

    def relaxation_time(self, node_index: int, *, size_bin: int = 0) -> float:
        if self.tau_q is None:
            return 0.0
        node = int(np.clip(node_index, 0, self.node_count - 1))
        return _node_size_value(self.tau_q, node, size_bin)

    def relaxation_time_weighted(self, node_indices: object, weights: object, *, size_bin: int = 0) -> float:
        if self.tau_q is None:
            return 0.0
        nodes, normalized = _normalized_node_weights(node_indices, weights, self.node_count)
        return _weighted_node_size_value(self.tau_q, nodes, normalized, size_bin)


__all__ = ["ChargingLUT", "EPSILON_0", "read_equilibrium_summary"]


def read_equilibrium_summary(path: Union[str, Path]) -> Optional[dict[str, int]]:
    """Node counts per equilibrium status from a charging LUT without loading the current arrays."""
    with h5py.File(path, "r") as handle:
        group = handle.get("charging_lut")
        if group is None:
            return None
        text = group.attrs.get("equilibrium_summary_json")
        if text is not None:
            return json.loads(text if isinstance(text, str) else text.decode())
        if "equilibrium_status" not in group:
            return None
        from drift.charging.current_balance import equilibrium_summary

        return equilibrium_summary(np.asarray(group["equilibrium_status"]))
