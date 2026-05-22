from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Optional, Union

import numpy as np

from drift.io.finbound_primitives import FINBOUND_KIND_CODES, FINBOUND_KIND_NAMES
from drift.io.finbound_primitives import FinboundPrimitive
from drift.io.field_snapshot_hdf5 import read_field_snapshot
from drift.io.field_snapshot_hdf5 import write_field_snapshot
from drift.io.grid_interpolation import axis_index
from drift.io.grid_interpolation import interp3
from drift.io.grid_interpolation import interp3_many
from drift.surface.geometry import SurfaceMesh


@dataclass(frozen=True)
class FieldSnapshot:
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    phi: np.ndarray
    electric_x: np.ndarray
    electric_y: np.ndarray
    electric_z: np.ndarray
    magnetic_x: np.ndarray
    magnetic_y: np.ndarray
    magnetic_z: np.ndarray
    surface: SurfaceMesh
    space_charge_density: Optional[np.ndarray] = None
    accumulated_charge_density: Optional[np.ndarray] = None
    electric_x_offset: np.ndarray = field(default_factory=lambda: np.zeros(3, dtype=np.float64))
    electric_y_offset: np.ndarray = field(default_factory=lambda: np.zeros(3, dtype=np.float64))
    electric_z_offset: np.ndarray = field(default_factory=lambda: np.zeros(3, dtype=np.float64))
    magnetic_x_offset: np.ndarray = field(default_factory=lambda: np.zeros(3, dtype=np.float64))
    magnetic_y_offset: np.ndarray = field(default_factory=lambda: np.zeros(3, dtype=np.float64))
    magnetic_z_offset: np.ndarray = field(default_factory=lambda: np.zeros(3, dtype=np.float64))
    field_boundary_mode: Optional[np.ndarray] = None
    particle_boundary_mode: Optional[np.ndarray] = None
    potential_boundary_mode: Optional[np.ndarray] = None
    periodic_axes: np.ndarray = field(default_factory=lambda: np.zeros(3, dtype=np.int8))
    finbound_primitives: tuple[FinboundPrimitive, ...] = ()

    @classmethod
    def from_arrays(
        cls,
        *,
        x: Iterable[float],
        y: Iterable[float],
        z: Iterable[float],
        phi: object,
        electric_x: object,
        electric_y: object,
        electric_z: object,
        surface: SurfaceMesh,
        magnetic_x: Optional[object] = None,
        magnetic_y: Optional[object] = None,
        magnetic_z: Optional[object] = None,
        space_charge_density: Optional[object] = None,
        accumulated_charge_density: Optional[object] = None,
        electric_x_offset: Optional[object] = None,
        electric_y_offset: Optional[object] = None,
        electric_z_offset: Optional[object] = None,
        magnetic_x_offset: Optional[object] = None,
        magnetic_y_offset: Optional[object] = None,
        magnetic_z_offset: Optional[object] = None,
        field_boundary_mode: Optional[object] = None,
        particle_boundary_mode: Optional[object] = None,
        potential_boundary_mode: Optional[object] = None,
        periodic_axes: Optional[object] = None,
        finbound_primitives: Iterable[FinboundPrimitive] = (),
    ) -> "FieldSnapshot":
        x_array = np.asarray(list(x), dtype=np.float64)
        y_array = np.asarray(list(y), dtype=np.float64)
        z_array = np.asarray(list(z), dtype=np.float64)
        shape = (x_array.size, y_array.size, z_array.size)
        arrays = [
            np.asarray(phi, dtype=np.float64),
            np.asarray(electric_x, dtype=np.float64),
            np.asarray(electric_y, dtype=np.float64),
            np.asarray(electric_z, dtype=np.float64),
        ]
        for name, array in zip(["phi", "Ex", "Ey", "Ez"], arrays):
            if array.shape != shape:
                raise ValueError(f"{name} must have shape {shape}; got {array.shape}")
        magnetic_arrays = []
        for name, values in [
            ("Bx", magnetic_x),
            ("By", magnetic_y),
            ("Bz", magnetic_z),
        ]:
            array = np.zeros(shape, dtype=np.float64) if values is None else np.asarray(values, dtype=np.float64)
            if array.shape != shape:
                raise ValueError(f"{name} must have shape {shape}; got {array.shape}")
            magnetic_arrays.append(np.ascontiguousarray(array))
        charge_arrays = []
        for name, values in [
            ("space_charge_density", space_charge_density),
            ("accumulated_charge_density", accumulated_charge_density),
        ]:
            if values is None:
                charge_arrays.append(None)
                continue
            array = np.asarray(values, dtype=np.float64)
            if array.shape != shape:
                raise ValueError(f"{name} must have shape {shape}; got {array.shape}")
            charge_arrays.append(np.ascontiguousarray(array))
        offsets = []
        for name, values in [
            ("electric_x_offset", electric_x_offset),
            ("electric_y_offset", electric_y_offset),
            ("electric_z_offset", electric_z_offset),
            ("magnetic_x_offset", magnetic_x_offset),
            ("magnetic_y_offset", magnetic_y_offset),
            ("magnetic_z_offset", magnetic_z_offset),
        ]:
            offset = np.zeros(3, dtype=np.float64) if values is None else np.asarray(values, dtype=np.float64)
            if offset.shape != (3,):
                raise ValueError(f"{name} must have shape (3,)")
            offsets.append(np.ascontiguousarray(offset))
        boundary_modes = []
        for name, values in [
            ("field_boundary_mode", field_boundary_mode),
            ("particle_boundary_mode", particle_boundary_mode),
            ("potential_boundary_mode", potential_boundary_mode),
        ]:
            if values is None:
                boundary_modes.append(None)
                continue
            mode = np.asarray(values, dtype=np.int64)
            if mode.shape != (3,):
                raise ValueError(f"{name} must have shape (3,)")
            boundary_modes.append(np.ascontiguousarray(mode))
        periodic = (
            np.zeros(3, dtype=np.int8)
            if periodic_axes is None
            else np.asarray(periodic_axes, dtype=np.int8)
        )
        if periodic.shape != (3,):
            raise ValueError("periodic_axes must have shape (3,)")
        return cls(
            x=np.ascontiguousarray(x_array),
            y=np.ascontiguousarray(y_array),
            z=np.ascontiguousarray(z_array),
            phi=np.ascontiguousarray(arrays[0]),
            electric_x=np.ascontiguousarray(arrays[1]),
            electric_y=np.ascontiguousarray(arrays[2]),
            electric_z=np.ascontiguousarray(arrays[3]),
            magnetic_x=magnetic_arrays[0],
            magnetic_y=magnetic_arrays[1],
            magnetic_z=magnetic_arrays[2],
            surface=surface,
            space_charge_density=charge_arrays[0],
            accumulated_charge_density=charge_arrays[1],
            electric_x_offset=offsets[0],
            electric_y_offset=offsets[1],
            electric_z_offset=offsets[2],
            magnetic_x_offset=offsets[3],
            magnetic_y_offset=offsets[4],
            magnetic_z_offset=offsets[5],
            field_boundary_mode=boundary_modes[0],
            particle_boundary_mode=boundary_modes[1],
            potential_boundary_mode=boundary_modes[2],
            periodic_axes=np.ascontiguousarray(periodic),
            finbound_primitives=tuple(finbound_primitives),
        )

    @classmethod
    def read(cls, path: Union[str, Path]) -> "FieldSnapshot":
        return read_field_snapshot(path, cls)

    def write(self, path: Union[str, Path]) -> None:
        write_field_snapshot(self, path)

    @property
    def shape(self) -> tuple[int, int, int]:
        return self.phi.shape

    @property
    def bounds(self) -> tuple[np.ndarray, np.ndarray]:
        return (
            np.array([self.x[0], self.y[0], self.z[0]], dtype=np.float64),
            np.array([self.x[-1], self.y[-1], self.z[-1]], dtype=np.float64),
        )

    def contains(self, position: Iterable[float]) -> bool:
        p = np.asarray(list(position), dtype=np.float64)
        lower, upper = self.bounds
        return bool(np.all(p >= lower) and np.all(p <= upper))

    def contains_nonperiodic(self, position: Iterable[float]) -> bool:
        p = np.asarray(list(position), dtype=np.float64)
        lower, upper = self.bounds
        periodic = np.asarray(self.periodic_axes, dtype=bool)
        if np.all(periodic):
            return True
        active = ~periodic
        return bool(np.all(p[active] >= lower[active]) and np.all(p[active] <= upper[active]))

    def wrap_periodic(self, position: Iterable[float]) -> np.ndarray:
        p = np.asarray(list(position), dtype=np.float64).copy()
        lower, upper = self.bounds
        span = upper - lower
        periodic = np.asarray(self.periodic_axes, dtype=bool)
        for axis in range(3):
            if periodic[axis] and span[axis] > 0.0:
                p[axis] = lower[axis] + np.mod(p[axis] - lower[axis], span[axis])
        return p

    def wrap_periodic_points(self, positions: object) -> np.ndarray:
        p = np.asarray(positions, dtype=np.float64).copy()
        if p.ndim != 2 or p.shape[1] != 3:
            raise ValueError("positions must have shape (n, 3)")
        lower, upper = self.bounds
        span = upper - lower
        periodic = np.asarray(self.periodic_axes, dtype=bool)
        for axis in range(3):
            if periodic[axis] and span[axis] > 0.0:
                p[:, axis] = lower[axis] + np.mod(p[:, axis] - lower[axis], span[axis])
        return p

    def phi_at(self, position: Iterable[float]) -> float:
        p = self.wrap_periodic(position)
        return interp3(self.phi, self.x, self.y, self.z, p)

    def phi_at_many(self, positions: object) -> np.ndarray:
        p = self.wrap_periodic_points(positions)
        return interp3_many(self.phi, self.x, self.y, self.z, p)

    def electric_field_at(self, position: Iterable[float]) -> np.ndarray:
        return self._vector_field_at(
            position,
            arrays=(self.electric_x, self.electric_y, self.electric_z),
            offsets=(self.electric_x_offset, self.electric_y_offset, self.electric_z_offset),
        )

    def electric_field_at_many(self, positions: object) -> np.ndarray:
        return self._vector_field_at_many(
            positions,
            arrays=(self.electric_x, self.electric_y, self.electric_z),
            offsets=(self.electric_x_offset, self.electric_y_offset, self.electric_z_offset),
        )

    def magnetic_field_at(self, position: Iterable[float]) -> np.ndarray:
        return self._vector_field_at(
            position,
            arrays=(self.magnetic_x, self.magnetic_y, self.magnetic_z),
            offsets=(self.magnetic_x_offset, self.magnetic_y_offset, self.magnetic_z_offset),
        )

    def _vector_field_at(
        self,
        position: Iterable[float],
        *,
        arrays: tuple[np.ndarray, np.ndarray, np.ndarray],
        offsets: tuple[np.ndarray, np.ndarray, np.ndarray],
    ) -> np.ndarray:
        p = self.wrap_periodic(position)
        return np.array(
            [
                interp3(
                    array,
                    self.x + offset[0],
                    self.y + offset[1],
                    self.z + offset[2],
                    p,
                )
                for array, offset in zip(arrays, offsets, strict=True)
            ],
            dtype=np.float64,
        )

    def _vector_field_at_many(
        self,
        positions: object,
        *,
        arrays: tuple[np.ndarray, np.ndarray, np.ndarray],
        offsets: tuple[np.ndarray, np.ndarray, np.ndarray],
    ) -> np.ndarray:
        p = self.wrap_periodic_points(positions)
        return np.column_stack(
            [
                interp3_many(
                    array,
                    self.x + offset[0],
                    self.y + offset[1],
                    self.z + offset[2],
                    p,
                )
                for array, offset in zip(arrays, offsets, strict=True)
            ]
        ).astype(np.float64, copy=False)

    def nearest_grid_node_index(self, position: Iterable[float]) -> int:
        p = self.wrap_periodic(position)
        i = int(np.argmin(np.abs(self.x - p[0])))
        j = int(np.argmin(np.abs(self.y - p[1])))
        k = int(np.argmin(np.abs(self.z - p[2])))
        return self.linear_grid_node_index(i, j, k)

    def grid_interpolation_weights(self, position: Iterable[float]) -> tuple[np.ndarray, np.ndarray]:
        p = self.wrap_periodic(position)
        bounds = [
            axis_index(self.x, float(p[0])),
            axis_index(self.y, float(p[1])),
            axis_index(self.z, float(p[2])),
        ]
        entries: dict[int, float] = {}
        for iz in range(2):
            k = bounds[2][iz]
            wz = bounds[2][2] if iz == 1 else 1.0 - bounds[2][2]
            for iy in range(2):
                j = bounds[1][iy]
                wy = bounds[1][2] if iy == 1 else 1.0 - bounds[1][2]
                for ix in range(2):
                    i = bounds[0][ix]
                    wx = bounds[0][2] if ix == 1 else 1.0 - bounds[0][2]
                    weight = float(wx * wy * wz)
                    if weight == 0.0:
                        continue
                    node = self.linear_grid_node_index(i, j, k)
                    entries[node] = entries.get(node, 0.0) + weight
        if not entries:
            node = self.nearest_grid_node_index(p)
            return np.asarray([node], dtype=np.int64), np.asarray([1.0], dtype=np.float64)
        nodes = np.fromiter(entries.keys(), dtype=np.int64)
        weights = np.fromiter(entries.values(), dtype=np.float64)
        weights = weights / np.sum(weights)
        return nodes, weights

    def linear_grid_node_index(self, i: int, j: int, k: int) -> int:
        nx, ny, _nz = self.shape
        return int(i + j * nx + k * nx * ny)


__all__ = ["FINBOUND_KIND_CODES", "FINBOUND_KIND_NAMES", "FieldSnapshot", "FinboundPrimitive"]
