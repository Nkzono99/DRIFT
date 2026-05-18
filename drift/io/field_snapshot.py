from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Tuple, Union

import numpy as np

from drift.surface.geometry import SurfaceMesh


def _require_h5py():
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required for DRIFT HDF5 products") from exc
    return h5py


def _dataset(group: object, name: str) -> np.ndarray:
    if name not in group:
        raise KeyError(f"missing required dataset: {group.name}/{name}")
    return np.asarray(group[name])


def _optional_dataset(group: object, name: str):
    if name not in group:
        return None
    return np.asarray(group[name])


def _axis_index(axis: np.ndarray, value: float) -> Tuple[int, int, float]:
    if axis.ndim != 1 or axis.size == 0:
        raise ValueError("grid axes must be non-empty 1D arrays")
    if axis.size == 1:
        return 0, 0, 0.0
    if value <= axis[0]:
        return 0, 0, 0.0
    if value >= axis[-1]:
        last = axis.size - 1
        return last, last, 0.0
    upper = int(np.searchsorted(axis, value, side="right"))
    lower = upper - 1
    span = axis[upper] - axis[lower]
    fraction = 0.0 if span == 0.0 else float((value - axis[lower]) / span)
    return lower, upper, fraction


def _interp3(values: np.ndarray, x: np.ndarray, y: np.ndarray, z: np.ndarray, position: np.ndarray) -> float:
    i0, i1, tx = _axis_index(x, float(position[0]))
    j0, j1, ty = _axis_index(y, float(position[1]))
    k0, k1, tz = _axis_index(z, float(position[2]))

    c000 = values[i0, j0, k0]
    c100 = values[i1, j0, k0]
    c010 = values[i0, j1, k0]
    c110 = values[i1, j1, k0]
    c001 = values[i0, j0, k1]
    c101 = values[i1, j0, k1]
    c011 = values[i0, j1, k1]
    c111 = values[i1, j1, k1]

    c00 = c000 * (1.0 - tx) + c100 * tx
    c10 = c010 * (1.0 - tx) + c110 * tx
    c01 = c001 * (1.0 - tx) + c101 * tx
    c11 = c011 * (1.0 - tx) + c111 * tx
    c0 = c00 * (1.0 - ty) + c10 * ty
    c1 = c01 * (1.0 - ty) + c11 * ty
    return float(c0 * (1.0 - tz) + c1 * tz)


@dataclass(frozen=True)
class FieldSnapshot:
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    phi: np.ndarray
    electric_x: np.ndarray
    electric_y: np.ndarray
    electric_z: np.ndarray
    surface: SurfaceMesh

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
        return cls(
            x=np.ascontiguousarray(x_array),
            y=np.ascontiguousarray(y_array),
            z=np.ascontiguousarray(z_array),
            phi=np.ascontiguousarray(arrays[0]),
            electric_x=np.ascontiguousarray(arrays[1]),
            electric_y=np.ascontiguousarray(arrays[2]),
            electric_z=np.ascontiguousarray(arrays[3]),
            surface=surface,
        )

    @classmethod
    def read(cls, path: Union[str, Path]) -> "FieldSnapshot":
        h5py = _require_h5py()
        with h5py.File(path, "r") as handle:
            grid = handle["grid"]
            surface_group = handle["surface"] if "surface" in handle else None
            surface = SurfaceMesh.empty()
            if surface_group is not None and "vertices" in surface_group and "faces" in surface_group:
                surface = SurfaceMesh.from_arrays(
                    vertices=_dataset(surface_group, "vertices"),
                    faces=_dataset(surface_group, "faces"),
                    face_center=_optional_dataset(surface_group, "face_center"),
                    face_area=_optional_dataset(surface_group, "face_area"),
                    face_normal=_optional_dataset(surface_group, "face_normal"),
                    surface_phi=_optional_dataset(surface_group, "surface_phi"),
                    surface_charge_density=_optional_dataset(surface_group, "surface_charge_density"),
                    illumination_flag=_optional_dataset(surface_group, "illumination_flag"),
                    solar_incidence_angle=_optional_dataset(surface_group, "solar_incidence_angle"),
                )
            return cls.from_arrays(
                x=_dataset(grid, "x"),
                y=_dataset(grid, "y"),
                z=_dataset(grid, "z"),
                phi=_dataset(grid, "phi"),
                electric_x=_dataset(grid, "Ex"),
                electric_y=_dataset(grid, "Ey"),
                electric_z=_dataset(grid, "Ez"),
                surface=surface,
            )

    def write(self, path: Union[str, Path]) -> None:
        h5py = _require_h5py()
        with h5py.File(path, "w") as handle:
            grid = handle.create_group("grid")
            grid.create_dataset("x", data=self.x)
            grid.create_dataset("y", data=self.y)
            grid.create_dataset("z", data=self.z)
            grid.create_dataset("phi", data=self.phi)
            grid.create_dataset("Ex", data=self.electric_x)
            grid.create_dataset("Ey", data=self.electric_y)
            grid.create_dataset("Ez", data=self.electric_z)
            surface = handle.create_group("surface")
            surface.create_dataset("vertices", data=self.surface.vertices)
            surface.create_dataset("faces", data=self.surface.faces)
            surface.create_dataset("face_center", data=self.surface.face_center)
            surface.create_dataset("face_area", data=self.surface.face_area)
            surface.create_dataset("face_normal", data=self.surface.face_normal)
            surface.create_dataset("surface_phi", data=self.surface.surface_phi)
            surface.create_dataset("surface_charge_density", data=self.surface.surface_charge_density)
            surface.create_dataset("illumination_flag", data=self.surface.illumination_flag)
            surface.create_dataset("solar_incidence_angle", data=self.surface.solar_incidence_angle)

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

    def phi_at(self, position: Iterable[float]) -> float:
        p = np.asarray(list(position), dtype=np.float64)
        return _interp3(self.phi, self.x, self.y, self.z, p)

    def electric_field_at(self, position: Iterable[float]) -> np.ndarray:
        p = np.asarray(list(position), dtype=np.float64)
        return np.array(
            [
                _interp3(self.electric_x, self.x, self.y, self.z, p),
                _interp3(self.electric_y, self.x, self.y, self.z, p),
                _interp3(self.electric_z, self.x, self.y, self.z, p),
            ],
            dtype=np.float64,
        )

    def nearest_grid_node_index(self, position: Iterable[float]) -> int:
        p = np.asarray(list(position), dtype=np.float64)
        i = int(np.argmin(np.abs(self.x - p[0])))
        j = int(np.argmin(np.abs(self.y - p[1])))
        k = int(np.argmin(np.abs(self.z - p[2])))
        return int(np.ravel_multi_index((i, j, k), self.shape))


__all__ = ["FieldSnapshot"]
