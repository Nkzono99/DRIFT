from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Optional, Tuple, Union

import numpy as np

from drift.io.metadata import FIELD_SNAPSHOT_UNITS, annotate_units, write_product_metadata
from drift.surface.geometry import SurfaceMesh

FINBOUND_KIND_CODES: dict[str, int] = {
    "plane_x": 1,
    "plane_y": 2,
    "plane_z": 3,
    "rectangle_x": 4,
    "rectangle_y": 5,
    "rectangle_z": 6,
    "circle_x": 7,
    "circle_y": 8,
    "circle_z": 9,
    "cylinder_x": 10,
    "cylinder_y": 11,
    "cylinder_z": 12,
    "donut_x": 13,
    "donut_y": 14,
    "donut_z": 15,
    "plane_circle_hole_x": 16,
    "plane_circle_hole_y": 17,
    "plane_circle_hole_z": 18,
    "sphere": 19,
    "hyperboloid_z": 20,
    "ellipsoid_z": 21,
    "triangle": 22,
}
FINBOUND_KIND_NAMES: dict[int, str] = {code: name for name, code in FINBOUND_KIND_CODES.items()}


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


def _axis_indices(axis: np.ndarray, values: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if axis.ndim != 1 or axis.size == 0:
        raise ValueError("grid axes must be non-empty 1D arrays")
    coordinate = np.asarray(values, dtype=np.float64)
    if axis.size == 1:
        zeros = np.zeros(coordinate.shape, dtype=np.int64)
        return zeros, zeros, np.zeros(coordinate.shape, dtype=np.float64)

    upper = np.searchsorted(axis, coordinate, side="right")
    upper = np.clip(upper, 1, axis.size - 1).astype(np.int64, copy=False)
    lower = upper - 1
    fraction = (coordinate - axis[lower]) / (axis[upper] - axis[lower])

    below = coordinate <= axis[0]
    above = coordinate >= axis[-1]
    lower = lower.copy()
    upper = upper.copy()
    fraction = fraction.astype(np.float64, copy=True)
    lower[below] = 0
    upper[below] = 0
    fraction[below] = 0.0
    last = axis.size - 1
    lower[above] = last
    upper[above] = last
    fraction[above] = 0.0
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


def _interp3_many(values: np.ndarray, x: np.ndarray, y: np.ndarray, z: np.ndarray, positions: np.ndarray) -> np.ndarray:
    p = np.asarray(positions, dtype=np.float64)
    if p.ndim != 2 or p.shape[1] != 3:
        raise ValueError("positions must have shape (n, 3)")
    i0, i1, tx = _axis_indices(x, p[:, 0])
    j0, j1, ty = _axis_indices(y, p[:, 1])
    k0, k1, tz = _axis_indices(z, p[:, 2])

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
    return np.asarray(c0 * (1.0 - tz) + c1 * tz, dtype=np.float64)


@dataclass(frozen=True)
class FinboundPrimitive:
    kind: str
    tag: int
    params: tuple[float, ...]

    @property
    def kind_code(self) -> int:
        try:
            return FINBOUND_KIND_CODES[self.kind]
        except KeyError as exc:
            raise ValueError(f"unsupported finbound primitive kind: {self.kind!r}") from exc

    def padded_params(self) -> np.ndarray:
        values = list(self.params[:12])
        values.extend([0.0] * (12 - len(values)))
        return np.asarray(values, dtype=np.float64)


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
            finbound_primitives = _read_finbound_primitives(handle)
            return cls.from_arrays(
                x=_dataset(grid, "x"),
                y=_dataset(grid, "y"),
                z=_dataset(grid, "z"),
                phi=_dataset(grid, "phi"),
                electric_x=_dataset(grid, "Ex"),
                electric_y=_dataset(grid, "Ey"),
                electric_z=_dataset(grid, "Ez"),
                magnetic_x=_optional_dataset(grid, "Bx"),
                magnetic_y=_optional_dataset(grid, "By"),
                magnetic_z=_optional_dataset(grid, "Bz"),
                surface=surface,
                space_charge_density=(
                    _optional_dataset(handle["charge"], "space_charge_density")
                    if "charge" in handle
                    else None
                ),
                accumulated_charge_density=(
                    _optional_dataset(handle["charge"], "accumulated_charge_density")
                    if "charge" in handle
                    else None
                ),
                electric_x_offset=grid.attrs.get("Ex_offset", np.zeros(3, dtype=np.float64)),
                electric_y_offset=grid.attrs.get("Ey_offset", np.zeros(3, dtype=np.float64)),
                electric_z_offset=grid.attrs.get("Ez_offset", np.zeros(3, dtype=np.float64)),
                magnetic_x_offset=grid.attrs.get("Bx_offset", np.zeros(3, dtype=np.float64)),
                magnetic_y_offset=grid.attrs.get("By_offset", np.zeros(3, dtype=np.float64)),
                magnetic_z_offset=grid.attrs.get("Bz_offset", np.zeros(3, dtype=np.float64)),
                field_boundary_mode=grid.attrs.get("field_boundary_mode"),
                particle_boundary_mode=grid.attrs.get("particle_boundary_mode"),
                potential_boundary_mode=grid.attrs.get("potential_boundary_mode"),
                periodic_axes=grid.attrs.get("periodic_axes", np.zeros(3, dtype=np.int8)),
                finbound_primitives=finbound_primitives,
            )

    def write(self, path: Union[str, Path]) -> None:
        h5py = _require_h5py()
        with h5py.File(path, "w") as handle:
            write_product_metadata(handle, schema="drift.field_snapshot", product="field_snapshot.h5")
            grid = handle.create_group("grid")
            grid.create_dataset("x", data=self.x)
            grid.create_dataset("y", data=self.y)
            grid.create_dataset("z", data=self.z)
            grid.create_dataset("phi", data=self.phi)
            grid.create_dataset("Ex", data=self.electric_x)
            grid.create_dataset("Ey", data=self.electric_y)
            grid.create_dataset("Ez", data=self.electric_z)
            grid.create_dataset("Bx", data=self.magnetic_x)
            grid.create_dataset("By", data=self.magnetic_y)
            grid.create_dataset("Bz", data=self.magnetic_z)
            grid.attrs["Ex_offset"] = self.electric_x_offset
            grid.attrs["Ey_offset"] = self.electric_y_offset
            grid.attrs["Ez_offset"] = self.electric_z_offset
            grid.attrs["Bx_offset"] = self.magnetic_x_offset
            grid.attrs["By_offset"] = self.magnetic_y_offset
            grid.attrs["Bz_offset"] = self.magnetic_z_offset
            if self.field_boundary_mode is not None:
                grid.attrs["field_boundary_mode"] = self.field_boundary_mode
            if self.particle_boundary_mode is not None:
                grid.attrs["particle_boundary_mode"] = self.particle_boundary_mode
            if self.potential_boundary_mode is not None:
                grid.attrs["potential_boundary_mode"] = self.potential_boundary_mode
            grid.attrs["periodic_axes"] = self.periodic_axes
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
            if self.space_charge_density is not None or self.accumulated_charge_density is not None:
                charge = handle.create_group("charge")
                if self.space_charge_density is not None:
                    charge.create_dataset("space_charge_density", data=self.space_charge_density)
                if self.accumulated_charge_density is not None:
                    charge.create_dataset("accumulated_charge_density", data=self.accumulated_charge_density)
            if self.finbound_primitives:
                geometry = handle.create_group("geometry")
                finbound = geometry.create_group("finbound")
                finbound.create_dataset("primitive_id", data=np.arange(len(self.finbound_primitives), dtype=np.int32))
                finbound.create_dataset(
                    "kind",
                    data=np.asarray([primitive.kind_code for primitive in self.finbound_primitives], dtype=np.int32),
                )
                finbound.create_dataset(
                    "tag",
                    data=np.asarray([primitive.tag for primitive in self.finbound_primitives], dtype=np.int32),
                )
                finbound.create_dataset(
                    "params",
                    data=np.vstack([primitive.padded_params() for primitive in self.finbound_primitives]),
                )
            annotate_units(handle, FIELD_SNAPSHOT_UNITS)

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
        return _interp3(self.phi, self.x, self.y, self.z, p)

    def electric_field_at(self, position: Iterable[float]) -> np.ndarray:
        p = self.wrap_periodic(position)
        return np.array(
            [
                _interp3(
                    self.electric_x,
                    self.x + self.electric_x_offset[0],
                    self.y + self.electric_x_offset[1],
                    self.z + self.electric_x_offset[2],
                    p,
                ),
                _interp3(
                    self.electric_y,
                    self.x + self.electric_y_offset[0],
                    self.y + self.electric_y_offset[1],
                    self.z + self.electric_y_offset[2],
                    p,
                ),
                _interp3(
                    self.electric_z,
                    self.x + self.electric_z_offset[0],
                    self.y + self.electric_z_offset[1],
                    self.z + self.electric_z_offset[2],
                    p,
                ),
            ],
            dtype=np.float64,
        )

    def electric_field_at_many(self, positions: object) -> np.ndarray:
        p = self.wrap_periodic_points(positions)
        return np.column_stack(
            [
                _interp3_many(
                    self.electric_x,
                    self.x + self.electric_x_offset[0],
                    self.y + self.electric_x_offset[1],
                    self.z + self.electric_x_offset[2],
                    p,
                ),
                _interp3_many(
                    self.electric_y,
                    self.x + self.electric_y_offset[0],
                    self.y + self.electric_y_offset[1],
                    self.z + self.electric_y_offset[2],
                    p,
                ),
                _interp3_many(
                    self.electric_z,
                    self.x + self.electric_z_offset[0],
                    self.y + self.electric_z_offset[1],
                    self.z + self.electric_z_offset[2],
                    p,
                ),
            ]
        ).astype(np.float64, copy=False)

    def magnetic_field_at(self, position: Iterable[float]) -> np.ndarray:
        p = self.wrap_periodic(position)
        return np.array(
            [
                _interp3(
                    self.magnetic_x,
                    self.x + self.magnetic_x_offset[0],
                    self.y + self.magnetic_x_offset[1],
                    self.z + self.magnetic_x_offset[2],
                    p,
                ),
                _interp3(
                    self.magnetic_y,
                    self.x + self.magnetic_y_offset[0],
                    self.y + self.magnetic_y_offset[1],
                    self.z + self.magnetic_y_offset[2],
                    p,
                ),
                _interp3(
                    self.magnetic_z,
                    self.x + self.magnetic_z_offset[0],
                    self.y + self.magnetic_z_offset[1],
                    self.z + self.magnetic_z_offset[2],
                    p,
                ),
            ],
            dtype=np.float64,
        )

    def nearest_grid_node_index(self, position: Iterable[float]) -> int:
        p = self.wrap_periodic(position)
        i = int(np.argmin(np.abs(self.x - p[0])))
        j = int(np.argmin(np.abs(self.y - p[1])))
        k = int(np.argmin(np.abs(self.z - p[2])))
        return self.linear_grid_node_index(i, j, k)

    def grid_interpolation_weights(self, position: Iterable[float]) -> tuple[np.ndarray, np.ndarray]:
        p = self.wrap_periodic(position)
        bounds = [
            _axis_index(self.x, float(p[0])),
            _axis_index(self.y, float(p[1])),
            _axis_index(self.z, float(p[2])),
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


def _read_finbound_primitives(handle: object) -> tuple[FinboundPrimitive, ...]:
    if "geometry" not in handle:
        return ()
    geometry = handle["geometry"]
    if "finbound" not in geometry:
        return ()
    finbound = geometry["finbound"]
    if not all(name in finbound for name in ["kind", "tag", "params"]):
        return ()
    kinds = np.asarray(finbound["kind"], dtype=np.int64)
    tags = np.asarray(finbound["tag"], dtype=np.int64)
    params = np.asarray(finbound["params"], dtype=np.float64)
    if params.ndim != 2 or params.shape[1] != 12:
        raise ValueError("/geometry/finbound/params must have shape (primitive, 12)")
    if kinds.shape != tags.shape or kinds.shape != (params.shape[0],):
        raise ValueError("/geometry/finbound kind/tag/params shape mismatch")
    primitives = []
    for kind_code, tag, values in zip(kinds, tags, params):
        try:
            kind = FINBOUND_KIND_NAMES[int(kind_code)]
        except KeyError as exc:
            raise ValueError(f"unsupported finbound primitive kind code: {int(kind_code)}") from exc
        primitives.append(FinboundPrimitive(kind=kind, tag=int(tag), params=tuple(float(value) for value in values)))
    return tuple(primitives)


__all__ = ["FINBOUND_KIND_CODES", "FINBOUND_KIND_NAMES", "FieldSnapshot", "FinboundPrimitive"]
