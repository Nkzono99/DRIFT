from __future__ import annotations

from pathlib import Path
from typing import Protocol
from typing import TypeVar
from typing import cast

import h5py
import numpy as np

from drift.io.finbound_primitives import FinboundPrimitive
from drift.io.finbound_primitives import read_finbound_primitives
from drift.io.finbound_primitives import write_finbound_primitives
from drift.io.metadata import FIELD_SNAPSHOT_UNITS
from drift.io.metadata import annotate_units
from drift.io.metadata import write_product_metadata
from drift.surface.geometry import SurfaceMesh


class FieldSnapshotLike(Protocol):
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
    space_charge_density: np.ndarray | None
    accumulated_charge_density: np.ndarray | None
    electric_x_offset: np.ndarray
    electric_y_offset: np.ndarray
    electric_z_offset: np.ndarray
    magnetic_x_offset: np.ndarray
    magnetic_y_offset: np.ndarray
    magnetic_z_offset: np.ndarray
    field_boundary_mode: np.ndarray | None
    particle_boundary_mode: np.ndarray | None
    potential_boundary_mode: np.ndarray | None
    periodic_axes: np.ndarray
    finbound_primitives: tuple[FinboundPrimitive, ...]


FieldSnapshotT = TypeVar("FieldSnapshotT")


def read_field_snapshot(path: str | Path, snapshot_cls: type[FieldSnapshotT]) -> FieldSnapshotT:
    with h5py.File(path, "r") as handle:
        grid = handle["grid"]
        surface_group = handle["surface"]
        surface = SurfaceMesh.from_arrays(
            vertices=_dataset(surface_group, "vertices"),
            faces=_dataset(surface_group, "faces"),
            face_center=_dataset(surface_group, "face_center"),
            face_area=_dataset(surface_group, "face_area"),
            face_normal=_dataset(surface_group, "face_normal"),
            surface_phi=_dataset(surface_group, "surface_phi"),
            surface_charge_density=_dataset(surface_group, "surface_charge_density"),
            illumination_flag=_dataset(surface_group, "illumination_flag"),
            solar_incidence_angle=_dataset(surface_group, "solar_incidence_angle"),
        )
        finbound_primitives = read_finbound_primitives(handle)
        from_arrays = getattr(snapshot_cls, "from_arrays")
        return cast(
            FieldSnapshotT,
            from_arrays(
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
            ),
        )


def write_field_snapshot(snapshot: FieldSnapshotLike, path: str | Path) -> None:
    with h5py.File(path, "w") as handle:
        write_product_metadata(handle, schema="drift.field_snapshot", product="field_snapshot.h5")
        grid = handle.create_group("grid")
        grid.create_dataset("x", data=snapshot.x)
        grid.create_dataset("y", data=snapshot.y)
        grid.create_dataset("z", data=snapshot.z)
        grid.create_dataset("phi", data=snapshot.phi)
        grid.create_dataset("Ex", data=snapshot.electric_x)
        grid.create_dataset("Ey", data=snapshot.electric_y)
        grid.create_dataset("Ez", data=snapshot.electric_z)
        grid.create_dataset("Bx", data=snapshot.magnetic_x)
        grid.create_dataset("By", data=snapshot.magnetic_y)
        grid.create_dataset("Bz", data=snapshot.magnetic_z)
        grid.attrs["Ex_offset"] = snapshot.electric_x_offset
        grid.attrs["Ey_offset"] = snapshot.electric_y_offset
        grid.attrs["Ez_offset"] = snapshot.electric_z_offset
        grid.attrs["Bx_offset"] = snapshot.magnetic_x_offset
        grid.attrs["By_offset"] = snapshot.magnetic_y_offset
        grid.attrs["Bz_offset"] = snapshot.magnetic_z_offset
        if snapshot.field_boundary_mode is not None:
            grid.attrs["field_boundary_mode"] = snapshot.field_boundary_mode
        if snapshot.particle_boundary_mode is not None:
            grid.attrs["particle_boundary_mode"] = snapshot.particle_boundary_mode
        if snapshot.potential_boundary_mode is not None:
            grid.attrs["potential_boundary_mode"] = snapshot.potential_boundary_mode
        grid.attrs["periodic_axes"] = snapshot.periodic_axes
        surface = handle.create_group("surface")
        surface.create_dataset("vertices", data=snapshot.surface.vertices)
        surface.create_dataset("faces", data=snapshot.surface.faces)
        surface.create_dataset("face_center", data=snapshot.surface.face_center)
        surface.create_dataset("face_area", data=snapshot.surface.face_area)
        surface.create_dataset("face_normal", data=snapshot.surface.face_normal)
        surface.create_dataset("surface_phi", data=snapshot.surface.surface_phi)
        surface.create_dataset("surface_charge_density", data=snapshot.surface.surface_charge_density)
        surface.create_dataset("illumination_flag", data=snapshot.surface.illumination_flag)
        surface.create_dataset("solar_incidence_angle", data=snapshot.surface.solar_incidence_angle)
        if snapshot.space_charge_density is not None or snapshot.accumulated_charge_density is not None:
            charge = handle.create_group("charge")
            if snapshot.space_charge_density is not None:
                charge.create_dataset("space_charge_density", data=snapshot.space_charge_density)
            if snapshot.accumulated_charge_density is not None:
                charge.create_dataset("accumulated_charge_density", data=snapshot.accumulated_charge_density)
        write_finbound_primitives(handle, snapshot.finbound_primitives)
        annotate_units(handle, FIELD_SNAPSHOT_UNITS)


def _dataset(group: object, name: str) -> np.ndarray:
    if name not in group:
        raise KeyError(f"missing required dataset: {group.name}/{name}")
    return np.asarray(group[name])


def _optional_dataset(group: object, name: str) -> np.ndarray | None:
    if name not in group:
        return None
    return np.asarray(group[name])


__all__ = ["read_field_snapshot", "write_field_snapshot"]
