from __future__ import annotations

from pathlib import Path
from typing import Union

import h5py
import numpy as np

from drift.io.hdf5_schema_common import require_dataset as _require_dataset
from drift.io.hdf5_schema_common import require_group as _require_group
from drift.io.hdf5_schema_common import require_rank as _require_rank
from drift.io.hdf5_schema_common import validate_product_metadata as _validate_product_metadata


def validate_field_snapshot_schema(path: Union[str, Path]) -> None:
    with h5py.File(path, "r") as handle:
        _validate_product_metadata(handle, "drift.field_snapshot", "field_snapshot.h5")
        _require_group(handle, "grid")
        grid = handle["grid"]
        for name in ["x", "y", "z", "phi", "Ex", "Ey", "Ez"]:
            _require_dataset(grid, name)
        shape = (grid["x"].shape[0], grid["y"].shape[0], grid["z"].shape[0])
        for name in ["phi", "Ex", "Ey", "Ez"]:
            if grid[name].shape != shape:
                raise ValueError(f"/grid/{name} must have shape {shape}; got {grid[name].shape}")
        magnetic_names = ["Bx", "By", "Bz"]
        present_magnetic = [name in grid for name in magnetic_names]
        if any(present_magnetic) and not all(present_magnetic):
            raise ValueError("/grid/Bx, /grid/By, and /grid/Bz must be present together")
        for name in magnetic_names:
            if name in grid and grid[name].shape != shape:
                raise ValueError(f"/grid/{name} must have shape {shape}; got {grid[name].shape}")
        for name in ["Ex_offset", "Ey_offset", "Ez_offset", "Bx_offset", "By_offset", "Bz_offset", "periodic_axes"]:
            if name in grid.attrs and np.asarray(grid.attrs[name]).shape != (3,):
                raise ValueError(f"/grid attr {name} must have shape (3,)")
        for name in ["field_boundary_mode", "particle_boundary_mode", "potential_boundary_mode"]:
            if name in grid.attrs and np.asarray(grid.attrs[name]).shape != (3,):
                raise ValueError(f"/grid attr {name} must have shape (3,)")

        _require_group(handle, "surface")
        surface = handle["surface"]
        for name in [
            "vertices",
            "faces",
            "face_center",
            "face_area",
            "face_normal",
            "surface_phi",
            "surface_charge_density",
            "illumination_flag",
            "solar_incidence_angle",
        ]:
            _require_dataset(surface, name)
        nface = surface["faces"].shape[0]
        _require_rank(surface["vertices"], 2, "/surface/vertices")
        _require_rank(surface["faces"], 2, "/surface/faces")
        for name in ["face_center", "face_normal"]:
            if surface[name].shape != (nface, 3):
                raise ValueError(f"/surface/{name} must have shape ({nface}, 3); got {surface[name].shape}")
        for name in [
            "face_area",
            "surface_phi",
            "surface_charge_density",
            "illumination_flag",
            "solar_incidence_angle",
        ]:
            if surface[name].shape != (nface,):
                raise ValueError(f"/surface/{name} must have shape ({nface},); got {surface[name].shape}")

        if "charge" in handle:
            charge = handle["charge"]
            for name in ["space_charge_density", "accumulated_charge_density"]:
                if name in charge and charge[name].shape != shape:
                    raise ValueError(f"/charge/{name} must have shape {shape}; got {charge[name].shape}")

        if "geometry" in handle and "finbound" in handle["geometry"]:
            finbound = handle["geometry/finbound"]
            for name in ["kind", "tag", "params"]:
                _require_dataset(finbound, name)
            nprimitive = finbound["kind"].shape[0]
            if finbound["tag"].shape != (nprimitive,):
                raise ValueError("/geometry/finbound/tag must match kind shape")
            if finbound["params"].shape != (nprimitive, 12):
                raise ValueError(
                    f"/geometry/finbound/params must have shape ({nprimitive}, 12); got {finbound['params'].shape}"
                )
            if "primitive_id" in finbound and finbound["primitive_id"].shape != (nprimitive,):
                raise ValueError("/geometry/finbound/primitive_id must match kind shape")


__all__ = ["validate_field_snapshot_schema"]
