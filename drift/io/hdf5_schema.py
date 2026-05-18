from __future__ import annotations

from pathlib import Path
from typing import Union

import numpy as np


def _require_h5py():
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required for DRIFT HDF5 products") from exc
    return h5py


def validate_field_snapshot_schema(path: Union[str, Path]) -> None:
    h5py = _require_h5py()
    with h5py.File(path, "r") as handle:
        _require_group(handle, "grid")
        grid = handle["grid"]
        for name in ["x", "y", "z", "phi", "Ex", "Ey", "Ez"]:
            _require_dataset(grid, name)
        shape = (grid["x"].shape[0], grid["y"].shape[0], grid["z"].shape[0])
        for name in ["phi", "Ex", "Ey", "Ez"]:
            if grid[name].shape != shape:
                raise ValueError(f"/grid/{name} must have shape {shape}; got {grid[name].shape}")
        for name in ["Ex_offset", "Ey_offset", "Ez_offset", "periodic_axes"]:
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
        for name in ["face_area", "surface_phi", "surface_charge_density", "illumination_flag", "solar_incidence_angle"]:
            if surface[name].shape != (nface,):
                raise ValueError(f"/surface/{name} must have shape ({nface},); got {surface[name].shape}")

        if "charge" in handle:
            charge = handle["charge"]
            for name in ["space_charge_density", "accumulated_charge_density"]:
                if name in charge and charge[name].shape != shape:
                    raise ValueError(f"/charge/{name} must have shape {shape}; got {charge[name].shape}")


def validate_charging_lut_schema(path: Union[str, Path]) -> None:
    h5py = _require_h5py()
    with h5py.File(path, "r") as handle:
        _require_group(handle, "charging_lut")
        group = handle["charging_lut"]
        for name in ["psi_grid", "j_e", "j_i"]:
            _require_dataset(group, name)
        psi = group["psi_grid"]
        j_e = group["j_e"]
        j_i = group["j_i"]
        if psi.ndim != 1:
            raise ValueError("/charging_lut/psi_grid must be 1D")
        if j_e.ndim != 2 or j_e.shape[1] != psi.shape[0]:
            raise ValueError("/charging_lut/j_e must have shape (node, psi)")
        if j_i.shape != j_e.shape:
            raise ValueError("/charging_lut/j_i must have the same shape as /charging_lut/j_e")
        node_count = j_e.shape[0]
        for name in ["tau_Q", "psi_eq"]:
            if name in group:
                _require_node_or_node_size(group[name], node_count, f"/charging_lut/{name}")
        if "statistical_error" in group and group["statistical_error"].shape != j_e.shape:
            raise ValueError("/charging_lut/statistical_error must have the same shape as /charging_lut/j_e")


def _require_group(handle: object, name: str) -> None:
    if name not in handle:
        raise KeyError(f"missing required group: /{name}")


def _require_dataset(group: object, name: str) -> None:
    if name not in group:
        raise KeyError(f"missing required dataset: {group.name}/{name}")


def _require_rank(dataset: object, rank: int, path: str) -> None:
    if dataset.ndim != rank:
        raise ValueError(f"{path} must be rank {rank}; got rank {dataset.ndim}")


def _require_node_or_node_size(dataset: object, node_count: int, path: str) -> None:
    if dataset.ndim == 1 and dataset.shape[0] == node_count:
        return
    if dataset.ndim == 2 and dataset.shape[0] == node_count:
        return
    raise ValueError(f"{path} must have shape (node,) or (node, size_bin)")


__all__ = ["validate_charging_lut_schema", "validate_field_snapshot_schema"]
