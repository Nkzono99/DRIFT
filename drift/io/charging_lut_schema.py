from __future__ import annotations

from pathlib import Path
from typing import Union

import h5py

from drift.io.hdf5_schema_common import require_dataset as _require_dataset
from drift.io.hdf5_schema_common import require_group as _require_group
from drift.io.hdf5_schema_common import validate_product_metadata as _validate_product_metadata


def validate_charging_lut_schema(path: Union[str, Path]) -> None:
    with h5py.File(path, "r") as handle:
        _validate_product_metadata(handle, "drift.charging_lut", "charging_lut.h5")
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
        for name in ["j_photo", "j_total"]:
            if name in group and group[name].shape != j_e.shape:
                raise ValueError(f"/charging_lut/{name} must have the same shape as /charging_lut/j_e")
        for name in ["tau_Q", "psi_eq"]:
            if name in group:
                _require_node_or_node_size(group[name], node_count, f"/charging_lut/{name}")
        if "equilibrium_status" in group and group["equilibrium_status"].shape != (node_count,):
            raise ValueError(f"/charging_lut/equilibrium_status must have shape ({node_count},)")
        if "solver_status" in group and group["solver_status"].shape != j_e.shape:
            raise ValueError("/charging_lut/solver_status must have the same shape as /charging_lut/j_e")
        if "statistical_error" in group and group["statistical_error"].shape != j_e.shape:
            raise ValueError("/charging_lut/statistical_error must have the same shape as /charging_lut/j_e")


def _require_node_or_node_size(dataset: object, node_count: int, path: str) -> None:
    if dataset.ndim == 1 and dataset.shape[0] == node_count:
        return
    if dataset.ndim == 2 and dataset.shape[0] == node_count:
        return
    raise ValueError(f"{path} must have shape (node,) or (node, size_bin)")


__all__ = ["validate_charging_lut_schema"]
