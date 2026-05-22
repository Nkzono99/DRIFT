from __future__ import annotations

from pathlib import Path
from typing import Union

import h5py

from drift.io.hdf5_schema_common import require_dataset as _require_dataset
from drift.io.hdf5_schema_common import require_group as _require_group
from drift.io.hdf5_schema_common import require_rank as _require_rank
from drift.io.hdf5_schema_common import validate_product_metadata as _validate_product_metadata


def validate_beach_charge_history_schema(path: Union[str, Path]) -> None:
    with h5py.File(path, "r") as handle:
        _validate_product_metadata(handle, "drift.beach_charge_history", "beach_charge_history.h5")
        _require_group(handle, "time")
        _require_group(handle, "mesh")
        _require_group(handle, "charge_history")

        time = handle["time"]
        mesh = handle["mesh"]
        charge = handle["charge_history"]
        _require_dataset(time, "t")
        for name in ["node_position", "element_connectivity", "element_area", "object_id"]:
            _require_dataset(mesh, name)
        for name in ["q_mesh", "phi_mesh"]:
            _require_dataset(charge, name)

        _require_rank(time["t"], 1, "/time/t")
        _require_rank(mesh["node_position"], 2, "/mesh/node_position")
        _require_rank(mesh["element_connectivity"], 2, "/mesh/element_connectivity")
        _require_rank(mesh["element_area"], 1, "/mesh/element_area")
        _require_rank(mesh["object_id"], 1, "/mesh/object_id")
        if mesh["node_position"].shape[1] != 3:
            raise ValueError("/mesh/node_position must have shape (node, 3)")
        nelem = mesh["element_area"].shape[0]
        if mesh["element_connectivity"].shape[0] != nelem:
            raise ValueError("/mesh/element_connectivity first dimension must match /mesh/element_area")
        if mesh["object_id"].shape != (nelem,):
            raise ValueError(f"/mesh/object_id must have shape ({nelem},); got {mesh['object_id'].shape}")
        expected_charge_shape = (time["t"].shape[0], nelem)
        for name in ["q_mesh", "phi_mesh"]:
            if charge[name].shape != expected_charge_shape:
                raise ValueError(
                    f"/charge_history/{name} must have shape {expected_charge_shape}; got {charge[name].shape}"
                )

        if "object" in handle:
            _validate_beach_object_metadata(handle["object"], nelem)
        if "snapshots" in handle:
            snapshots = handle["snapshots"]
            _require_dataset(snapshots, "selected_snapshot_ids")
            _require_rank(snapshots["selected_snapshot_ids"], 1, "/snapshots/selected_snapshot_ids")


def _validate_beach_object_metadata(group: object, nelem: int) -> None:
    for name in ["object_id", "object_name", "object_type", "target_flag"]:
        if name not in group:
            continue
        _require_rank(group[name], 1, f"/object/{name}")
    if "target_flag" in group:
        allowed_target_shapes = {(nelem,)}
        if "object_id" in group:
            allowed_target_shapes.add(group["object_id"].shape)
        if group["target_flag"].shape not in allowed_target_shapes:
            raise ValueError("/object/target_flag must be per element or match /object/object_id")


__all__ = ["validate_beach_charge_history_schema"]
