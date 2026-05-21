from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Union

import numpy as np

from drift.io.metadata import BEACH_CHARGE_HISTORY_UNITS, annotate_units, write_product_metadata


def _require_h5py():
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required for DRIFT HDF5 products") from exc
    return h5py


def _optional(group: object, name: str):
    if group is None or name not in group:
        return None
    return np.asarray(group[name])


def _decode_strings(values: np.ndarray) -> np.ndarray:
    flat = np.asarray(values).reshape(-1)
    decoded = [
        value.decode("utf-8") if isinstance(value, bytes) else str(value)
        for value in flat
    ]
    return np.asarray(decoded, dtype=object).reshape(np.asarray(values).shape)


@dataclass(frozen=True)
class BeachChargeHistory:
    time: np.ndarray
    node_position: np.ndarray
    element_connectivity: np.ndarray
    element_area: np.ndarray
    object_id: np.ndarray
    q_mesh: np.ndarray
    phi_mesh: np.ndarray
    object_metadata_id: Optional[np.ndarray] = None
    object_name: Optional[np.ndarray] = None
    object_type: Optional[np.ndarray] = None
    target_flag: Optional[np.ndarray] = None
    selected_snapshot_ids: Optional[np.ndarray] = None

    @classmethod
    def from_arrays(
        cls,
        *,
        time: object,
        node_position: object,
        element_connectivity: object,
        element_area: object,
        object_id: object,
        q_mesh: object,
        phi_mesh: object,
        object_metadata_id: Optional[object] = None,
        object_name: Optional[object] = None,
        object_type: Optional[object] = None,
        target_flag: Optional[object] = None,
        selected_snapshot_ids: Optional[object] = None,
    ) -> "BeachChargeHistory":
        time_array = np.asarray(time, dtype=np.float64)
        q_array = np.asarray(q_mesh, dtype=np.float64)
        phi_array = np.asarray(phi_mesh, dtype=np.float64)
        area_array = np.asarray(element_area, dtype=np.float64)
        object_array = np.asarray(object_id, dtype=np.int64)
        if q_array.shape != phi_array.shape:
            raise ValueError("q_mesh and phi_mesh must have the same shape")
        if q_array.shape[0] != time_array.size:
            raise ValueError("q_mesh first dimension must match time")
        if q_array.shape[1] != area_array.size or object_array.shape != area_array.shape:
            raise ValueError("mesh element arrays must match q_mesh second dimension")
        return cls(
            time=np.ascontiguousarray(time_array),
            node_position=np.asarray(node_position, dtype=np.float64),
            element_connectivity=np.asarray(element_connectivity, dtype=np.int64),
            element_area=np.ascontiguousarray(area_array),
            object_id=np.ascontiguousarray(object_array),
            q_mesh=np.ascontiguousarray(q_array),
            phi_mesh=np.ascontiguousarray(phi_array),
            object_metadata_id=(
                None if object_metadata_id is None else np.asarray(object_metadata_id, dtype=np.int64)
            ),
            object_name=None if object_name is None else np.asarray(object_name),
            object_type=None if object_type is None else np.asarray(object_type),
            target_flag=None if target_flag is None else np.asarray(target_flag, dtype=np.int8),
            selected_snapshot_ids=None if selected_snapshot_ids is None else np.asarray(selected_snapshot_ids, dtype=np.int64),
        )

    @classmethod
    def read(cls, path: Union[str, Path]) -> "BeachChargeHistory":
        path = Path(path)
        if path.is_dir():
            return read_beach_output_directory(path)
        h5py = _require_h5py()
        with h5py.File(path, "r") as handle:
            mesh = handle["mesh"]
            charge = handle["charge_history"]
            object_group = handle["object"] if "object" in handle else None
            snapshots = handle["snapshots"] if "snapshots" in handle else None
            return cls.from_arrays(
                time=np.asarray(handle["time/t"]),
                node_position=np.asarray(mesh["node_position"]),
                element_connectivity=np.asarray(mesh["element_connectivity"]),
                element_area=np.asarray(mesh["element_area"]),
                object_id=np.asarray(mesh["object_id"]),
                q_mesh=np.asarray(charge["q_mesh"]),
                phi_mesh=np.asarray(charge["phi_mesh"]),
                object_metadata_id=_optional(object_group, "object_id"),
                object_name=_optional(object_group, "object_name"),
                object_type=_optional(object_group, "object_type"),
                target_flag=_optional(object_group, "target_flag"),
                selected_snapshot_ids=_optional(snapshots, "selected_snapshot_ids"),
            )

    def write(self, path: Union[str, Path]) -> None:
        h5py = _require_h5py()
        with h5py.File(path, "w") as handle:
            write_product_metadata(
                handle,
                schema="drift.beach_charge_history",
                product="beach_charge_history.h5",
            )
            time_group = handle.create_group("time")
            time_group.create_dataset("t", data=self.time)
            mesh = handle.create_group("mesh")
            mesh.create_dataset("node_position", data=self.node_position)
            mesh.create_dataset("element_connectivity", data=self.element_connectivity)
            mesh.create_dataset("element_area", data=self.element_area)
            mesh.create_dataset("object_id", data=self.object_id)
            charge = handle.create_group("charge_history")
            charge.create_dataset("q_mesh", data=self.q_mesh)
            charge.create_dataset("phi_mesh", data=self.phi_mesh)
            if (
                self.object_metadata_id is not None
                or self.object_name is not None
                or self.object_type is not None
                or self.target_flag is not None
            ):
                object_group = handle.create_group("object")
                if self.object_metadata_id is not None:
                    object_group.create_dataset("object_id", data=self.object_metadata_id)
                if self.object_name is not None:
                    object_group.create_dataset("object_name", data=self.object_name)
                if self.object_type is not None:
                    object_group.create_dataset("object_type", data=self.object_type)
                if self.target_flag is not None:
                    object_group.create_dataset("target_flag", data=self.target_flag)
            if self.selected_snapshot_ids is not None:
                snapshots = handle.create_group("snapshots")
                snapshots.create_dataset("selected_snapshot_ids", data=self.selected_snapshot_ids)
            annotate_units(handle, BEACH_CHARGE_HISTORY_UNITS)

    def target_mask(
        self,
        *,
        object_id: Optional[int] = None,
        object_name: Optional[str] = None,
        target_mask: Optional[np.ndarray] = None,
    ) -> np.ndarray:
        if target_mask is None:
            if object_id is not None:
                target_mask = self.object_id == int(object_id)
            elif object_name is not None:
                target_mask = self._target_mask_from_name(str(object_name))
            elif self.target_flag is not None:
                target_mask = self._target_mask_from_flag()
            else:
                raise ValueError("object_id, object_name, or target_flag is required")
        mask = np.asarray(target_mask, dtype=bool)
        if mask.shape != self.object_id.shape:
            raise ValueError("target mask must match mesh element count")
        return mask

    def target_charge(
        self,
        *,
        object_id: Optional[int] = None,
        object_name: Optional[str] = None,
        target_mask: Optional[np.ndarray] = None,
    ) -> np.ndarray:
        mask = self.target_mask(
            object_id=object_id,
            object_name=object_name,
            target_mask=target_mask,
        )
        return np.sum(self.q_mesh[:, mask], axis=1)

    def _target_mask_from_name(self, object_name: str) -> np.ndarray:
        if self.object_name is None:
            raise ValueError("object_name metadata is required to select target_object_name")
        names = _decode_strings(np.asarray(self.object_name))
        if names.shape == self.object_id.shape:
            return names == object_name
        if names.ndim != 1:
            raise ValueError("object_name metadata must be one-dimensional or per element")
        object_ids = np.where(names == object_name)[0]
        if object_ids.size == 0:
            raise ValueError(f"target object name {object_name!r} was not found")
        if self.object_metadata_id is not None:
            metadata_ids = np.asarray(self.object_metadata_id, dtype=np.int64)
            if metadata_ids.shape != names.shape:
                raise ValueError("object_id metadata must match object_name metadata")
            object_ids = metadata_ids[object_ids]
        return np.isin(self.object_id, object_ids)

    def _target_mask_from_flag(self) -> np.ndarray:
        flags = np.asarray(self.target_flag, dtype=bool)
        if flags.shape == self.object_id.shape:
            return flags
        if flags.ndim != 1:
            raise ValueError("target_flag metadata must be one-dimensional or per element")
        if self.object_metadata_id is None:
            raise ValueError("object_id metadata is required when target_flag is per object")
        metadata_ids = np.asarray(self.object_metadata_id, dtype=np.int64)
        if metadata_ids.shape != flags.shape:
            raise ValueError("object_id metadata must match target_flag metadata")
        return np.isin(self.object_id, metadata_ids[flags])


def read_beach_output_directory(path: Union[str, Path]) -> BeachChargeHistory:
    from beach import load_fortran_result

    result = load_fortran_result(path)
    if result.triangles is None:
        raise ValueError("BEACH output directory must contain mesh_triangles.csv")
    if result.history is not None and result.history.has_data:
        q_mesh = result.history.as_array().T
        time = result.history.batch_indices.astype(np.float64)
        selected = result.history.batch_indices
    else:
        q_mesh = result.charges[None, :]
        time = np.asarray([float(result.batches)], dtype=np.float64)
        selected = np.asarray([int(result.batches)], dtype=np.int64)
    object_id = (
        np.ones(result.mesh_nelem, dtype=np.int64)
        if result.mesh_ids is None
        else np.asarray(result.mesh_ids, dtype=np.int64)
    )
    node_position, connectivity = _triangles_to_unshared_mesh(result.triangles)
    object_names = None
    object_types = None
    if result.mesh_sources:
        max_mesh_id = max(int(mid) for mid in result.mesh_sources)
        object_names = np.asarray([str(i) for i in range(max_mesh_id + 1)], dtype="S128")
        object_types = np.asarray(["" for _ in range(max_mesh_id + 1)], dtype="S64")
        for mesh_id, source in result.mesh_sources.items():
            object_names[int(mesh_id)] = f"{source.source_kind}:{source.template_kind}:{mesh_id}"
            object_types[int(mesh_id)] = source.template_kind
    phi_mesh = np.zeros_like(q_mesh, dtype=np.float64)
    if result.mesh_potential_v is not None:
        phi_mesh = np.tile(
            np.asarray(result.mesh_potential_v, dtype=np.float64)[None, :],
            (q_mesh.shape[0], 1),
        )
    return BeachChargeHistory.from_arrays(
        time=time,
        node_position=node_position,
        element_connectivity=connectivity,
        element_area=_triangle_area(result.triangles),
        object_id=object_id,
        q_mesh=q_mesh,
        phi_mesh=phi_mesh,
        object_name=object_names,
        object_type=object_types,
        selected_snapshot_ids=selected,
    )


def _triangles_to_unshared_mesh(triangles: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    tri = np.asarray(triangles, dtype=np.float64)
    nodes = tri.reshape(-1, 3)
    connectivity = np.arange(nodes.shape[0], dtype=np.int64).reshape(-1, 3)
    return nodes, connectivity


def _triangle_area(triangles: np.ndarray) -> np.ndarray:
    tri = np.asarray(triangles, dtype=np.float64)
    normal = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    return 0.5 * np.linalg.norm(normal, axis=1)


__all__ = ["BeachChargeHistory", "read_beach_output_directory"]
