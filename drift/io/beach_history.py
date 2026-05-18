from __future__ import annotations

import csv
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
            if self.object_name is not None or self.object_type is not None or self.target_flag is not None:
                object_group = handle.create_group("object")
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
                target_mask = np.asarray(self.target_flag, dtype=bool)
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
        return np.isin(self.object_id, object_ids)


def read_beach_output_directory(path: Union[str, Path]) -> BeachChargeHistory:
    try:
        from beach import load_fortran_result
    except ImportError:
        return _read_beach_output_directory_csv(path)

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


def _read_beach_output_directory_csv(path: Union[str, Path]) -> BeachChargeHistory:
    directory = Path(path)
    triangles, elem_idx, mesh_ids, triangle_charge, triangle_phi = _read_triangle_rows(
        directory / "mesh_triangles.csv"
    )
    if triangles.size == 0:
        raise ValueError("BEACH output directory must contain mesh_triangles.csv")
    q_mesh, time, selected = _read_charge_history_rows(
        directory / "charge_history.csv",
        elem_idx,
    )
    if q_mesh is None:
        q_mesh = _read_charge_rows(directory / "charges.csv", elem_idx, triangle_charge)
        time = np.asarray([_summary_batches(directory / "summary.txt")], dtype=np.float64)
        selected = time.astype(np.int64)
    mesh_potential = _read_mesh_potential_rows(directory / "mesh_potential.csv", elem_idx)
    if mesh_potential is not None:
        triangle_phi = mesh_potential
    phi_mesh = np.tile(triangle_phi[None, :], (q_mesh.shape[0], 1))
    object_names, object_types = _read_mesh_sources(directory / "mesh_sources.csv", mesh_ids)
    node_position, connectivity = _triangles_to_unshared_mesh(triangles)
    return BeachChargeHistory.from_arrays(
        time=time,
        node_position=node_position,
        element_connectivity=connectivity,
        element_area=_triangle_area(triangles),
        object_id=mesh_ids,
        q_mesh=q_mesh,
        phi_mesh=phi_mesh,
        object_name=object_names,
        object_type=object_types,
        selected_snapshot_ids=selected,
    )


def _read_csv_rows(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8", newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle)]


def _read_triangle_rows(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    rows = _read_csv_rows(path)
    if not rows:
        return (
            np.empty((0, 3, 3), dtype=np.float64),
            np.empty(0, dtype=np.int64),
            np.empty(0, dtype=np.int64),
            np.empty(0, dtype=np.float64),
            np.empty(0, dtype=np.float64),
        )
    triangles = np.asarray(
        [
            [
                [_float(row, "v0x"), _float(row, "v0y"), _float(row, "v0z")],
                [_float(row, "v1x"), _float(row, "v1y"), _float(row, "v1z")],
                [_float(row, "v2x"), _float(row, "v2y"), _float(row, "v2z")],
            ]
            for row in rows
        ],
        dtype=np.float64,
    )
    elem_idx = np.asarray(
        [int(_float(row, "elem_idx", default=float(i + 1))) for i, row in enumerate(rows)],
        dtype=np.int64,
    )
    mesh_ids = np.asarray(
        [int(_float(row, "mesh_id", default=1.0)) for row in rows],
        dtype=np.int64,
    )
    charge = np.asarray([_float(row, "charge_C", default=0.0) for row in rows], dtype=np.float64)
    phi = np.asarray(
        [
            _float(
                row,
                "phi_mesh",
                "potential_V",
                "mesh_potential_v",
                "surface_phi",
                default=0.0,
            )
            for row in rows
        ],
        dtype=np.float64,
    )
    return triangles, elem_idx, mesh_ids, charge, phi


def _read_charge_history_rows(
    path: Path,
    elem_idx: np.ndarray,
) -> tuple[np.ndarray | None, np.ndarray | None, np.ndarray | None]:
    rows = _read_csv_rows(path)
    if not rows:
        return None, None, None
    elem_to_column = {int(elem): i for i, elem in enumerate(elem_idx)}
    batches: list[int] = []
    for row in rows:
        batch = int(_float(row, "batch", "snapshot", "step", default=0.0))
        if batch not in batches:
            batches.append(batch)
    q_mesh = np.zeros((len(batches), elem_idx.size), dtype=np.float64)
    batch_to_row = {batch: i for i, batch in enumerate(batches)}
    for row in rows:
        elem = int(_float(row, "elem_idx", "element", "element_id", default=0.0))
        if elem not in elem_to_column:
            continue
        batch = int(_float(row, "batch", "snapshot", "step", default=0.0))
        q_mesh[batch_to_row[batch], elem_to_column[elem]] = _float(row, "charge_C", "q_mesh", default=0.0)
    selected = np.asarray(batches, dtype=np.int64)
    return q_mesh, selected.astype(np.float64), selected


def _read_charge_rows(path: Path, elem_idx: np.ndarray, fallback_charge: np.ndarray) -> np.ndarray:
    rows = _read_csv_rows(path)
    if not rows:
        return np.asarray(fallback_charge, dtype=np.float64)[None, :]
    elem_to_column = {int(elem): i for i, elem in enumerate(elem_idx)}
    charges = np.zeros(elem_idx.size, dtype=np.float64)
    for row in rows:
        elem = int(_float(row, "elem_idx", "element", "element_id", default=0.0))
        if elem in elem_to_column:
            charges[elem_to_column[elem]] = _float(row, "charge_C", "q_mesh", default=0.0)
    return charges[None, :]


def _read_mesh_potential_rows(path: Path, elem_idx: np.ndarray) -> np.ndarray | None:
    rows = _read_csv_rows(path)
    if not rows:
        return None
    elem_to_column = {int(elem): i for i, elem in enumerate(elem_idx)}
    potential = np.zeros(elem_idx.size, dtype=np.float64)
    found = False
    for row in rows:
        elem = int(_float(row, "elem_idx", "element", "element_id", default=0.0))
        if elem in elem_to_column:
            potential[elem_to_column[elem]] = _float(
                row,
                "potential_V",
                "phi_mesh",
                "mesh_potential_v",
                "surface_phi",
                default=0.0,
            )
            found = True
    return potential if found else None


def _summary_batches(path: Path) -> float:
    if not path.exists():
        return 0.0
    for line in path.read_text(encoding="utf-8").splitlines():
        key, sep, value = line.partition("=")
        if sep and key.strip() == "batches":
            return float(value.strip())
    return 0.0


def _read_mesh_sources(path: Path, mesh_ids: np.ndarray) -> tuple[Optional[np.ndarray], Optional[np.ndarray]]:
    rows = _read_csv_rows(path)
    if not rows:
        return None, None
    source_ids = [int(_float(row, "mesh_id", default=0.0)) for row in rows]
    max_mesh_id = max(source_ids + [int(np.max(mesh_ids)) if mesh_ids.size else 0])
    object_names = np.asarray([str(i) for i in range(max_mesh_id + 1)], dtype="S128")
    object_types = np.asarray(["" for _ in range(max_mesh_id + 1)], dtype="S64")
    for row, mesh_id in zip(rows, source_ids):
        source_kind = str(row.get("source_kind") or "")
        template_kind = str(row.get("template_kind") or "")
        object_names[mesh_id] = f"{source_kind}:{template_kind}:{mesh_id}"
        object_types[mesh_id] = template_kind
    return object_names, object_types


def _float(row: dict[str, str], *names: str, default: float = 0.0) -> float:
    for name in names:
        value = row.get(name)
        if value not in (None, ""):
            return float(value)
    return float(default)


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
