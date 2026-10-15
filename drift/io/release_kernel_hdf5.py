from __future__ import annotations

from pathlib import Path
from typing import Protocol
from typing import TypeVar
from typing import cast

import h5py
import numpy as np

from drift.io.distribution_spec import DistributionSpec
from drift.io.distribution_spec import decode_hdf5_attr
from drift.io.release_launch_model import LaunchModelTable
from drift.io.metadata import RELEASE_KERNEL_UNITS
from drift.io.metadata import annotate_units
from drift.io.metadata import write_product_metadata


class ReleaseKernelsLike(Protocol):
    face_id: np.ndarray
    source_position: np.ndarray
    source_normal: np.ndarray
    source_area: np.ndarray
    size_bin: np.ndarray
    j_emit: np.ndarray
    source_weight: np.ndarray
    launch_height: np.ndarray
    radius: np.ndarray
    radius_edges: np.ndarray | None
    radius_sampling: str
    representative_id: np.ndarray
    representative_face_id: np.ndarray
    representative_velocity: np.ndarray
    representative_surface_potential: np.ndarray | None
    representative_charge: np.ndarray
    direction: DistributionSpec
    launch_model_id: np.ndarray | None
    launch_models: LaunchModelTable | None
    assignment_face_id: np.ndarray
    assignment_representative_id: np.ndarray
    assignment_rank: np.ndarray
    assignment_weight: np.ndarray
    assignment_distance: np.ndarray
    diagnostics: dict[str, np.ndarray]


ReleaseKernelsT = TypeVar("ReleaseKernelsT")


def read_release_kernels(path: str | Path, kernel_cls: type[ReleaseKernelsT]) -> ReleaseKernelsT:
    with h5py.File(path, "r") as handle:
        release = handle["release"]
        representatives = handle["representatives"]
        assignment = handle["assignment"]
        from_arrays = getattr(kernel_cls, "from_arrays")
        return cast(
            ReleaseKernelsT,
            from_arrays(
                face_id=np.asarray(release["face_id"]),
                source_position=np.asarray(release["source_position"]),
                source_normal=np.asarray(release["source_normal"]),
                source_area=np.asarray(release["source_area"]),
                size_bin=np.asarray(release["size_bin"]),
                j_emit=np.asarray(release["J_emit"]),
                source_weight=np.asarray(release["source_weight"]),
                launch_height=np.asarray(release["launch_height"]),
                radius=np.asarray(release["radius"]),
                radius_edges=_optional(release, "radius_edges"),
                radius_sampling=decode_hdf5_attr(release.attrs.get("radius_sampling"), "bin_center"),
                representative_id=np.asarray(representatives["representative_id"]),
                representative_face_id=np.asarray(representatives["face_id"]),
                representative_velocity=np.asarray(representatives["velocity"]["value"]),
                representative_surface_potential=_optional(representatives["charge"], "surface_potential"),
                representative_charge=np.asarray(representatives["charge"]["value"]),
                direction=DistributionSpec.read(representatives["direction"], default="surface_normal"),
                launch_model_id=_optional(release, "launch_model_id"),
                launch_models=LaunchModelTable.from_hdf5(handle["launch_models"]) if "launch_models" in handle else None,
                assignment_face_id=np.asarray(assignment["face_id"]),
                assignment_representative_id=np.asarray(assignment["representative_id"]),
                assignment_rank=np.asarray(assignment["rank"]),
                assignment_weight=np.asarray(assignment["weight"]),
                assignment_distance=np.asarray(assignment["distance"]),
                diagnostics={
                    name: np.asarray(release["diagnostics"][name])
                    for name in release["diagnostics"].keys()
                }
                if "diagnostics" in release
                else None,
            ),
        )


def write_release_kernels(kernel: ReleaseKernelsLike, path: str | Path) -> None:
    with h5py.File(path, "w") as handle:
        write_product_metadata(handle, schema="drift.release_kernels", product="release_kernels.h5")
        release = handle.create_group("release")
        release.create_dataset("face_id", data=kernel.face_id)
        release.create_dataset("source_position", data=kernel.source_position)
        release.create_dataset("source_normal", data=kernel.source_normal)
        release.create_dataset("source_area", data=kernel.source_area)
        release.create_dataset("size_bin", data=kernel.size_bin)
        release.create_dataset("J_emit", data=kernel.j_emit)
        release.create_dataset("source_weight", data=kernel.source_weight)
        release.create_dataset("launch_height", data=kernel.launch_height)
        release.create_dataset("radius", data=kernel.radius)
        release.attrs["radius_sampling"] = kernel.radius_sampling
        if kernel.radius_edges is not None:
            release.create_dataset("radius_edges", data=kernel.radius_edges)
        if kernel.launch_model_id is not None:
            release.create_dataset("launch_model_id", data=kernel.launch_model_id)
        representatives = handle.create_group("representatives")
        representatives.create_dataset("representative_id", data=kernel.representative_id)
        representatives.create_dataset("face_id", data=kernel.representative_face_id)
        velocity = representatives.create_group("velocity")
        velocity.attrs["representation"] = "constant_by_representative_size"
        velocity.create_dataset("value", data=kernel.representative_velocity)
        charge = representatives.create_group("charge")
        charge.attrs["representation"] = "constant_by_representative_size"
        charge.create_dataset("value", data=kernel.representative_charge)
        if kernel.representative_surface_potential is not None:
            charge.create_dataset("surface_potential", data=kernel.representative_surface_potential)
        direction = representatives.create_group("direction")
        kernel.direction.write(direction)
        if kernel.launch_models is not None:
            kernel.launch_models.write_hdf5(handle.create_group("launch_models"))
        assignment = handle.create_group("assignment")
        assignment.create_dataset("face_id", data=kernel.assignment_face_id)
        assignment.create_dataset("representative_id", data=kernel.assignment_representative_id)
        assignment.create_dataset("rank", data=kernel.assignment_rank)
        assignment.create_dataset("weight", data=kernel.assignment_weight)
        assignment.create_dataset("distance", data=kernel.assignment_distance)
        if kernel.diagnostics:
            diagnostics = release.create_group("diagnostics")
            for name, value in kernel.diagnostics.items():
                diagnostics.create_dataset(name, data=value)
        annotate_units(handle, RELEASE_KERNEL_UNITS)


def _optional(group: object, name: str) -> np.ndarray | None:
    if name not in group:
        return None
    return np.asarray(group[name])


__all__ = ["read_release_kernels", "write_release_kernels"]
