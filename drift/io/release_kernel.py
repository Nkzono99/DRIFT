from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Union

import h5py
import numpy as np

from drift.io.distribution_spec import DistributionSpec
from drift.io.distribution_spec import decode_hdf5_attr
from drift.io.metadata import RELEASE_KERNEL_UNITS, annotate_units, write_product_metadata
from drift.io.release_sampling import LaunchBatch
from drift.io.release_sampling import sample_release_launches


def _optional(group: object, name: str):
    if name not in group:
        return None
    return np.asarray(group[name])


@dataclass(frozen=True)
class ReleaseKernels:
    face_id: np.ndarray
    source_position: np.ndarray
    source_normal: np.ndarray
    source_area: np.ndarray
    size_bin: np.ndarray
    j_emit: np.ndarray
    source_weight: np.ndarray
    launch_height: np.ndarray
    radius: np.ndarray
    radius_edges: Optional[np.ndarray]
    radius_sampling: str
    representative_id: np.ndarray
    representative_face_id: np.ndarray
    representative_velocity: np.ndarray
    representative_charge: np.ndarray
    direction: DistributionSpec
    assignment_face_id: np.ndarray
    assignment_representative_id: np.ndarray
    assignment_rank: np.ndarray
    assignment_weight: np.ndarray
    assignment_distance: np.ndarray
    diagnostics: dict[str, np.ndarray] = field(default_factory=dict)

    @classmethod
    def from_arrays(
        cls,
        *,
        face_id: object,
        source_position: object,
        source_normal: object,
        source_area: object,
        size_bin: object,
        j_emit: object,
        source_weight: Optional[object] = None,
        launch_height: Optional[object] = None,
        radius: Optional[object] = None,
        radius_edges: Optional[object] = None,
        radius_sampling: str = "bin_center",
        velocity: Optional[DistributionSpec] = None,
        direction: Optional[DistributionSpec] = None,
        charge: Optional[DistributionSpec] = None,
        diagnostics: Optional[dict[str, object]] = None,
        representative_id: Optional[object] = None,
        representative_face_id: Optional[object] = None,
        representative_velocity: Optional[object] = None,
        representative_charge: Optional[object] = None,
        assignment_face_id: Optional[object] = None,
        assignment_representative_id: Optional[object] = None,
        assignment_rank: Optional[object] = None,
        assignment_weight: Optional[object] = None,
        assignment_distance: Optional[object] = None,
    ) -> "ReleaseKernels":
        faces = np.asarray(face_id, dtype=np.int64)
        sizes = np.asarray(size_bin, dtype=np.int64)
        emit = np.asarray(j_emit, dtype=np.float64)
        if emit.shape != (faces.size, sizes.size):
            raise ValueError("J_emit must have shape (n_face, n_size_bin)")
        positions = _source_matrix(source_position, faces.size, name="source_position")
        normals = _source_matrix(source_normal, faces.size, name="source_normal")
        areas = np.asarray(source_area, dtype=np.float64)
        if areas.shape != (faces.size,):
            raise ValueError("source_area must have shape (n_face,)")
        if np.any(~np.isfinite(areas)) or np.any(areas < 0.0):
            raise ValueError("source_area must be finite and non-negative")
        weight = np.ones_like(emit) if source_weight is None else np.asarray(source_weight, dtype=np.float64)
        height = np.zeros_like(emit) if launch_height is None else np.asarray(launch_height, dtype=np.float64)
        if radius is None:
            raise ValueError("radius is required and must have shape (n_size_bin,)")
        radii = np.asarray(radius, dtype=np.float64)
        if radii.shape != (sizes.size,):
            raise ValueError("radius must have shape (n_size_bin,)")
        if np.any(~np.isfinite(radii)) or np.any(radii <= 0.0):
            raise ValueError("radius values must be finite and positive")
        edges = None if radius_edges is None else np.asarray(radius_edges, dtype=np.float64)
        if edges is not None and edges.shape != (sizes.size + 1,):
            raise ValueError("radius_edges must have shape (n_size_bin + 1,)")
        sampling = str(radius_sampling)
        if sampling not in {"bin_center", "uniform", "log_uniform"}:
            raise ValueError("radius_sampling must be 'bin_center', 'uniform', or 'log_uniform'")
        for name, array in [("source_weight", weight), ("launch_height", height)]:
            if array.shape != emit.shape:
                raise ValueError(f"{name} must have shape {emit.shape}")
        rep_id = (
            np.asarray(representative_id, dtype=np.int64)
            if representative_id is not None
            else np.asarray([0], dtype=np.int64)
        )
        rep_face = (
            np.asarray(representative_face_id, dtype=np.int64)
            if representative_face_id is not None
            else np.asarray([int(faces[0]) if faces.size else 0], dtype=np.int64)
        )
        if rep_id.ndim != 1 or rep_face.shape != rep_id.shape:
            raise ValueError("representative_id and representative_face_id must be 1D arrays with the same shape")
        velocity_value = _representative_scalar_values(
            representative_velocity,
            velocity or DistributionSpec.constant(0.0),
            rep_id.size,
            sizes.size,
            positive=True,
        )
        charge_value = _representative_scalar_values(
            representative_charge,
            charge or DistributionSpec.constant(0.0),
            rep_id.size,
            sizes.size,
            positive=False,
        )
        direction_spec = _normalize_direction_spec(direction)
        assign_face, assign_rep, assign_rank, assign_weight, assign_distance = _normalize_assignment(
            faces,
            rep_id,
            rep_face,
            assignment_face_id,
            assignment_representative_id,
            assignment_rank,
            assignment_weight,
            assignment_distance,
        )
        return cls(
            face_id=np.ascontiguousarray(faces),
            source_position=np.ascontiguousarray(positions),
            source_normal=np.ascontiguousarray(normals),
            source_area=np.ascontiguousarray(areas),
            size_bin=np.ascontiguousarray(sizes),
            j_emit=np.ascontiguousarray(emit),
            source_weight=np.ascontiguousarray(weight),
            launch_height=np.ascontiguousarray(height),
            radius=np.ascontiguousarray(radii),
            radius_edges=None if edges is None else np.ascontiguousarray(edges),
            radius_sampling=sampling,
            representative_id=np.ascontiguousarray(rep_id),
            representative_face_id=np.ascontiguousarray(rep_face),
            representative_velocity=np.ascontiguousarray(velocity_value),
            representative_charge=np.ascontiguousarray(charge_value),
            direction=direction_spec,
            assignment_face_id=np.ascontiguousarray(assign_face),
            assignment_representative_id=np.ascontiguousarray(assign_rep),
            assignment_rank=np.ascontiguousarray(assign_rank),
            assignment_weight=np.ascontiguousarray(assign_weight),
            assignment_distance=np.ascontiguousarray(assign_distance),
            diagnostics={
                name: np.asarray(value)
                for name, value in (diagnostics or {}).items()
            },
        )

    @classmethod
    def read(cls, path: Union[str, Path]) -> "ReleaseKernels":
        with h5py.File(path, "r") as handle:
            release = handle["release"]
            representatives = handle["representatives"]
            assignment = handle["assignment"]
            return cls.from_arrays(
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
                representative_charge=np.asarray(representatives["charge"]["value"]),
                direction=DistributionSpec.read(representatives["direction"], default="surface_normal"),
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
            )

    def write(self, path: Union[str, Path]) -> None:
        with h5py.File(path, "w") as handle:
            write_product_metadata(handle, schema="drift.release_kernels", product="release_kernels.h5")
            release = handle.create_group("release")
            release.create_dataset("face_id", data=self.face_id)
            release.create_dataset("source_position", data=self.source_position)
            release.create_dataset("source_normal", data=self.source_normal)
            release.create_dataset("source_area", data=self.source_area)
            release.create_dataset("size_bin", data=self.size_bin)
            release.create_dataset("J_emit", data=self.j_emit)
            release.create_dataset("source_weight", data=self.source_weight)
            release.create_dataset("launch_height", data=self.launch_height)
            release.create_dataset("radius", data=self.radius)
            release.attrs["radius_sampling"] = self.radius_sampling
            if self.radius_edges is not None:
                release.create_dataset("radius_edges", data=self.radius_edges)
            representatives = handle.create_group("representatives")
            representatives.create_dataset("representative_id", data=self.representative_id)
            representatives.create_dataset("face_id", data=self.representative_face_id)
            velocity = representatives.create_group("velocity")
            velocity.attrs["representation"] = "constant_by_representative_size"
            velocity.create_dataset("value", data=self.representative_velocity)
            charge = representatives.create_group("charge")
            charge.attrs["representation"] = "constant_by_representative_size"
            charge.create_dataset("value", data=self.representative_charge)
            direction = representatives.create_group("direction")
            self.direction.write(direction)
            assignment = handle.create_group("assignment")
            assignment.create_dataset("face_id", data=self.assignment_face_id)
            assignment.create_dataset("representative_id", data=self.assignment_representative_id)
            assignment.create_dataset("rank", data=self.assignment_rank)
            assignment.create_dataset("weight", data=self.assignment_weight)
            assignment.create_dataset("distance", data=self.assignment_distance)
            if self.diagnostics:
                diagnostics = release.create_group("diagnostics")
                for name, value in self.diagnostics.items():
                    diagnostics.create_dataset(name, data=value)
            annotate_units(handle, RELEASE_KERNEL_UNITS)

    @property
    def total_source_strength(self) -> float:
        return float(np.sum(self.j_emit * self.source_weight))

    def source_rate_weights(self) -> np.ndarray:
        return self.j_emit * self.source_weight * self.source_area[:, None]

    def total_source_rate(self, *, source_scale: float = 1.0) -> float:
        return float(np.sum(self.source_rate_weights()) * float(source_scale))

    def sample_launches(
        self,
        *,
        n_particles: int,
        rng: np.random.Generator,
        dust_density: float,
        source_scale: float = 1.0,
    ) -> LaunchBatch:
        return sample_release_launches(
            self,
            n_particles=n_particles,
            rng=rng,
            dust_density=dust_density,
            source_scale=source_scale,
        )


def _representative_scalar_values(
    values: Optional[object],
    spec: DistributionSpec,
    nrep: int,
    nsize: int,
    *,
    positive: bool,
) -> np.ndarray:
    if values is not None:
        array = np.asarray(values, dtype=np.float64)
        if array.shape == (nrep, nsize):
            return np.maximum(array, 0.0) if positive else array
        if array.shape == (nsize,):
            tiled = np.tile(array[None, :], (nrep, 1))
            return np.maximum(tiled, 0.0) if positive else tiled
        raise ValueError(f"representative scalar values must have shape ({nrep}, {nsize}) or ({nsize},)")
    value = spec.scalar_mean(positive=positive)
    return np.full((nrep, nsize), value, dtype=np.float64)


def _source_matrix(value: object, nface: int, *, name: str) -> np.ndarray:
    array = np.asarray(value, dtype=np.float64)
    if array.shape != (nface, 3):
        raise ValueError(f"{name} must have shape (n_face, 3)")
    return array


def _normalize_direction_spec(spec: Optional[DistributionSpec]) -> DistributionSpec:
    if spec is None:
        return DistributionSpec(representation="surface_normal", values={}, attrs={})
    if spec.representation == "surface_normal":
        return DistributionSpec(representation="surface_normal", values={}, attrs={})
    if spec.representation == "cone":
        theta_rms = float(spec.attrs.get("theta_rms", 0.0))
        if theta_rms < 0.0:
            raise ValueError("launch direction cone theta_rms must be non-negative")
        return DistributionSpec(representation="cone", values={}, attrs={"theta_rms": theta_rms})
    if spec.representation == "histogram":
        theta_edges = np.asarray(spec.values["theta_bin_edges"], dtype=np.float64)
        phi_edges = np.asarray(spec.values["phi_bin_edges"], dtype=np.float64)
        pdf = np.asarray(spec.values["pdf"], dtype=np.float64)
        if theta_edges.ndim != 1 or phi_edges.ndim != 1:
            raise ValueError("launch direction histogram edges must be 1D")
        if theta_edges.size < 2 or phi_edges.size < 2:
            raise ValueError("launch direction histogram requires at least one theta and phi bin")
        if np.any(np.diff(theta_edges) <= 0.0) or np.any(np.diff(phi_edges) <= 0.0):
            raise ValueError("launch direction histogram edges must be strictly increasing")
        if pdf.shape != (theta_edges.size - 1, phi_edges.size - 1):
            raise ValueError("launch direction histogram pdf must match theta and phi bins")
        if np.any(pdf < 0.0) or float(np.sum(pdf)) <= 0.0:
            raise ValueError("launch direction histogram pdf must be non-negative with positive sum")
        return DistributionSpec(
            representation="histogram",
            values={
                "theta_bin_edges": theta_edges,
                "phi_bin_edges": phi_edges,
                "pdf": pdf,
            },
            attrs={},
        )
    raise ValueError(f"unsupported launch direction: {spec.representation}")


def _normalize_assignment(
    faces: np.ndarray,
    representative_id: np.ndarray,
    representative_face_id: np.ndarray,
    assignment_face_id: Optional[object],
    assignment_representative_id: Optional[object],
    assignment_rank: Optional[object],
    assignment_weight: Optional[object],
    assignment_distance: Optional[object],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    if assignment_face_id is None:
        nearest_rep = np.zeros(faces.size, dtype=np.int64)
        for i, face in enumerate(faces):
            nearest = int(np.argmin(np.abs(representative_face_id - int(face))))
            nearest_rep[i] = representative_id[nearest]
        return (
            np.asarray(faces, dtype=np.int64),
            nearest_rep,
            np.zeros(faces.size, dtype=np.int64),
            np.ones(faces.size, dtype=np.float64),
            np.zeros(faces.size, dtype=np.float64),
        )
    assign_face = np.asarray(assignment_face_id, dtype=np.int64)
    assign_rep = np.asarray(assignment_representative_id, dtype=np.int64)
    if assign_face.shape != assign_rep.shape:
        raise ValueError("assignment face_id and representative_id must have the same shape")
    nrow = assign_face.size
    rank = np.zeros(nrow, dtype=np.int64) if assignment_rank is None else np.asarray(assignment_rank, dtype=np.int64)
    weight = np.ones(nrow, dtype=np.float64) if assignment_weight is None else np.asarray(assignment_weight, dtype=np.float64)
    distance = np.zeros(nrow, dtype=np.float64) if assignment_distance is None else np.asarray(assignment_distance, dtype=np.float64)
    for name, array in [("rank", rank), ("weight", weight), ("distance", distance)]:
        if array.shape != assign_face.shape:
            raise ValueError(f"assignment {name} must have shape {assign_face.shape}")
    valid_reps = set(int(rep) for rep in representative_id)
    missing = sorted({int(rep) for rep in assign_rep} - valid_reps)
    if missing:
        raise ValueError(f"assignment references unknown representative_id: {missing[:3]}")
    return assign_face, assign_rep, rank, weight, distance


__all__ = ["DistributionSpec", "LaunchBatch", "ReleaseKernels"]
