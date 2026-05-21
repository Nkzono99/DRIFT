from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Union

import numpy as np

from drift.io.field_snapshot import FieldSnapshot
from drift.io.metadata import RELEASE_KERNEL_UNITS, annotate_units, write_product_metadata


def _require_h5py():
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required for DRIFT HDF5 products") from exc
    return h5py


def _optional(group: object, name: str):
    if name not in group:
        return None
    return np.asarray(group[name])


def _decode_attr(value: object, default: str) -> str:
    if value is None:
        return default
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


@dataclass(frozen=True)
class DistributionSpec:
    representation: str
    values: dict[str, np.ndarray]
    attrs: dict[str, object]

    @classmethod
    def read(cls, group: object, default: str) -> "DistributionSpec":
        representation = _decode_attr(group.attrs.get("representation"), default)
        values = {name: np.asarray(group[name]) for name in group.keys()}
        attrs = {name: group.attrs[name] for name in group.attrs.keys()}
        return cls(representation=representation, values=values, attrs=attrs)

    def write(self, group: object) -> None:
        group.attrs["representation"] = self.representation
        for name, value in self.attrs.items():
            if name != "representation":
                group.attrs[name] = value
        for name, value in self.values.items():
            group.create_dataset(name, data=value)

    @classmethod
    def constant(cls, value: float) -> "DistributionSpec":
        return cls(
            representation="constant",
            values={"value": np.asarray(value, dtype=np.float64)},
            attrs={},
        )


@dataclass(frozen=True)
class LaunchBatch:
    position: np.ndarray
    velocity: np.ndarray
    charge: np.ndarray
    radius: np.ndarray
    mass: np.ndarray
    weight: np.ndarray
    source_face: np.ndarray
    size_bin: np.ndarray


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
        source_position: Optional[object] = None,
        source_normal: Optional[object] = None,
        source_area: Optional[object] = None,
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
        positions = _source_matrix(source_position, faces.size, default=(0.0, 0.0, 0.0), name="source_position")
        normals = _source_matrix(source_normal, faces.size, default=(0.0, 0.0, 1.0), name="source_normal")
        areas = np.ones(faces.size, dtype=np.float64) if source_area is None else np.asarray(source_area, dtype=np.float64)
        if areas.shape != (faces.size,):
            raise ValueError("source_area must have shape (n_face,)")
        if np.any(areas < 0.0):
            raise ValueError("source_area must be non-negative")
        weight = np.ones_like(emit) if source_weight is None else np.asarray(source_weight, dtype=np.float64)
        height = np.zeros_like(emit) if launch_height is None else np.asarray(launch_height, dtype=np.float64)
        radii = (
            np.asarray(sizes, dtype=np.float64)
            if radius is None
            else np.asarray(radius, dtype=np.float64)
        )
        if radii.shape != (sizes.size,):
            raise ValueError("radius must have shape (n_size_bin,)")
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
        h5py = _require_h5py()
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
                source_weight=_optional(release, "source_weight"),
                launch_height=_optional(release, "launch_height"),
                radius=_optional(release, "radius"),
                radius_edges=_optional(release, "radius_edges"),
                radius_sampling=_decode_attr(release.attrs.get("radius_sampling"), "bin_center"),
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
        h5py = _require_h5py()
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

    def source_rate_weights(self, field: FieldSnapshot | None = None) -> np.ndarray:
        return self.j_emit * self.source_weight * self.source_area[:, None]

    def total_source_rate(self, field: FieldSnapshot | None = None, *, source_scale: float = 1.0) -> float:
        return float(np.sum(self.source_rate_weights(field)) * float(source_scale))

    def sample_launches(
        self,
        field: FieldSnapshot | None = None,
        *,
        n_particles: int,
        rng: np.random.Generator,
        dust_density: float,
        source_scale: float = 1.0,
    ) -> LaunchBatch:
        if n_particles <= 0:
            raise ValueError("n_particles must be positive")

        weights = self.source_rate_weights(field)
        total_rate = float(np.sum(weights) * float(source_scale))
        if total_rate <= 0.0:
            raise ValueError("release kernel has zero total source strength")

        probabilities = np.ravel(weights) / np.sum(weights)
        flat_index = rng.choice(probabilities.size, size=n_particles, p=probabilities)
        face_slot, size_slot = np.unravel_index(flat_index, weights.shape)
        source_face = self.face_id[face_slot]
        size_bin = self.size_bin[size_slot]
        radius = self._sample_radius(size_slot, rng)
        mass = (4.0 / 3.0) * np.pi * radius ** 3 * float(dust_density)

        centers = self.source_position[face_slot]
        normals = self.source_normal[face_slot]
        height = self.launch_height[face_slot, size_slot]
        position = centers + height[:, None] * normals

        rep_slot = self._sample_representative_slots(source_face, rng)
        speed = self.representative_velocity[rep_slot, size_slot]
        direction = self._sample_directions(normals, rng)
        velocity = speed[:, None] * direction
        charge = self.representative_charge[rep_slot, size_slot]
        weight = np.full(n_particles, total_rate / float(n_particles), dtype=np.float64)

        return LaunchBatch(
            position=np.ascontiguousarray(position, dtype=np.float64),
            velocity=np.ascontiguousarray(velocity, dtype=np.float64),
            charge=np.ascontiguousarray(charge, dtype=np.float64),
            radius=np.ascontiguousarray(radius, dtype=np.float64),
            mass=np.ascontiguousarray(mass, dtype=np.float64),
            weight=weight,
            source_face=np.ascontiguousarray(source_face, dtype=np.int64),
            size_bin=np.ascontiguousarray(size_bin, dtype=np.int64),
        )

    def _sample_representative_slots(self, source_face: np.ndarray, rng: np.random.Generator) -> np.ndarray:
        rep_index = {int(rep): slot for slot, rep in enumerate(self.representative_id)}
        slots = np.zeros(source_face.shape, dtype=np.int64)
        for index, face in enumerate(source_face):
            rows = np.where(self.assignment_face_id == int(face))[0]
            if rows.size == 0:
                nearest = int(np.argmin(np.abs(self.representative_face_id - int(face))))
                slots[index] = nearest
                continue
            weights = np.maximum(self.assignment_weight[rows], 0.0)
            if float(np.sum(weights)) <= 0.0:
                row = rows[0]
            else:
                row = int(rng.choice(rows, p=weights / np.sum(weights)))
            slots[index] = rep_index.get(int(self.assignment_representative_id[row]), 0)
        return slots

    def _sample_radius(self, size_slot: np.ndarray, rng: np.random.Generator) -> np.ndarray:
        if self.radius_sampling == "bin_center" or self.radius_edges is None:
            return self.radius[size_slot]
        lower = self.radius_edges[size_slot]
        upper = self.radius_edges[size_slot + 1]
        if np.any(lower <= 0.0) or np.any(upper <= lower):
            raise ValueError("radius_edges must be positive and strictly increasing for radius sampling")
        if self.radius_sampling == "uniform":
            return rng.uniform(lower, upper)
        if self.radius_sampling == "log_uniform":
            return np.exp(rng.uniform(np.log(lower), np.log(upper)))
        raise ValueError(f"unsupported radius_sampling: {self.radius_sampling}")

    def _sample_directions(self, normals: np.ndarray, rng: np.random.Generator) -> np.ndarray:
        normals = _unit_vectors(normals)
        if self.direction.representation == "surface_normal":
            return np.ascontiguousarray(normals, dtype=np.float64)
        if self.direction.representation == "cone":
            theta_rms = float(self.direction.attrs.get("theta_rms", 0.0))
            if theta_rms <= 0.0:
                return np.ascontiguousarray(normals, dtype=np.float64)
            theta = np.minimum(rng.rayleigh(theta_rms / np.sqrt(2.0), size=normals.shape[0]), 0.5 * np.pi)
            phi = rng.uniform(0.0, 2.0 * np.pi, size=normals.shape[0])
            return _directions_from_angles(normals, theta, phi)
        if self.direction.representation == "histogram":
            theta, phi = _sample_direction_histogram(self.direction, normals.shape[0], rng)
            return _directions_from_angles(normals, theta, phi)
        raise ValueError(f"unsupported launch direction: {self.direction.representation}")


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
    if spec.representation == "constant":
        value = float(np.asarray(spec.values.get("value", 0.0)))
        if positive:
            value = max(0.0, value)
        return np.full((nrep, nsize), value, dtype=np.float64)
    if spec.representation == "histogram":
        edges = np.asarray(spec.values["bin_edges"], dtype=np.float64)
        pdf = np.asarray(spec.values["pdf"], dtype=np.float64)
        centers = 0.5 * (edges[:-1] + edges[1:])
        value = float(np.sum(centers * pdf) / max(np.sum(pdf), np.finfo(np.float64).tiny))
        if positive:
            value = max(0.0, value)
        return np.full((nrep, nsize), value, dtype=np.float64)
    if spec.representation in {"normal", "lognormal"}:
        value = float(spec.attrs.get("mean", 0.0))
        if positive:
            value = max(0.0, value)
        return np.full((nrep, nsize), value, dtype=np.float64)
    return np.zeros((nrep, nsize), dtype=np.float64)


def _source_matrix(value: Optional[object], nface: int, *, default: tuple[float, float, float], name: str) -> np.ndarray:
    if value is None:
        return np.tile(np.asarray(default, dtype=np.float64), (nface, 1))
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


def _unit_vectors(vectors: np.ndarray) -> np.ndarray:
    values = np.asarray(vectors, dtype=np.float64)
    norm = np.linalg.norm(values, axis=1)
    result = np.zeros_like(values, dtype=np.float64)
    valid = norm > 0.0
    result[valid] = values[valid] / norm[valid, None]
    result[~valid] = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    return result


def _directions_from_angles(normals: np.ndarray, theta: np.ndarray, phi: np.ndarray) -> np.ndarray:
    u, v = _tangent_basis(normals)
    sin_theta = np.sin(theta)
    directions = (
        np.cos(theta)[:, None] * normals
        + sin_theta[:, None] * np.cos(phi)[:, None] * u
        + sin_theta[:, None] * np.sin(phi)[:, None] * v
    )
    return np.ascontiguousarray(_unit_vectors(directions), dtype=np.float64)


def _tangent_basis(normals: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    reference = np.tile(np.array([1.0, 0.0, 0.0], dtype=np.float64), (normals.shape[0], 1))
    near_x = np.abs(np.sum(normals * reference, axis=1)) > 0.9
    reference[near_x] = np.array([0.0, 1.0, 0.0], dtype=np.float64)
    u = _unit_vectors(np.cross(normals, reference))
    v = _unit_vectors(np.cross(normals, u))
    return u, v


def _sample_direction_histogram(
    spec: DistributionSpec,
    count: int,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray]:
    theta_edges = np.asarray(spec.values["theta_bin_edges"], dtype=np.float64)
    phi_edges = np.asarray(spec.values["phi_bin_edges"], dtype=np.float64)
    pdf = np.asarray(spec.values["pdf"], dtype=np.float64)
    probabilities = np.ravel(pdf) / float(np.sum(pdf))
    flat = rng.choice(probabilities.size, size=count, p=probabilities)
    theta_bin, phi_bin = np.unravel_index(flat, pdf.shape)
    theta = rng.uniform(theta_edges[theta_bin], theta_edges[theta_bin + 1])
    phi = rng.uniform(phi_edges[phi_bin], phi_edges[phi_bin + 1])
    return theta, phi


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
