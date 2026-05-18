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
class ReleaseKernel:
    face_id: np.ndarray
    size_bin: np.ndarray
    j_emit: np.ndarray
    source_weight: np.ndarray
    launch_height: np.ndarray
    radius: np.ndarray
    radius_edges: Optional[np.ndarray]
    radius_sampling: str
    velocity: DistributionSpec
    direction: DistributionSpec
    charge: DistributionSpec
    diagnostics: dict[str, np.ndarray] = field(default_factory=dict)

    @classmethod
    def from_arrays(
        cls,
        *,
        face_id: object,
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
    ) -> "ReleaseKernel":
        faces = np.asarray(face_id, dtype=np.int64)
        sizes = np.asarray(size_bin, dtype=np.int64)
        emit = np.asarray(j_emit, dtype=np.float64)
        if emit.shape != (faces.size, sizes.size):
            raise ValueError("J_emit must have shape (n_face, n_size_bin)")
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
        return cls(
            face_id=np.ascontiguousarray(faces),
            size_bin=np.ascontiguousarray(sizes),
            j_emit=np.ascontiguousarray(emit),
            source_weight=np.ascontiguousarray(weight),
            launch_height=np.ascontiguousarray(height),
            radius=np.ascontiguousarray(radii),
            radius_edges=None if edges is None else np.ascontiguousarray(edges),
            radius_sampling=sampling,
            velocity=velocity or DistributionSpec.constant(0.0),
            direction=direction or DistributionSpec(representation="surface_normal", values={}, attrs={}),
            charge=charge or DistributionSpec.constant(0.0),
            diagnostics={
                name: np.asarray(value)
                for name, value in (diagnostics or {}).items()
            },
        )

    @classmethod
    def read(cls, path: Union[str, Path]) -> "ReleaseKernel":
        h5py = _require_h5py()
        with h5py.File(path, "r") as handle:
            release = handle["release"]
            return cls.from_arrays(
                face_id=np.asarray(release["face_id"]),
                size_bin=np.asarray(release["size_bin"]),
                j_emit=np.asarray(release["J_emit"]),
                source_weight=_optional(release, "source_weight"),
                launch_height=_optional(release, "launch_height"),
                radius=_optional(release, "radius"),
                radius_edges=_optional(release, "radius_edges"),
                radius_sampling=_decode_attr(release.attrs.get("radius_sampling"), "bin_center"),
                velocity=DistributionSpec.read(release["velocity"], "constant"),
                direction=DistributionSpec.read(release["direction"], "surface_normal"),
                charge=DistributionSpec.read(release["charge"], "constant"),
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
            write_product_metadata(handle, schema="drift.release_kernel", product="release_kernel.h5")
            release = handle.create_group("release")
            release.create_dataset("face_id", data=self.face_id)
            release.create_dataset("size_bin", data=self.size_bin)
            release.create_dataset("J_emit", data=self.j_emit)
            release.create_dataset("source_weight", data=self.source_weight)
            release.create_dataset("launch_height", data=self.launch_height)
            release.create_dataset("radius", data=self.radius)
            release.attrs["radius_sampling"] = self.radius_sampling
            if self.radius_edges is not None:
                release.create_dataset("radius_edges", data=self.radius_edges)
            self.velocity.write(release.create_group("velocity"))
            self.direction.write(release.create_group("direction"))
            self.charge.write(release.create_group("charge"))
            if self.diagnostics:
                diagnostics = release.create_group("diagnostics")
                for name, value in self.diagnostics.items():
                    diagnostics.create_dataset(name, data=value)
            annotate_units(handle, RELEASE_KERNEL_UNITS)

    @property
    def total_source_strength(self) -> float:
        return float(np.sum(self.j_emit * self.source_weight))

    def source_rate_weights(self, field: FieldSnapshot) -> np.ndarray:
        if field.surface.nfaces == 0:
            raise ValueError("field_snapshot surface is required for release source rates")
        face_area = field.surface.face_area[self.face_id]
        return self.j_emit * self.source_weight * face_area[:, None]

    def total_source_rate(self, field: FieldSnapshot, *, source_scale: float = 1.0) -> float:
        return float(np.sum(self.source_rate_weights(field)) * float(source_scale))

    def sample_launches(
        self,
        field: FieldSnapshot,
        *,
        n_particles: int,
        rng: np.random.Generator,
        dust_density: float,
        source_scale: float = 1.0,
    ) -> LaunchBatch:
        if n_particles <= 0:
            raise ValueError("n_particles must be positive")
        if field.surface.nfaces == 0:
            raise ValueError("field_snapshot surface is required for release sampling")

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

        centers = field.surface.face_center[source_face]
        normals = field.surface.face_normal[source_face]
        height = self.launch_height[face_slot, size_slot]
        position = centers + height[:, None] * normals

        speed = _sample_scalar_distribution(self.velocity, rng, n_particles, positive=True)
        direction = _sample_direction_distribution(self.direction, normals, rng)
        velocity = speed[:, None] * direction
        charge = _sample_scalar_distribution(self.charge, rng, n_particles, positive=False)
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


def _sample_scalar_distribution(
    spec: DistributionSpec,
    rng: np.random.Generator,
    count: int,
    *,
    positive: bool,
) -> np.ndarray:
    rep = spec.representation
    if rep == "constant":
        value = float(np.asarray(spec.values.get("value", 0.0)))
        return np.full(count, max(0.0, value) if positive else value, dtype=np.float64)
    if rep == "histogram":
        edges = np.asarray(spec.values["bin_edges"], dtype=np.float64)
        pdf = np.asarray(spec.values["pdf"], dtype=np.float64)
        probabilities = pdf / np.sum(pdf)
        bins = rng.choice(pdf.size, size=count, p=probabilities)
        samples = rng.uniform(edges[bins], edges[bins + 1])
        return np.maximum(samples, 0.0) if positive else samples
    if rep == "lognormal":
        mean = float(spec.attrs.get("mean", 1.0))
        sigma_ln = float(spec.attrs.get("sigma_ln", 0.0))
        if sigma_ln == 0.0:
            return np.full(count, max(0.0, mean), dtype=np.float64)
        mu = np.log(max(mean, np.finfo(np.float64).tiny)) - 0.5 * sigma_ln ** 2
        return rng.lognormal(mean=mu, sigma=sigma_ln, size=count)
    if rep == "normal":
        mean = float(spec.attrs.get("mean", 0.0))
        std = float(spec.attrs.get("std", 0.0))
        samples = rng.normal(mean, std, size=count)
        return np.maximum(samples, 0.0) if positive else samples
    raise ValueError(f"unsupported scalar distribution: {rep}")


def _sample_direction_distribution(
    spec: DistributionSpec,
    normals: np.ndarray,
    rng: np.random.Generator,
) -> np.ndarray:
    if spec.representation == "surface_normal":
        return np.ascontiguousarray(normals, dtype=np.float64)
    if spec.representation == "cone":
        theta_rms = float(spec.attrs.get("theta_rms", 0.0))
        if theta_rms <= 0.0:
            return np.ascontiguousarray(normals, dtype=np.float64)
        return _sample_cone(normals, theta_rms, rng)
    if spec.representation == "histogram":
        theta_edges = np.asarray(spec.values["theta_bin_edges"], dtype=np.float64)
        phi_edges = np.asarray(spec.values["phi_bin_edges"], dtype=np.float64)
        pdf = np.asarray(spec.values["pdf"], dtype=np.float64)
        return _sample_direction_histogram(normals, theta_edges, phi_edges, pdf, rng)
    raise ValueError(f"unsupported direction distribution: {spec.representation}")


def _sample_cone(normals: np.ndarray, theta_rms: float, rng: np.random.Generator) -> np.ndarray:
    directions = np.zeros_like(normals)
    for i, normal in enumerate(normals):
        n = normal / max(np.linalg.norm(normal), np.finfo(np.float64).tiny)
        helper = np.array([1.0, 0.0, 0.0])
        if abs(float(np.dot(helper, n))) > 0.9:
            helper = np.array([0.0, 1.0, 0.0])
        tangent1 = np.cross(n, helper)
        tangent1 /= np.linalg.norm(tangent1)
        tangent2 = np.cross(n, tangent1)
        theta = abs(rng.normal(0.0, theta_rms))
        phi = rng.uniform(0.0, 2.0 * np.pi)
        direction = np.cos(theta) * n + np.sin(theta) * (np.cos(phi) * tangent1 + np.sin(phi) * tangent2)
        directions[i] = direction / np.linalg.norm(direction)
    return directions


def _sample_direction_histogram(
    normals: np.ndarray,
    theta_edges: np.ndarray,
    phi_edges: np.ndarray,
    pdf: np.ndarray,
    rng: np.random.Generator,
) -> np.ndarray:
    if theta_edges.ndim != 1 or phi_edges.ndim != 1:
        raise ValueError("direction histogram bin edges must be 1D")
    expected_shape = (theta_edges.size - 1, phi_edges.size - 1)
    if pdf.shape != expected_shape:
        raise ValueError(f"direction histogram pdf must have shape {expected_shape}")
    probabilities = np.ravel(pdf) / np.sum(pdf)
    flat = rng.choice(probabilities.size, size=normals.shape[0], p=probabilities)
    theta_bin, phi_bin = np.unravel_index(flat, expected_shape)
    theta = rng.uniform(theta_edges[theta_bin], theta_edges[theta_bin + 1])
    phi = rng.uniform(phi_edges[phi_bin], phi_edges[phi_bin + 1])

    directions = np.zeros_like(normals)
    for i, normal in enumerate(normals):
        n = normal / max(np.linalg.norm(normal), np.finfo(np.float64).tiny)
        helper = np.array([1.0, 0.0, 0.0])
        if abs(float(np.dot(helper, n))) > 0.9:
            helper = np.array([0.0, 1.0, 0.0])
        tangent1 = np.cross(n, helper)
        tangent1 /= np.linalg.norm(tangent1)
        tangent2 = np.cross(n, tangent1)
        direction = (
            np.cos(theta[i]) * n
            + np.sin(theta[i]) * (np.cos(phi[i]) * tangent1 + np.sin(phi[i]) * tangent2)
        )
        directions[i] = direction / np.linalg.norm(direction)
    return directions


__all__ = ["DistributionSpec", "LaunchBatch", "ReleaseKernel"]
