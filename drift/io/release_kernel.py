from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Union

import numpy as np

from drift.io.distribution_spec import DistributionSpec
from drift.io.release_launch_model import LaunchModelTable
from drift.io.release_kernel_arrays import normalize_assignment
from drift.io.release_kernel_arrays import normalize_direction_spec
from drift.io.release_kernel_arrays import representative_scalar_values
from drift.io.release_kernel_arrays import source_matrix
from drift.io.release_kernel_hdf5 import read_release_kernels
from drift.io.release_kernel_hdf5 import write_release_kernels
from drift.io.release_sampling import LaunchBatch
from drift.io.release_sampling import sample_release_launches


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
    launch_model_id: np.ndarray | None
    launch_models: LaunchModelTable | None
    assignment_face_id: np.ndarray
    assignment_representative_id: np.ndarray
    assignment_rank: np.ndarray
    assignment_weight: np.ndarray
    assignment_distance: np.ndarray
    representative_surface_potential: np.ndarray | None = None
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
        launch_model_id: Optional[object] = None,
        launch_models: LaunchModelTable | None = None,
        diagnostics: Optional[dict[str, object]] = None,
        representative_id: Optional[object] = None,
        representative_face_id: Optional[object] = None,
        representative_velocity: Optional[object] = None,
        representative_charge: Optional[object] = None,
        representative_surface_potential: Optional[object] = None,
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
        positions = source_matrix(source_position, faces.size, name="source_position")
        normals = source_matrix(source_normal, faces.size, name="source_normal")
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
        velocity_value = representative_scalar_values(
            representative_velocity,
            velocity or DistributionSpec.constant(0.0),
            rep_id.size,
            sizes.size,
            positive=True,
        )
        charge_value = representative_scalar_values(
            representative_charge,
            charge or DistributionSpec.constant(0.0),
            rep_id.size,
            sizes.size,
            positive=False,
        )
        potential = None if representative_surface_potential is None else np.asarray(representative_surface_potential, dtype=np.float64)
        if potential is not None and (potential.shape != charge_value.shape or np.any(~np.isfinite(potential))):
            raise ValueError("representative_surface_potential must be finite with shape (nrep, nsize)")
        direction_spec = normalize_direction_spec(direction)
        model_id = None if launch_model_id is None else np.asarray(launch_model_id, dtype=np.int64)
        if model_id is not None and model_id.shape != (faces.size,):
            raise ValueError("launch_model_id must have shape (n_face,)")
        if model_id is not None and launch_models is None:
            raise ValueError("launch_models is required when launch_model_id is provided")
        assign_face, assign_rep, assign_rank, assign_weight, assign_distance = normalize_assignment(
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
            representative_surface_potential=potential,
            representative_charge=np.ascontiguousarray(charge_value),
            direction=direction_spec,
            launch_model_id=None if model_id is None else np.ascontiguousarray(model_id),
            launch_models=launch_models,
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
        return read_release_kernels(path, cls)

    def write(self, path: Union[str, Path]) -> None:
        write_release_kernels(self, path)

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


__all__ = ["DistributionSpec", "LaunchBatch", "ReleaseKernels"]
