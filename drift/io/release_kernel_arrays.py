from __future__ import annotations

from typing import Optional

import numpy as np

from drift.io.distribution_spec import DistributionSpec


def representative_scalar_values(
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


def source_matrix(value: object, nface: int, *, name: str) -> np.ndarray:
    array = np.asarray(value, dtype=np.float64)
    if array.shape != (nface, 3):
        raise ValueError(f"{name} must have shape (n_face, 3)")
    return array


def normalize_direction_spec(spec: Optional[DistributionSpec]) -> DistributionSpec:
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


def normalize_assignment(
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


__all__ = [
    "normalize_assignment",
    "normalize_direction_spec",
    "representative_scalar_values",
    "source_matrix",
]
