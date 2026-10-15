from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from drift.io.distribution_spec import DistributionSpec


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


def sample_release_launches(
    kernel: object,
    *,
    n_particles: int,
    rng: np.random.Generator,
    dust_density: float,
    source_scale: float = 1.0,
) -> LaunchBatch:
    if n_particles <= 0:
        raise ValueError("n_particles must be positive")

    weights = kernel.source_rate_weights()
    total_rate = float(np.sum(weights) * float(source_scale))
    if total_rate <= 0.0:
        raise ValueError("release kernel has zero total source strength")

    probabilities = np.ravel(weights) / np.sum(weights)
    flat_index = rng.choice(probabilities.size, size=n_particles, p=probabilities)
    face_slot, size_slot = np.unravel_index(flat_index, weights.shape)
    source_face = kernel.face_id[face_slot]
    size_bin = kernel.size_bin[size_slot]
    radius = sample_radius(kernel, size_slot, rng)
    mass = (4.0 / 3.0) * np.pi * radius**3 * float(dust_density)

    centers = kernel.source_position[face_slot]
    normals = kernel.source_normal[face_slot]
    height = kernel.launch_height[face_slot, size_slot]
    position = centers + height[:, None] * normals

    rep_slot = sample_representative_slots(kernel, source_face, rng)
    if getattr(kernel, "launch_models", None) is not None and getattr(kernel, "launch_model_id", None) is not None:
        model_slot = kernel.launch_model_id[face_slot]
        speed = np.asarray(
            [
                kernel.launch_models.sample_speed(int(model), mass=float(particle_mass), rng=rng)
                for model, particle_mass in zip(model_slot, mass)
            ],
            dtype=np.float64,
        )
        direction = np.asarray(
            [
                kernel.launch_models.sample_direction(int(model), normal, rng=rng)
                for model, normal in zip(model_slot, normals)
            ],
            dtype=np.float64,
        )
    else:
        speed = kernel.representative_velocity[rep_slot, size_slot]
        direction = sample_directions(kernel.direction, normals, rng)
    velocity = speed[:, None] * direction
    charge = kernel.representative_charge[rep_slot, size_slot]
    if kernel.representative_surface_potential is not None:
        from drift.io.charging_lut import EPSILON_0
        charge = 4.0 * np.pi * EPSILON_0 * radius * kernel.representative_surface_potential[rep_slot, size_slot]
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


def sample_representative_slots(kernel: object, source_face: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    rep_index = {int(rep): slot for slot, rep in enumerate(kernel.representative_id)}
    slots = np.zeros(source_face.shape, dtype=np.int64)
    for index, face in enumerate(source_face):
        rows = np.where(kernel.assignment_face_id == int(face))[0]
        if rows.size == 0:
            nearest = int(np.argmin(np.abs(kernel.representative_face_id - int(face))))
            slots[index] = nearest
            continue
        weights = np.maximum(kernel.assignment_weight[rows], 0.0)
        if float(np.sum(weights)) <= 0.0:
            row = rows[0]
        else:
            row = int(rng.choice(rows, p=weights / np.sum(weights)))
        slots[index] = rep_index.get(int(kernel.assignment_representative_id[row]), 0)
    return slots


def sample_radius(kernel: object, size_slot: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    if kernel.radius_sampling == "bin_center" or kernel.radius_edges is None:
        return kernel.radius[size_slot]
    lower = kernel.radius_edges[size_slot]
    upper = kernel.radius_edges[size_slot + 1]
    if np.any(lower <= 0.0) or np.any(upper <= lower):
        raise ValueError("radius_edges must be positive and strictly increasing for radius sampling")
    if kernel.radius_sampling == "uniform":
        return rng.uniform(lower, upper)
    if kernel.radius_sampling == "log_uniform":
        return np.exp(rng.uniform(np.log(lower), np.log(upper)))
    raise ValueError(f"unsupported radius_sampling: {kernel.radius_sampling}")


def sample_directions(spec: DistributionSpec, normals: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    normals = unit_vectors(normals)
    if spec.representation == "surface_normal":
        return np.ascontiguousarray(normals, dtype=np.float64)
    if spec.representation == "cone":
        theta_rms = float(spec.attrs.get("theta_rms", 0.0))
        if theta_rms <= 0.0:
            return np.ascontiguousarray(normals, dtype=np.float64)
        theta = np.minimum(rng.rayleigh(theta_rms / np.sqrt(2.0), size=normals.shape[0]), 0.5 * np.pi)
        phi = rng.uniform(0.0, 2.0 * np.pi, size=normals.shape[0])
        return directions_from_angles(normals, theta, phi)
    if spec.representation == "histogram":
        theta, phi = sample_direction_histogram(spec, normals.shape[0], rng)
        return directions_from_angles(normals, theta, phi)
    raise ValueError(f"unsupported launch direction: {spec.representation}")


def unit_vectors(vectors: np.ndarray) -> np.ndarray:
    values = np.asarray(vectors, dtype=np.float64)
    norm = np.linalg.norm(values, axis=1)
    result = np.zeros_like(values, dtype=np.float64)
    valid = norm > 0.0
    result[valid] = values[valid] / norm[valid, None]
    result[~valid] = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    return result


def directions_from_angles(normals: np.ndarray, theta: np.ndarray, phi: np.ndarray) -> np.ndarray:
    u, v = tangent_basis(normals)
    sin_theta = np.sin(theta)
    directions = (
        np.cos(theta)[:, None] * normals
        + sin_theta[:, None] * np.cos(phi)[:, None] * u
        + sin_theta[:, None] * np.sin(phi)[:, None] * v
    )
    return np.ascontiguousarray(unit_vectors(directions), dtype=np.float64)


def tangent_basis(normals: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    reference = np.tile(np.array([1.0, 0.0, 0.0], dtype=np.float64), (normals.shape[0], 1))
    near_x = np.abs(np.sum(normals * reference, axis=1)) > 0.9
    reference[near_x] = np.array([0.0, 1.0, 0.0], dtype=np.float64)
    u = unit_vectors(np.cross(normals, reference))
    v = unit_vectors(np.cross(normals, u))
    return u, v


def sample_direction_histogram(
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


__all__ = [
    "LaunchBatch",
    "directions_from_angles",
    "sample_direction_histogram",
    "sample_directions",
    "sample_radius",
    "sample_release_launches",
    "sample_representative_slots",
    "tangent_basis",
    "unit_vectors",
]
