from __future__ import annotations

import numpy as np

from drift.surface.signed_distance import nearest_surface_point


EPSILON_0 = 8.8541878128e-12


def acceleration(
    *,
    electric_field: np.ndarray,
    charge: float,
    mass: float,
    gravity: np.ndarray,
    velocity: np.ndarray | None = None,
    magnetic_field: np.ndarray | None = None,
    electrostatic: bool = True,
    extra_acceleration: np.ndarray | None = None,
) -> np.ndarray:
    if mass <= 0.0:
        raise ValueError("particle mass must be positive")
    result = np.asarray(gravity, dtype=np.float64)
    if electrostatic:
        result = result + (float(charge) / float(mass)) * np.asarray(electric_field, dtype=np.float64)
    if velocity is not None and magnetic_field is not None:
        result = result + (float(charge) / float(mass)) * np.cross(
            np.asarray(velocity, dtype=np.float64),
            np.asarray(magnetic_field, dtype=np.float64),
        )
    if extra_acceleration is not None:
        result = result + np.asarray(extra_acceleration, dtype=np.float64)
    return result


def polarization_acceleration(
    *,
    field: object,
    position: np.ndarray,
    radius: float,
    mass: float,
    factor: float = 1.0,
    step: float | None = None,
) -> np.ndarray:
    if mass <= 0.0:
        raise ValueError("particle mass must be positive")
    if radius <= 0.0 or factor == 0.0:
        return np.zeros(3, dtype=np.float64)
    gradient = electric_energy_density_gradient(field=field, position=position, step=step)
    force = 2.0 * np.pi * EPSILON_0 * float(radius) ** 3 * float(factor) * gradient
    return force / float(mass)


def image_force_acceleration(
    *,
    surface: object,
    position: np.ndarray,
    charge: float,
    mass: float,
    factor: float = 1.0,
    min_distance: float = 0.0,
) -> np.ndarray:
    if mass <= 0.0:
        raise ValueError("particle mass must be positive")
    if charge == 0.0 or factor == 0.0:
        return np.zeros(3, dtype=np.float64)
    proximity = nearest_surface_point(surface, np.asarray(position, dtype=np.float64))
    if proximity is None:
        return np.zeros(3, dtype=np.float64)
    raw_distance = float(proximity.distance)
    distance = max(raw_distance, float(min_distance), np.finfo(np.float64).tiny)
    if raw_distance > 0.0:
        direction = -np.asarray(proximity.vector, dtype=np.float64) / raw_distance
    else:
        normal = np.asarray(proximity.normal, dtype=np.float64)
        norm = float(np.linalg.norm(normal))
        if norm <= 0.0:
            return np.zeros(3, dtype=np.float64)
        direction = -normal / norm
    force_magnitude = float(factor) * float(charge) ** 2 / (16.0 * np.pi * EPSILON_0 * distance**2)
    return direction * (force_magnitude / float(mass))


def ion_drag_acceleration(
    *,
    particle_velocity: np.ndarray,
    radius: float,
    mass: float,
    ion_velocity: np.ndarray,
    ion_density: float,
    ion_mass: float,
    coefficient: float = 1.0,
    thermal_speed: float = 0.0,
) -> np.ndarray:
    if mass <= 0.0:
        raise ValueError("particle mass must be positive")
    if radius <= 0.0 or ion_density <= 0.0 or ion_mass <= 0.0 or coefficient == 0.0:
        return np.zeros(3, dtype=np.float64)
    relative_velocity = np.asarray(ion_velocity, dtype=np.float64) - np.asarray(
        particle_velocity, dtype=np.float64
    )
    speed = float(np.linalg.norm(relative_velocity))
    effective_speed = float(np.sqrt(speed * speed + max(0.0, float(thermal_speed)) ** 2))
    cross_section = np.pi * float(radius) ** 2
    force = (
        float(coefficient)
        * cross_section
        * float(ion_density)
        * float(ion_mass)
        * effective_speed
        * relative_velocity
    )
    return force / float(mass)


def near_surface_acceleration(
    *,
    surface: object,
    position: np.ndarray,
    charge: float,
    mass: float,
    factor: float = 1.0,
    debye_length: float = 0.0,
    cutoff_distance: float = 0.0,
) -> np.ndarray:
    if mass <= 0.0:
        raise ValueError("particle mass must be positive")
    if charge == 0.0 or factor == 0.0:
        return np.zeros(3, dtype=np.float64)
    proximity = nearest_surface_point(surface, np.asarray(position, dtype=np.float64))
    if proximity is None:
        return np.zeros(3, dtype=np.float64)
    distance = float(proximity.distance)
    cutoff = float(cutoff_distance)
    if cutoff > 0.0 and distance > cutoff:
        return np.zeros(3, dtype=np.float64)
    sigma_values = np.asarray(getattr(surface, "surface_charge_density"), dtype=np.float64)
    if proximity.face < 0 or proximity.face >= sigma_values.size:
        return np.zeros(3, dtype=np.float64)
    sigma = float(sigma_values[proximity.face])
    if sigma == 0.0:
        return np.zeros(3, dtype=np.float64)
    normal = np.asarray(proximity.normal, dtype=np.float64)
    norm = float(np.linalg.norm(normal))
    if norm <= 0.0:
        return np.zeros(3, dtype=np.float64)
    normal = normal / norm
    side = float(np.dot(proximity.vector, normal))
    direction = normal if side >= 0.0 else -normal
    screening = 1.0
    if debye_length > 0.0:
        screening = float(np.exp(-distance / float(debye_length)))
    electric_field = float(factor) * sigma * screening * direction / (2.0 * EPSILON_0)
    return float(charge) * electric_field / float(mass)


def electric_energy_density_gradient(
    *,
    field: object,
    position: np.ndarray,
    step: float | None = None,
) -> np.ndarray:
    p = np.asarray(position, dtype=np.float64)
    steps = _finite_difference_steps(field, step)
    gradient = np.zeros(3, dtype=np.float64)
    for axis, delta in enumerate(steps):
        if delta <= 0.0:
            continue
        direction = np.zeros(3, dtype=np.float64)
        direction[axis] = delta
        e_plus = np.asarray(field.electric_field_at(p + direction), dtype=np.float64)
        e_minus = np.asarray(field.electric_field_at(p - direction), dtype=np.float64)
        gradient[axis] = (float(np.dot(e_plus, e_plus)) - float(np.dot(e_minus, e_minus))) / (2.0 * delta)
    return gradient


def _finite_difference_steps(field: object, step: float | None) -> np.ndarray:
    if step is not None and float(step) > 0.0:
        return np.full(3, float(step), dtype=np.float64)
    steps = []
    for name in ("x", "y", "z"):
        axis = np.asarray(getattr(field, name), dtype=np.float64)
        if axis.size >= 2:
            spacing = np.diff(np.unique(axis))
            positive = spacing[spacing > 0.0]
            if positive.size:
                steps.append(0.5 * float(np.min(positive)))
                continue
        steps.append(1.0e-6)
    return np.asarray(steps, dtype=np.float64)


__all__ = [
    "EPSILON_0",
    "acceleration",
    "electric_energy_density_gradient",
    "image_force_acceleration",
    "ion_drag_acceleration",
    "near_surface_acceleration",
    "polarization_acceleration",
]
