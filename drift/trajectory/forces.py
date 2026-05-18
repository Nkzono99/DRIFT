from __future__ import annotations

import numpy as np


EPSILON_0 = 8.8541878128e-12


def acceleration(
    *,
    electric_field: np.ndarray,
    charge: float,
    mass: float,
    gravity: np.ndarray,
    electrostatic: bool = True,
    extra_acceleration: np.ndarray | None = None,
) -> np.ndarray:
    if mass <= 0.0:
        raise ValueError("particle mass must be positive")
    result = np.asarray(gravity, dtype=np.float64)
    if electrostatic:
        result = result + (float(charge) / float(mass)) * np.asarray(electric_field, dtype=np.float64)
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
    "polarization_acceleration",
]
