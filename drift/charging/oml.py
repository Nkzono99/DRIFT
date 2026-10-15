"""Isotropised drifting Maxwellian OML currents, per dust cross-section."""
from __future__ import annotations

import numpy as np
from numpy.polynomial.legendre import leggauss

_GL_X, _GL_W = leggauss(64)


def maxwell_oml_current_density(*, charge: float, mass: float, density: float,
                               thermal_speed: float, drift_speed: float = 0.0,
                               delta: object = 0.0, psi: object = 0.0) -> np.ndarray:
    """Broadcast Delta and psi in SI; v_t = sqrt(2 k T / m).

    The accessibility and capture thresholds are combined into the lower
    integration limit. Split the remaining interval at the drift peak; discard
    only tails more than ten thermal speeds from it. No spatial-node loop.
    """
    parameters = np.asarray([charge, mass, density, thermal_speed, drift_speed], dtype=float)
    if (not np.all(np.isfinite(parameters)) or charge == 0 or mass <= 0 or density < 0
            or thermal_speed <= 0 or drift_speed < 0):
        raise ValueError("OML requires finite nonzero charge, positive mass/thermal_speed, nonnegative density/drift_speed")
    delta, psi = np.broadcast_arrays(np.asarray(delta, dtype=float), np.asarray(psi, dtype=float))
    if np.any(~np.isfinite(delta)) or np.any(~np.isfinite(psi)):
        raise ValueError("OML delta and psi must be finite")
    scale = 2.0 * charge / (mass * thermal_speed**2)
    barrier = scale * (delta + psi)
    lower = np.sqrt(np.maximum(np.maximum(scale * delta, barrier), 0.0))
    mach = drift_speed / thermal_speed
    upper = mach + 10.0
    lower = np.minimum(np.maximum(lower, max(0.0, mach - 10.0)), upper)
    middle = np.maximum(lower, mach)
    result = np.zeros(delta.shape)
    for left, right in ((lower, middle), (middle, np.full(delta.shape, upper))):
        half = 0.5 * (right - left)
        speed = left[..., None] + half[..., None] * (_GL_X + 1.0)
        if mach == 0.0:
            speed_density_over_speed = 4.0 * speed * np.exp(-speed**2) / np.sqrt(np.pi)
        else:
            speed_density_over_speed = (np.exp(-(speed - mach)**2)
                * (-np.expm1(-4.0 * speed * mach) / mach) / np.sqrt(np.pi))
        integrand = speed_density_over_speed * np.maximum(speed**2 - barrier[..., None], 0.0)
        result += half * np.sum(integrand * _GL_W, axis=-1)
    return charge * density * thermal_speed * result
