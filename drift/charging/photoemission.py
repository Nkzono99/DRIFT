from __future__ import annotations

import numpy as np

ELEMENTARY_CHARGE = 1.602176634e-19


def escape_probability(psi: np.ndarray, electron_volt_energy: float) -> np.ndarray:
    psi_array = np.asarray(psi, dtype=np.float64)
    energy = max(float(electron_volt_energy), np.finfo(np.float64).tiny)
    return np.where(psi_array <= 0.0, 1.0, np.exp(-psi_array / energy))


def photoemission_current(
    psi: np.ndarray,
    *,
    radius: float,
    jph0: float,
    cos_solar_incidence: float = 1.0,
    electron_volt_energy: float = 2.0,
) -> np.ndarray:
    illuminated_area = np.pi * float(radius) ** 2
    cosine = max(0.0, float(cos_solar_incidence))
    return (
        ELEMENTARY_CHARGE
        * float(jph0)
        * illuminated_area
        * cosine
        * escape_probability(np.asarray(psi, dtype=np.float64), electron_volt_energy)
    )


__all__ = ["ELEMENTARY_CHARGE", "escape_probability", "photoemission_current"]
