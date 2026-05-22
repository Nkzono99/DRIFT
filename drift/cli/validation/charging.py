from __future__ import annotations

import numpy as np

from drift.io.charging_lut import EPSILON_0
from drift.io.charging_lut import ChargingLUT


def validate_charging_equilibrium() -> None:
    radius = 1.0e-6
    expected_psi = -1.25
    electron_temperature_ev = 2.0
    ion_temperature_ev = 1.0
    electron_scale = 1.0
    ion_scale = 0.1
    psi_grid = np.linspace(-4.0, 2.0, 1201, dtype=np.float64)
    j_e = -electron_scale * np.exp(psi_grid / electron_temperature_ev)
    j_i = ion_scale * np.exp(-psi_grid / ion_temperature_ev)
    photo_density = (
        electron_scale * np.exp(expected_psi / electron_temperature_ev)
        - ion_scale * np.exp(-expected_psi / ion_temperature_ev)
    )
    if photo_density <= 0.0:
        raise AssertionError("analytic OML-like validation requires positive photo current")
    lut = ChargingLUT.from_arrays(
        psi_grid=psi_grid,
        j_e=j_e[None, :],
        j_i=j_i[None, :],
    )
    grain_area = np.pi * radius**2

    def photoemission_current(psi: np.ndarray) -> np.ndarray:
        return np.full_like(psi, grain_area * photo_density, dtype=np.float64)

    psi = lut.equilibrium_psi(0, radius, photoemission_current=photoemission_current)
    charge, charge_psi = lut.equilibrium_charge(
        0,
        radius,
        photoemission_current=photoemission_current,
    )
    expected_charge = 4.0 * np.pi * EPSILON_0 * radius * expected_psi
    np.testing.assert_allclose(psi, expected_psi, rtol=0.0, atol=1.0e-12)
    np.testing.assert_allclose(charge_psi, expected_psi, rtol=0.0, atol=1.0e-12)
    np.testing.assert_allclose(charge, expected_charge, rtol=0.0, atol=1.0e-24)


__all__ = ["validate_charging_equilibrium"]
