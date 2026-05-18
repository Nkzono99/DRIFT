from __future__ import annotations

from typing import Any

import numpy as np

from drift.charging.equilibrium import EquilibriumChargingModel
from drift.io.charging_lut import ChargingLUT, EPSILON_0
from drift.io.field_snapshot import FieldSnapshot
from drift.surface.geometry import SurfaceMesh
from drift.trajectory.integrator import STATUS_TERMINATED, TrajectoryRunConfig, run_particle


def _uniform_field_snapshot(electric: np.ndarray) -> FieldSnapshot:
    axis = np.linspace(-10.0, 10.0, 3)
    shape = (axis.size, axis.size, axis.size)
    return FieldSnapshot.from_arrays(
        x=axis,
        y=axis,
        z=axis,
        phi=np.zeros(shape, dtype=np.float64),
        electric_x=np.full(shape, electric[0], dtype=np.float64),
        electric_y=np.full(shape, electric[1], dtype=np.float64),
        electric_z=np.full(shape, electric[2], dtype=np.float64),
        surface=SurfaceMesh.empty(),
    )


def validate_uniform_field() -> None:
    electric = np.array([2.0, 0.0, 0.0], dtype=np.float64)
    field = _uniform_field_snapshot(electric)
    radius = 1.0e-6
    charge = 2.0e-15
    psi_eq = charge / (4.0 * np.pi * EPSILON_0 * radius)
    node_count = int(np.prod(field.shape))
    lut = ChargingLUT.from_arrays(
        psi_grid=[psi_eq],
        j_e=np.zeros((node_count, 1), dtype=np.float64),
        j_i=np.zeros((node_count, 1), dtype=np.float64),
        psi_eq=np.full(node_count, psi_eq, dtype=np.float64),
    )
    model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
    dt = 0.01
    steps = 100
    mass = 4.0e-12
    result = run_particle(
        particle_id=0,
        position=np.array([0.0, 0.0, 0.0], dtype=np.float64),
        velocity=np.array([0.0, 0.0, 0.0], dtype=np.float64),
        initial_charge=charge,
        radius=radius,
        mass=mass,
        weight=1.0,
        source_face=-1,
        size_bin=0,
        field=field,
        charging_model=model,
        config=TrajectoryRunConfig(
            dt=dt,
            max_steps=steps,
            max_time=dt * steps,
            gravity=np.array([0.0, 0.0, -1.0], dtype=np.float64),
            record_interval=steps,
        ),
    )
    if result.status != STATUS_TERMINATED:
        raise AssertionError(f"expected terminated status, got {result.status}")
    acceleration = charge / mass * electric + np.array([0.0, 0.0, -1.0])
    t = dt * steps
    expected_position = 0.5 * acceleration * t * t
    expected_velocity = acceleration * t
    np.testing.assert_allclose(result.position[-1], expected_position, rtol=0.0, atol=1.0e-12)
    np.testing.assert_allclose(result.velocity[-1], expected_velocity, rtol=0.0, atol=1.0e-12)


def main(args: Any) -> int:
    if args.case != "uniform_field":
        raise SystemExit(f"unknown validation case: {args.case}")
    validate_uniform_field()
    print("validation passed: uniform_field")
    return 0


__all__ = ["main", "validate_uniform_field"]
