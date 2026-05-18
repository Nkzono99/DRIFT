from __future__ import annotations

import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

from drift.accumulation.flux_grid import accumulate_flux_grid
from drift.accumulation.surface_map import accumulate_surface_impacts
from drift.analysis.diagnostics import compute_diagnostics
from drift.charging.equilibrium import EquilibriumChargingModel
from drift.cli.convert_fortran_output import convert_fortran_output
from drift.cli.prepare import prepare_phase
from drift.cli.run import run_simulation
from drift.cli.run_fortran_pipeline import prepare_fortran_run
from drift.io.beach_history import BeachChargeHistory
from drift.io.charging_lut import ChargingLUT, EPSILON_0
from drift.io.field_snapshot import FieldSnapshot
from drift.io.hdf5_schema import (
    validate_beach_charge_history_schema,
    validate_charging_lut_schema,
    validate_dust_output_schema,
    validate_field_snapshot_schema,
    validate_release_kernel_schema,
)
from drift.io.output import write_dust_output, write_split_outputs
from drift.io.release_kernel import DistributionSpec, ReleaseKernel
from drift.surface.geometry import SurfaceMesh
from drift.surface.impact import ImpactEvent
from drift.trajectory.forces import (
    image_force_acceleration,
    ion_drag_acceleration,
    near_surface_acceleration,
    polarization_acceleration,
)
from drift.trajectory.integrator import (
    STATUS_ESCAPED,
    STATUS_STUCK,
    STATUS_TERMINATED,
    TrajectoryResult,
    TrajectoryRunConfig,
    run_batch,
    run_particle,
)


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


def _flat_surface() -> SurfaceMesh:
    return SurfaceMesh.from_arrays(
        vertices=np.array(
            [
                [-1.0, -1.0, 0.0],
                [1.0, -1.0, 0.0],
                [1.0, 1.0, 0.0],
                [-1.0, 1.0, 0.0],
            ],
            dtype=np.float64,
        ),
        faces=np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int64),
    )


def _charged_flat_surface(surface_charge_density: float) -> SurfaceMesh:
    surface = _flat_surface()
    return SurfaceMesh.from_arrays(
        vertices=surface.vertices,
        faces=surface.faces,
        face_center=surface.face_center,
        face_area=surface.face_area,
        face_normal=surface.face_normal,
        surface_charge_density=np.full(surface.nfaces, surface_charge_density, dtype=np.float64),
    )


def _surface_field() -> FieldSnapshot:
    axis = np.linspace(-1.0, 1.0, 3)
    z = np.linspace(0.0, 2.0, 3)
    shape = (axis.size, axis.size, z.size)
    return FieldSnapshot.from_arrays(
        x=axis,
        y=axis,
        z=z,
        phi=np.zeros(shape, dtype=np.float64),
        electric_x=np.zeros(shape, dtype=np.float64),
        electric_y=np.zeros(shape, dtype=np.float64),
        electric_z=np.zeros(shape, dtype=np.float64),
        surface=_flat_surface(),
    )


def _zero_charge_lut(field: FieldSnapshot) -> ChargingLUT:
    node_count = int(np.prod(field.shape))
    psi = np.array([-1.0, 0.0, 1.0], dtype=np.float64)
    return ChargingLUT.from_arrays(
        psi_grid=psi,
        j_e=np.tile(psi, (node_count, 1)),
        j_i=np.zeros((node_count, psi.size), dtype=np.float64),
    )


def _script_command(path: Path, *args: str) -> str:
    parts = [sys.executable, str(path), *args]
    if os.name == "nt":
        return subprocess.list2cmdline(parts)
    return " ".join(shlex.quote(part) for part in parts)


def validate_ballistic_gravity() -> None:
    field = _uniform_field_snapshot(np.zeros(3, dtype=np.float64))
    lut = _zero_charge_lut(field)
    model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
    dt = 0.02
    steps = 50
    position0 = np.array([0.2, -0.1, 0.3], dtype=np.float64)
    velocity0 = np.array([0.3, -0.2, 1.1], dtype=np.float64)
    gravity = np.array([0.0, 0.0, -1.62], dtype=np.float64)
    result = run_particle(
        particle_id=0,
        position=position0,
        velocity=velocity0,
        initial_charge=0.0,
        radius=1.0e-6,
        mass=1.0,
        weight=1.0,
        source_face=-1,
        size_bin=0,
        field=field,
        charging_model=model,
        config=TrajectoryRunConfig(
            dt=dt,
            max_steps=steps,
            max_time=dt * steps,
            gravity=gravity,
            record_interval=steps,
        ),
    )
    if result.status != STATUS_TERMINATED:
        raise AssertionError(f"expected terminated status, got {result.status}")
    t = dt * steps
    expected_position = position0 + velocity0 * t + 0.5 * gravity * t * t
    expected_velocity = velocity0 + gravity * t
    np.testing.assert_allclose(result.position[-1], expected_position, rtol=0.0, atol=1.0e-12)
    np.testing.assert_allclose(result.velocity[-1], expected_velocity, rtol=0.0, atol=1.0e-12)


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


def validate_uniform_magnetic_field() -> None:
    field = _uniform_field_snapshot(np.zeros(3, dtype=np.float64))
    lut = _zero_charge_lut(field)
    model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
    dt = 0.1
    result = run_particle(
        particle_id=0,
        position=np.zeros(3, dtype=np.float64),
        velocity=np.array([1.0, 0.0, 0.0], dtype=np.float64),
        initial_charge=1.0,
        radius=1.0e-6,
        mass=1.0,
        weight=1.0,
        source_face=-1,
        size_bin=0,
        field=field,
        charging_model=model,
        config=TrajectoryRunConfig(
            dt=dt,
            max_steps=1,
            max_time=dt,
            gravity=np.zeros(3, dtype=np.float64),
            charging_mode="explicit",
            electrostatic=False,
            magnetic_field=np.array([0.0, 0.0, 1.0], dtype=np.float64),
        ),
    )
    np.testing.assert_allclose(result.position[-1], [dt, -0.5 * dt * dt, 0.0], rtol=0.0, atol=1.0e-12)
    np.testing.assert_allclose(result.velocity[-1], [1.0 - 0.5 * dt * dt, -dt, 0.0], rtol=0.0, atol=1.0e-12)


def validate_release_sampling() -> None:
    field = _surface_field()
    kernel = ReleaseKernel.from_arrays(
        face_id=[0, 1],
        size_bin=[0],
        j_emit=np.array([[1.0], [3.0]], dtype=np.float64),
        launch_height=np.array([[0.1], [0.1]], dtype=np.float64),
        radius=[1.0e-6],
        velocity=DistributionSpec(
            representation="histogram",
            values={
                "bin_edges": np.array([1.0, 2.0, 4.0], dtype=np.float64),
                "pdf": np.array([1.0, 3.0], dtype=np.float64),
            },
            attrs={},
        ),
        direction=DistributionSpec(
            representation="histogram",
            values={
                "theta_bin_edges": np.array([0.0, 0.1, 0.6], dtype=np.float64),
                "phi_bin_edges": np.array([0.0, 2.0 * np.pi], dtype=np.float64),
                "pdf": np.array([[1.0], [3.0]], dtype=np.float64),
            },
            attrs={},
        ),
        charge=DistributionSpec(
            representation="histogram",
            values={
                "bin_edges": np.array([-2.0e-15, -1.0e-15, 3.0e-15], dtype=np.float64),
                "pdf": np.array([2.0, 1.0], dtype=np.float64),
            },
            attrs={},
        ),
    )
    batch = kernel.sample_launches(
        field,
        n_particles=8000,
        rng=np.random.default_rng(123),
        dust_density=3000.0,
    )
    fraction_face_1 = float(np.mean(batch.source_face == 1))
    if not 0.72 < fraction_face_1 < 0.78:
        raise AssertionError(f"unexpected face sampling fraction: {fraction_face_1}")
    speed = np.linalg.norm(batch.velocity, axis=1)
    fraction_high_speed = float(np.mean(speed >= 2.0))
    if not 0.72 < fraction_high_speed < 0.78:
        raise AssertionError(f"unexpected velocity histogram fraction: {fraction_high_speed}")
    normals = field.surface.face_normal[batch.source_face]
    direction = np.divide(
        batch.velocity,
        speed[:, None],
        out=np.zeros_like(batch.velocity),
        where=speed[:, None] > 0.0,
    )
    theta = np.arccos(np.clip(np.sum(direction * normals, axis=1), -1.0, 1.0))
    fraction_wide_angle = float(np.mean(theta >= 0.1))
    if not 0.72 < fraction_wide_angle < 0.78:
        raise AssertionError(f"unexpected direction histogram fraction: {fraction_wide_angle}")
    fraction_negative_bin = float(np.mean(batch.charge < -1.0e-15))
    if not 0.63 < fraction_negative_bin < 0.70:
        raise AssertionError(f"unexpected charge histogram fraction: {fraction_negative_bin}")


def validate_surface_collision() -> None:
    field = _surface_field()
    lut = _zero_charge_lut(field)
    model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
    result = run_particle(
        particle_id=0,
        position=np.array([0.0, 0.0, 1.0], dtype=np.float64),
        velocity=np.array([0.0, 0.0, 0.0], dtype=np.float64),
        initial_charge=0.0,
        radius=1.0e-6,
        mass=1.0,
        weight=1.0,
        source_face=-1,
        size_bin=0,
        field=field,
        charging_model=model,
        config=TrajectoryRunConfig(
            dt=0.05,
            max_steps=100,
            max_time=5.0,
            gravity=np.array([0.0, 0.0, -1.0], dtype=np.float64),
        ),
    )
    if result.status != STATUS_STUCK or result.impact is None:
        raise AssertionError(f"expected stuck impact, got {result.status}")

    substep_result = run_particle(
        particle_id=1,
        position=np.array([0.0, 0.0, 1.0], dtype=np.float64),
        velocity=np.array([1.0, 0.0, -4.0], dtype=np.float64),
        initial_charge=0.0,
        radius=1.0e-6,
        mass=1.0,
        weight=1.0,
        source_face=-1,
        size_bin=0,
        field=field,
        charging_model=model,
        config=TrajectoryRunConfig(
            dt=1.0,
            max_steps=1,
            max_time=1.0,
            gravity=np.array([0.0, 0.0, 8.0], dtype=np.float64),
            surface_detection_substep=0.25,
        ),
    )
    if substep_result.status != STATUS_STUCK or substep_result.impact is None:
        raise AssertionError(f"expected substep stuck impact, got {substep_result.status}")
    if abs(float(substep_result.time[-1]) - 0.5) > 1.0e-12:
        raise AssertionError(f"unexpected substep impact time: {substep_result.time[-1]}")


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


def validate_charge_relaxation() -> None:
    field = _surface_field()
    node_count = int(np.prod(field.shape))
    radius = 1.0e-6
    psi_eq = 2.0
    lut = ChargingLUT.from_arrays(
        psi_grid=[psi_eq],
        j_e=np.zeros((node_count, 1), dtype=np.float64),
        j_i=np.zeros((node_count, 1), dtype=np.float64),
        psi_eq=np.full((node_count, 1), psi_eq, dtype=np.float64),
        tau_q=np.full((node_count, 1), 1.0, dtype=np.float64),
    )
    model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
    result = run_particle(
        particle_id=0,
        position=np.array([0.0, 0.0, 1.0], dtype=np.float64),
        velocity=np.array([0.0, 0.0, 0.0], dtype=np.float64),
        initial_charge=0.0,
        radius=radius,
        mass=1.0,
        weight=1.0,
        source_face=-1,
        size_bin=0,
        field=field,
        charging_model=model,
        config=TrajectoryRunConfig(
            dt=0.5,
            max_steps=1,
            max_time=0.5,
            gravity=np.zeros(3, dtype=np.float64),
            charging_mode="relaxation",
        ),
    )
    q_eq = 4.0 * np.pi * EPSILON_0 * radius * psi_eq
    np.testing.assert_allclose(result.charge[-1], q_eq * (1.0 - np.exp(-0.5)), rtol=0.0, atol=1.0e-24)


def validate_polarization_force() -> None:
    x = np.linspace(0.0, 2.0, 5)
    electric_x = x[:, None, None]
    field = FieldSnapshot.from_arrays(
        x=x,
        y=[0.0],
        z=[0.0],
        phi=np.zeros((5, 1, 1), dtype=np.float64),
        electric_x=electric_x,
        electric_y=np.zeros((5, 1, 1), dtype=np.float64),
        electric_z=np.zeros((5, 1, 1), dtype=np.float64),
        surface=SurfaceMesh.empty(),
    )
    radius = 2.0
    mass = 4.0
    actual = polarization_acceleration(
        field=field,
        position=np.array([1.0, 0.0, 0.0], dtype=np.float64),
        radius=radius,
        mass=mass,
        step=0.25,
    )
    expected = 2.0 * np.pi * EPSILON_0 * radius**3 * 2.0 / mass
    np.testing.assert_allclose(actual, [expected, 0.0, 0.0], rtol=1.0e-12, atol=0.0)


def validate_image_force() -> None:
    surface = _flat_surface()
    charge = 2.0
    mass = 4.0
    distance = 0.5
    actual = image_force_acceleration(
        surface=surface,
        position=np.array([0.0, 0.0, distance], dtype=np.float64),
        charge=charge,
        mass=mass,
    )
    expected = -(charge**2) / (16.0 * np.pi * EPSILON_0 * distance**2 * mass)
    np.testing.assert_allclose(actual, [0.0, 0.0, expected], rtol=1.0e-12, atol=0.0)


def validate_ion_drag_force() -> None:
    actual = ion_drag_acceleration(
        particle_velocity=np.array([1.0, 0.0, 0.0], dtype=np.float64),
        radius=2.0,
        mass=5.0,
        ion_velocity=np.array([4.0, 0.0, 0.0], dtype=np.float64),
        ion_density=3.0,
        ion_mass=7.0,
        coefficient=0.5,
        thermal_speed=4.0,
    )
    relative_speed = 3.0
    effective_speed = np.sqrt(relative_speed**2 + 4.0**2)
    expected_x = 0.5 * np.pi * 2.0**2 * 3.0 * 7.0 * effective_speed * relative_speed / 5.0
    np.testing.assert_allclose(actual, [expected_x, 0.0, 0.0], rtol=1.0e-12, atol=0.0)


def validate_near_surface_correction() -> None:
    surface = _charged_flat_surface(2.0 * EPSILON_0)
    actual = near_surface_acceleration(
        surface=surface,
        position=np.array([0.0, 0.0, 0.5], dtype=np.float64),
        charge=3.0,
        mass=6.0,
        debye_length=1.0,
    )
    expected_z = 0.5 * np.exp(-0.5)
    np.testing.assert_allclose(actual, [0.0, 0.0, expected_z], rtol=1.0e-12, atol=0.0)


def validate_source_scaling() -> None:
    field = _surface_field()
    kernel = ReleaseKernel.from_arrays(
        face_id=[0],
        size_bin=[0],
        j_emit=np.array([[1.0]], dtype=np.float64),
        launch_height=np.array([[0.1]], dtype=np.float64),
        radius=[1.0e-6],
    )
    batch1 = kernel.sample_launches(
        field,
        n_particles=32,
        rng=np.random.default_rng(1),
        dust_density=3000.0,
        source_scale=1.0,
    )
    batch5 = kernel.sample_launches(
        field,
        n_particles=32,
        rng=np.random.default_rng(1),
        dust_density=3000.0,
        source_scale=5.0,
    )
    np.testing.assert_allclose(batch5.weight, 5.0 * batch1.weight, rtol=0.0, atol=1.0e-15)


def _sticking_results(*, source_scale: float = 1.0):
    field = _surface_field()
    lut = _zero_charge_lut(field)
    model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
    kernel = ReleaseKernel.from_arrays(
        face_id=[0],
        size_bin=[0],
        j_emit=np.array([[1.0]], dtype=np.float64),
        launch_height=np.array([[0.5]], dtype=np.float64),
        radius=[1.0e-6],
        velocity=DistributionSpec.constant(0.0),
        charge=DistributionSpec.constant(0.0),
    )
    batch = kernel.sample_launches(
        field,
        n_particles=16,
        rng=np.random.default_rng(42),
        dust_density=3000.0,
        source_scale=source_scale,
    )
    results = run_batch(
        batch,
        field=field,
        charging_model=model,
        config=TrajectoryRunConfig(
            dt=0.05,
            max_steps=200,
            max_time=10.0,
            gravity=np.array([0.0, 0.0, -1.0], dtype=np.float64),
        ),
    )
    return field, kernel, results


def validate_flux_conservation() -> None:
    _, _, results = _sticking_results()
    diagnostics = compute_diagnostics(results)
    np.testing.assert_allclose(diagnostics.particle_conservation_error, 0.0, rtol=0.0, atol=1.0e-12)
    np.testing.assert_allclose(diagnostics.total_impact_rate, diagnostics.total_emission_rate, rtol=0.0, atol=1.0e-12)
    np.testing.assert_allclose(diagnostics.total_escape_rate, 0.0, rtol=0.0, atol=1.0e-12)

    field = _uniform_field_snapshot(np.zeros(3, dtype=np.float64))
    mixed = [
        _diagnostic_result(0, STATUS_STUCK, 1.0, [0.0, 0.0, 0.0]),
        _diagnostic_result(1, STATUS_ESCAPED, 2.0, [0.0, 0.0, 11.0]),
        _diagnostic_result(2, STATUS_TERMINATED, 3.0, [0.0, 0.0, 0.0]),
    ]
    diagnostics = compute_diagnostics(mixed, field=field)
    np.testing.assert_allclose(diagnostics.total_emission_rate, 6.0, rtol=0.0, atol=1.0e-12)
    np.testing.assert_allclose(diagnostics.total_impact_rate, 1.0, rtol=0.0, atol=1.0e-12)
    np.testing.assert_allclose(diagnostics.total_escape_rate, 2.0, rtol=0.0, atol=1.0e-12)
    np.testing.assert_allclose(diagnostics.active_rate, 3.0, rtol=0.0, atol=1.0e-12)
    np.testing.assert_allclose(diagnostics.particle_conservation_error, 0.0, rtol=0.0, atol=1.0e-12)
    np.testing.assert_allclose(diagnostics.escape_boundary_count[5], 2.0, rtol=0.0, atol=1.0e-12)


def _diagnostic_result(particle_id: int, status: str, weight: float, final_position: object) -> TrajectoryResult:
    position = np.asarray([[0.0, 0.0, 0.0], final_position], dtype=np.float64)
    return TrajectoryResult(
        particle_id=particle_id,
        weight=weight,
        radius=1.0e-6,
        mass=1.0,
        source_face=0,
        size_bin=0,
        status=status,
        time=np.asarray([0.0, 1.0], dtype=np.float64),
        position=position,
        velocity=np.zeros((2, 3), dtype=np.float64),
        charge=np.zeros(2, dtype=np.float64),
        psi=np.zeros(2, dtype=np.float64),
        cell_id=np.asarray([0, -1], dtype=np.int64),
    )


def validate_accumulation_map() -> None:
    field, kernel, results = _sticking_results()
    diagnostics = compute_diagnostics(results)
    accumulation = accumulate_surface_impacts(results, surface=field.surface, size_bins=kernel.size_bin)
    impact_rate = float(np.sum(accumulation.impact_flux[:, 0] * field.surface.face_area))
    source_sink_rate = float(np.sum(accumulation.source_to_sink_matrix))
    np.testing.assert_allclose(impact_rate, diagnostics.total_impact_rate, rtol=0.0, atol=1.0e-12)
    np.testing.assert_allclose(source_sink_rate, diagnostics.total_impact_rate, rtol=0.0, atol=1.0e-12)
    if not np.any(accumulation.mean_impact_velocity > 0.0):
        raise AssertionError("expected positive impact velocity")

    synthetic = accumulate_surface_impacts(
        _synthetic_accumulation_results(),
        surface=field.surface,
        size_bins=np.asarray([0, 1], dtype=np.int64),
    )
    expected_generated = np.asarray([[2.0, 3.0], [0.0, 4.0]], dtype=np.float64)
    expected_impact = np.asarray([[0.0, 4.0], [2.0, 0.0]], dtype=np.float64)
    expected_source_to_sink = np.asarray([[0.0, 2.0], [4.0, 0.0]], dtype=np.float64)
    np.testing.assert_allclose(synthetic.generated_count, expected_generated, rtol=0.0, atol=0.0)
    np.testing.assert_allclose(synthetic.impact_count, expected_impact, rtol=0.0, atol=0.0)
    np.testing.assert_allclose(synthetic.source_to_sink_matrix, expected_source_to_sink, rtol=0.0, atol=0.0)
    np.testing.assert_allclose(synthetic.mean_impact_velocity[1, 0], 3.0, rtol=0.0, atol=0.0)
    np.testing.assert_allclose(synthetic.mean_impact_velocity[0, 1], 5.0, rtol=0.0, atol=0.0)
    np.testing.assert_allclose(synthetic.mean_impact_charge[1, 0], -1.5, rtol=0.0, atol=0.0)
    np.testing.assert_allclose(synthetic.mean_impact_charge[0, 1], 2.0, rtol=0.0, atol=0.0)
    np.testing.assert_allclose(synthetic.impact_flux[1, 0], 1.0, rtol=0.0, atol=0.0)
    np.testing.assert_allclose(synthetic.impact_flux[0, 1], 2.0, rtol=0.0, atol=0.0)


def _synthetic_accumulation_results() -> list[TrajectoryResult]:
    return [
        _synthetic_result(
            particle_id=0,
            weight=2.0,
            source_face=0,
            size_bin=0,
            radius=1.0e-6,
            initial_charge=0.25,
            impact_face=1,
            impact_velocity=np.asarray([3.0, 0.0, 0.0], dtype=np.float64),
            impact_charge=-1.5,
        ),
        _synthetic_result(
            particle_id=1,
            weight=4.0,
            source_face=1,
            size_bin=1,
            radius=2.0e-6,
            initial_charge=-0.5,
            impact_face=0,
            impact_velocity=np.asarray([0.0, 0.0, 5.0], dtype=np.float64),
            impact_charge=2.0,
        ),
        _synthetic_result(
            particle_id=2,
            weight=3.0,
            source_face=0,
            size_bin=1,
            radius=2.0e-6,
            initial_charge=1.0,
            status=STATUS_TERMINATED,
        ),
    ]


def _synthetic_result(
    *,
    particle_id: int,
    weight: float,
    source_face: int,
    size_bin: int,
    radius: float,
    initial_charge: float,
    status: str = STATUS_STUCK,
    impact_face: int | None = None,
    impact_velocity: np.ndarray | None = None,
    impact_charge: float = 0.0,
) -> TrajectoryResult:
    impact = None
    if impact_face is not None:
        velocity = np.zeros(3, dtype=np.float64) if impact_velocity is None else impact_velocity
        impact = ImpactEvent(
            face=impact_face,
            position=np.zeros(3, dtype=np.float64),
            velocity=velocity,
            charge=impact_charge,
        )
    return TrajectoryResult(
        particle_id=particle_id,
        weight=weight,
        radius=radius,
        mass=1.0,
        source_face=source_face,
        size_bin=size_bin,
        status=status,
        time=np.asarray([0.0], dtype=np.float64),
        position=np.zeros((1, 3), dtype=np.float64),
        velocity=np.zeros((1, 3), dtype=np.float64),
        charge=np.asarray([initial_charge], dtype=np.float64),
        psi=np.zeros(1, dtype=np.float64),
        cell_id=np.asarray([0], dtype=np.int64),
        impact=impact,
    )


def validate_hdf5_schema() -> None:
    field = FieldSnapshot.from_arrays(
        x=[0.0, 1.0],
        y=[0.0, 1.0],
        z=[0.0, 1.0],
        phi=np.zeros((2, 2, 2), dtype=np.float64),
        electric_x=np.ones((2, 2, 2), dtype=np.float64),
        electric_y=np.zeros((2, 2, 2), dtype=np.float64),
        electric_z=np.zeros((2, 2, 2), dtype=np.float64),
        surface=_flat_surface(),
        space_charge_density=np.zeros((2, 2, 2), dtype=np.float64),
        accumulated_charge_density=np.zeros((2, 2, 2), dtype=np.float64),
        electric_x_offset=[0.5, 0.0, 0.0],
        electric_y_offset=[0.0, 0.5, 0.0],
        electric_z_offset=[0.0, 0.0, 0.5],
        periodic_axes=[1, 0, 0],
    )
    lut = ChargingLUT.from_arrays(
        psi_grid=[-1.0, 0.0, 1.0],
        j_e=np.zeros((8, 3), dtype=np.float64),
        j_i=np.zeros((8, 3), dtype=np.float64),
        tau_q=np.ones((8, 1), dtype=np.float64),
        psi_eq=np.zeros((8, 1), dtype=np.float64),
        statistical_error=np.zeros((8, 3), dtype=np.float64),
    )
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        field_path = tmp_path / "field_snapshot.h5"
        lut_path = tmp_path / "charging_lut.h5"
        release_path = tmp_path / "release_kernel.h5"
        beach_path = tmp_path / "beach_charge_history.h5"
        dust_output_path = tmp_path / "dust_output.h5"
        split_output_path = tmp_path / "split_output"
        field.write(field_path)
        lut.write(lut_path)
        BeachChargeHistory.from_arrays(
            time=[0.0, 1.0],
            node_position=np.array(
                [
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, 1.0],
                ],
                dtype=np.float64,
            ),
            element_connectivity=np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int64),
            element_area=np.array([0.5, 0.5], dtype=np.float64),
            object_id=np.array([0, 1], dtype=np.int64),
            q_mesh=np.array([[1.0e-16, 2.0e-16], [1.5e-16, 2.5e-16]], dtype=np.float64),
            phi_mesh=np.zeros((2, 2), dtype=np.float64),
            object_name=np.asarray([b"bed", b"target"]),
            target_flag=np.asarray([0, 1], dtype=np.int8),
            selected_snapshot_ids=np.array([0, 1], dtype=np.int64),
        ).write(beach_path)
        ReleaseKernel.from_arrays(
            face_id=[0, 1],
            size_bin=[0],
            j_emit=np.ones((2, 1), dtype=np.float64),
            launch_height=np.ones((2, 1), dtype=np.float64),
            radius=[1.0e-6],
            velocity=DistributionSpec(
                representation="histogram",
                values={
                    "bin_edges": np.array([0.0, 1.0, 2.0], dtype=np.float64),
                    "pdf": np.array([0.25, 0.75], dtype=np.float64),
                },
                attrs={},
            ),
            diagnostics={
                "J_emit_charging_weight": np.ones((2, 1), dtype=np.float64),
                "v0_samples": np.ones((4, 1), dtype=np.float64),
            },
        ).write(release_path)
        validate_field_snapshot_schema(field_path)
        validate_charging_lut_schema(lut_path)
        validate_beach_charge_history_schema(beach_path)
        validate_release_kernel_schema(release_path)

        run_field, run_kernel, results = _sticking_results()
        diagnostics = compute_diagnostics(results, field=run_field)
        accumulation = accumulate_surface_impacts(
            results,
            surface=run_field.surface,
            size_bins=run_kernel.size_bin,
        )
        flux = accumulate_flux_grid(results, field=run_field, size_bins=run_kernel.size_bin)
        write_dust_output(
            dust_output_path,
            trajectories=results,
            accumulation=accumulation,
            diagnostics=diagnostics,
            flux_grid=flux,
        )
        write_split_outputs(
            split_output_path,
            trajectories=results,
            accumulation=accumulation,
            diagnostics=diagnostics,
            flux_grid=flux,
        )
        validate_dust_output_schema(dust_output_path)
        validate_dust_output_schema(split_output_path)


def validate_beach_release_kernel() -> None:
    from drift.cli.build_release_kernel import build_simple_release_kernel

    field = _surface_field()
    object_names = np.asarray([b"bed", b"top_particle"])
    history = BeachChargeHistory.from_arrays(
        time=[0.0, 1.0],
        node_position=np.array(
            [
                [0.0, 0.0, -1.0],
                [1.0, 0.0, -1.0],
                [0.0, 1.0, -1.0],
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
            ],
            dtype=np.float64,
        ),
        element_connectivity=np.array([[0, 1, 2], [3, 4, 5]], dtype=np.int64),
        element_area=[1.0, 1.0],
        object_id=[0, 1],
        q_mesh=np.array([[1.0e-12, 2.0e-12], [3.0e-12, 4.0e-12]], dtype=np.float64),
        phi_mesh=np.zeros((2, 2), dtype=np.float64),
        object_name=object_names,
    )
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        field_path = tmp_path / "field_snapshot.h5"
        beach_path = tmp_path / "beach_charge_history.h5"
        config_path = tmp_path / "release_kernel.toml"
        release_path = tmp_path / "release_kernel.h5"
        field.write(field_path)
        history.write(beach_path)
        config_path.write_text(
            """
[beach_postprocess]
target_object_name = "top_particle"
launch_height_factor = 10.0
z_sweep_points = 8

[dust]
size_bins = [1.0e-6]
density = 3000.0

[source]
J0 = 2.0
use_beach_charging_time = true

[launch]
speed = 0.0
charge = 0.0

[adhesion]
model = "vdw_work"
hamaker_constant = 1.0e-32
contact_distance = 1.0e-9
cutoff_distance = 11.0e-9
roughness_factor = 0.5
contact_geometry = "sphere_sphere"
contact_count = 2.0
peel_factor = 0.5

[peeling]
model = "beta"
alpha = 2.0
beta = 2.0
min = 0.3
max = 1.0

[energy_partition]
model = "constant"
mean = 0.5

[overcharge]
model = "constant"
f_over = 1.0

[monte_carlo]
n_samples = 32
seed = 19
""",
            encoding="utf-8",
        )
        build_simple_release_kernel(
            field_path=str(field_path),
            config_path=str(config_path),
            output_path=str(release_path),
            beach_path=str(beach_path),
        )
        validate_release_kernel_schema(release_path)
        kernel = ReleaseKernel.read(release_path)

    np.testing.assert_allclose(kernel.diagnostics["Q_target"], [2.0e-12, 4.0e-12])
    for name in [
        "W_elec_time",
        "Q_crit_mean",
        "t_charge_mean",
        "J_emit_charging_weight",
        "v0_samples",
        "release_sample_weight",
    ]:
        if name not in kernel.diagnostics:
            raise AssertionError(f"missing BEACH release diagnostic: {name}")
    if not np.any(kernel.j_emit > 0.0):
        raise AssertionError("expected BEACH charging-time weights to produce nonzero J_emit")
    if kernel.velocity.representation == "constant":
        value = float(np.asarray(kernel.velocity.values["value"]))
        if value <= 0.0:
            raise AssertionError("expected BEACH release to produce positive launch speed")
    elif kernel.velocity.representation != "histogram":
        raise AssertionError(f"unexpected velocity representation: {kernel.velocity.representation}")


def validate_prepare_pipeline() -> None:
    field = _surface_field()
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        field_path = tmp_path / "field_snapshot.h5"
        beach_path = tmp_path / "beach_charge_history.h5"
        release_config_path = tmp_path / "release_kernel.toml"
        run_config_path = tmp_path / "drift.toml"
        writer_path = tmp_path / "write_vdist_currents.py"
        prepare_dir = tmp_path / "prepare"
        output_path = tmp_path / "dust_output.h5"
        field.write(field_path)
        BeachChargeHistory.from_arrays(
            time=[0.0, 1.0],
            node_position=np.array(
                [
                    [0.0, 0.0, -1.0],
                    [1.0, 0.0, -1.0],
                    [0.0, 1.0, -1.0],
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                ],
                dtype=np.float64,
            ),
            element_connectivity=np.array([[0, 1, 2], [3, 4, 5]], dtype=np.int64),
            element_area=[1.0, 1.0],
            object_id=[0, 1],
            q_mesh=np.array([[1.0e-12, 2.0e-12], [2.0e-12, 4.0e-12]], dtype=np.float64),
            phi_mesh=np.zeros((2, 2), dtype=np.float64),
            target_flag=[0, 1],
        ).write(beach_path)
        release_config_path.write_text(
            """
[dust]
size_bins = [1.0e-6]
density = 3000.0

[source]
J0 = 1.0
use_beach_charging_time = false
use_charging_lut_release_gate = false

[adhesion]
model = "vdw_work"
hamaker_constant = 1.0e-40
contact_distance = 1.0e-9
cutoff_distance = 11.0e-9
roughness_factor = 0.5
contact_count = 1.0
peel_factor = 0.25
""",
            encoding="utf-8",
        )
        run_config_path.write_text(
            """
[run]
n_particles = 3
random_seed = 7

[time]
dt = 0.01
max_time = 0.02
max_steps = 2

[dust]
density = 3000.0

[charging]
mode = "equilibrium"
use_photoemission = false

[forces]
gravity = false

[source]
J0 = 1.0
""",
            encoding="utf-8",
        )
        writer_path.write_text(
            "from pathlib import Path\n"
            "import sys\n"
            "Path(sys.argv[2]).write_text("
            "'psi,j_e,j_i,tau_Q,psi_eq\\n"
            "-1.0,-2.0,1.0,0.5,0.0\\n"
            "0.0,-1.0,1.0,0.5,0.0\\n', "
            "encoding='utf-8')\n",
            encoding="utf-8",
        )

        manifest = prepare_phase(
            config_path=str(run_config_path),
            output_directory=str(prepare_dir),
            field_path=str(field_path),
            beach_path=str(beach_path),
            release_config_path=str(release_config_path),
            execute=True,
            run_vdist=True,
            vdist_targets="both",
            vdist_command_template=_script_command(writer_path, "{input_json_q}", "{output_csv_q}"),
            vdist_psi_grid=[-1.0, 0.0],
            n_particles=3,
        )
        run_simulation(
            field_path=str(field_path),
            charging_lut_path=str(prepare_dir / "charging_lut.h5"),
            release_kernel_path=str(prepare_dir / "release_kernel.h5"),
            config_path=str(run_config_path),
            output_path=str(output_path),
        )
        validate_dust_output_schema(output_path)
        validate_charging_lut_schema(prepare_dir / "charging_lut.h5")
        validate_release_kernel_schema(prepare_dir / "release_kernel.h5")
        steps = {step["name"]: step["status"] for step in manifest["steps"]}
        if steps.get("import_grid_vdist_currents") != "done":
            raise AssertionError("prepare pipeline did not import grid vdist currents")
        if steps.get("import_surface_vdist_currents") != "done":
            raise AssertionError("prepare pipeline did not import surface vdist currents")
        if not output_path.exists():
            raise AssertionError("prepare pipeline did not produce a dust output")


def validate_fortran_pipeline_bridge() -> None:
    field = _surface_field()
    kernel = ReleaseKernel.from_arrays(
        face_id=[0, 1],
        size_bin=[0],
        j_emit=np.ones((2, 1), dtype=np.float64),
        launch_height=np.full((2, 1), 1.0e-5, dtype=np.float64),
        radius=[1.0e-6],
        velocity=DistributionSpec.constant(0.0),
        direction=DistributionSpec(representation="surface_normal", values={}, attrs={}),
        charge=DistributionSpec.constant(0.0),
    )
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        field_path = tmp_path / "field_snapshot.h5"
        lut_path = tmp_path / "charging_lut.h5"
        release_path = tmp_path / "release_kernel.h5"
        config_path = tmp_path / "drift.toml"
        raw_path = tmp_path / "fortran_raw"
        staging_path = tmp_path / "fortran_stage"
        output_path = tmp_path / "dust_output.h5"
        field.write(field_path)
        _zero_charge_lut(field).write(lut_path)
        kernel.write(release_path)
        config_path.write_text(
            """
[run]
n_particles = 2
random_seed = 7

[time]
dt = 1.0e-3
max_steps = 1

[fields]
field_snapshot = "field_snapshot.h5"

[charging]
charging_lut = "charging_lut.h5"

[source]
release_kernel = "release_kernel.h5"

[dust]
density = 3000.0

[output]
directory = "fortran_raw"
""",
            encoding="utf-8",
        )
        prepared = prepare_fortran_run(
            config_path=str(config_path),
            output_path=str(output_path),
            raw_output_directory=str(raw_path),
            staging_directory=str(staging_path),
            n_particles=2,
        )
        _write_synthetic_fortran_raw(prepared.raw_output_directory)
        convert_fortran_output(
            input_directory=str(prepared.raw_output_directory),
            output_path=str(prepared.hdf5_output),
            layout="combined",
        )
        validate_dust_output_schema(prepared.hdf5_output)
        prepared_text = prepared.config_path.read_text(encoding="utf-8")
        for name in ["field_table", "surface_table", "launch_table", "charging_table"]:
            if name not in prepared_text:
                raise AssertionError(f"prepared Fortran config missing {name}")


def _write_synthetic_fortran_raw(output: Path) -> None:
    output.mkdir(parents=True, exist_ok=True)
    (output / "dust_trajectories.csv").write_text(
        "\n".join(
            [
                "particle_id,step,t,x,y,z,vx,vy,vz,Q,psi,cell_id,weight,radius,mass,"
                "source_time,source_face,size_bin,status",
                "1,0,0.0,0.0,0.0,1.0,0.0,0.0,-1.0,0.0,0.0,1,1.0,1.0e-6,1.0,0.0,0,0,0",
                "1,1,0.001,0.0,0.0,0.0,0.0,0.0,-1.0,0.0,0.0,1,1.0,1.0e-6,1.0,0.0,0,0,2",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    (output / "dust_flux.csv").write_text(
        "i,j,k,size_bin,n_d,rho_q,solid_volume_fraction,"
        "Gamma_x,Gamma_y,Gamma_z,Jx,Jy,Jz,Vx,Vy,Vz\n"
        "1,1,1,0,1.0,0.0,0.0,0.0,0.0,-1.0,0.0,0.0,0.0,0.0,0.0,0.0\n",
        encoding="utf-8",
    )
    (output / "generated_dust.csv").write_text(
        "source_face,size_bin,generated_count,generated_flux,generated_charge,"
        "generated_charge_flux,generated_volume,generated_volume_flux\n"
        "0,0,1.0,1.0,0.0,0.0,0.0,0.0\n",
        encoding="utf-8",
    )
    (output / "accumulation_map.csv").write_text(
        "face_id,size_bin,face_name,impact_count,impact_flux,impact_charge,impact_charge_flux,"
        "impact_volume,impact_volume_flux,sticking_count,sticking_flux,sticking_charge,"
        "sticking_charge_flux,sticking_volume,sticking_volume_flux,mean_impact_velocity,"
        "mean_impact_charge\n"
        "0,0,surface_0,1.0,1.0,0.0,0.0,0.0,0.0,1.0,1.0,0.0,0.0,0.0,0.0,1.0,0.0\n",
        encoding="utf-8",
    )
    (output / "source_to_sink_matrix.csv").write_text(
        "source_face,sink_face,count\n"
        "0,0,1.0\n",
        encoding="utf-8",
    )
    (output / "drift_diagnostics.txt").write_text(
        "total_emission_rate=1.0\n"
        "total_impact_rate=1.0\n"
        "total_escape_rate=0.0\n"
        "active_rate=0.0\n"
        "particle_conservation_error=0.0\n"
        "mean_flight_time=0.001\n"
        "mean_flight_distance=1.0\n"
        "mean_charge=0.0\n"
        "mean_velocity=1.0\n",
        encoding="utf-8",
    )


VALIDATION_CASES = {
    "ballistic_gravity": validate_ballistic_gravity,
    "uniform_field": validate_uniform_field,
    "uniform_magnetic_field": validate_uniform_magnetic_field,
    "release_sampling": validate_release_sampling,
    "surface_collision": validate_surface_collision,
    "charging_equilibrium": validate_charging_equilibrium,
    "charge_relaxation": validate_charge_relaxation,
    "polarization_force": validate_polarization_force,
    "image_force": validate_image_force,
    "ion_drag_force": validate_ion_drag_force,
    "near_surface_correction": validate_near_surface_correction,
    "source_scaling": validate_source_scaling,
    "flux_conservation": validate_flux_conservation,
    "accumulation_map": validate_accumulation_map,
    "beach_release_kernel": validate_beach_release_kernel,
    "prepare_pipeline": validate_prepare_pipeline,
    "fortran_pipeline_bridge": validate_fortran_pipeline_bridge,
    "hdf5_schema": validate_hdf5_schema,
}


def main(args: Any) -> int:
    if args.case == "all":
        cases = VALIDATION_CASES
    else:
        if args.case not in VALIDATION_CASES:
            names = ", ".join(["all"] + sorted(VALIDATION_CASES))
            raise SystemExit(f"unknown validation case: {args.case}; choose one of: {names}")
        cases = {args.case: VALIDATION_CASES[args.case]}
    for name, validator in cases.items():
        validator()
        print(f"validation passed: {name}")
    return 0


__all__ = [
    "VALIDATION_CASES",
    "main",
    "validate_accumulation_map",
    "validate_ballistic_gravity",
    "validate_beach_release_kernel",
    "validate_charging_equilibrium",
    "validate_charge_relaxation",
    "validate_flux_conservation",
    "validate_fortran_pipeline_bridge",
    "validate_hdf5_schema",
    "validate_image_force",
    "validate_ion_drag_force",
    "validate_near_surface_correction",
    "validate_polarization_force",
    "validate_prepare_pipeline",
    "validate_release_sampling",
    "validate_source_scaling",
    "validate_surface_collision",
    "validate_uniform_field",
    "validate_uniform_magnetic_field",
]
