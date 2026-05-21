from __future__ import annotations

import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

from drift.prepare.workflow import prepare_phase
from drift.io.beach_history import BeachChargeHistory
from drift.io.charging_lut import ChargingLUT, EPSILON_0
from drift.io.field_snapshot import FieldSnapshot
from drift.io.hdf5_schema import (
    GRID_ACCUMULATION_DATASETS,
    validate_beach_charge_history_schema,
    validate_charging_lut_schema,
    validate_dust_output_schema,
    validate_field_snapshot_schema,
    validate_release_kernels_schema,
)
from drift.io.metadata import write_product_metadata
from drift.io.release_kernel import DistributionSpec, ReleaseKernels
from drift.surface.geometry import SurfaceMesh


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


def validate_release_sampling() -> None:
    field = _surface_field()
    kernel = ReleaseKernels.from_arrays(
        face_id=[0, 1],
        source_position=field.surface.face_center,
        source_normal=field.surface.face_normal,
        source_area=field.surface.face_area,
        size_bin=[0],
        j_emit=np.array([[1.0], [3.0]], dtype=np.float64),
        launch_height=np.array([[0.1], [0.1]], dtype=np.float64),
        radius=[1.0e-6],
        representative_id=[0, 1],
        representative_face_id=[0, 1],
        representative_velocity=np.array([[1.0], [3.0]], dtype=np.float64),
        representative_charge=np.array([[-2.0e-15], [3.0e-15]], dtype=np.float64),
        assignment_face_id=[0, 1],
        assignment_representative_id=[0, 1],
        assignment_rank=[0, 0],
        assignment_weight=[1.0, 1.0],
        assignment_distance=[0.0, 0.0],
    )
    batch = kernel.sample_launches(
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
        raise AssertionError(f"unexpected representative velocity fraction: {fraction_high_speed}")
    normals = field.surface.face_normal[batch.source_face]
    direction = np.divide(
        batch.velocity,
        speed[:, None],
        out=np.zeros_like(batch.velocity),
        where=speed[:, None] > 0.0,
    )
    theta = np.arccos(np.clip(np.sum(direction * normals, axis=1), -1.0, 1.0))
    if float(np.max(theta)) > 1.0e-12:
        raise AssertionError("representative launch direction should follow surface normal")
    fraction_positive_charge = float(np.mean(batch.charge > 0.0))
    if not 0.72 < fraction_positive_charge < 0.78:
        raise AssertionError(f"unexpected representative charge fraction: {fraction_positive_charge}")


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


def validate_source_scaling() -> None:
    kernel = ReleaseKernels.from_arrays(
        face_id=[0],
        source_position=[[0.0, 0.0, 0.0]],
        source_normal=[[0.0, 0.0, 1.0]],
        source_area=[1.0],
        size_bin=[0],
        j_emit=np.array([[1.0]], dtype=np.float64),
        launch_height=np.array([[0.1]], dtype=np.float64),
        radius=[1.0e-6],
    )
    batch1 = kernel.sample_launches(
        n_particles=32,
        rng=np.random.default_rng(1),
        dust_density=3000.0,
        source_scale=1.0,
    )
    batch5 = kernel.sample_launches(
        n_particles=32,
        rng=np.random.default_rng(1),
        dust_density=3000.0,
        source_scale=5.0,
    )
    np.testing.assert_allclose(batch5.weight, 5.0 * batch1.weight, rtol=0.0, atol=1.0e-15)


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
        release_path = tmp_path / "release_kernels.h5"
        beach_path = tmp_path / "beach_charge_history.h5"
        dust_output_path = tmp_path / "dust_output.h5"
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
        ReleaseKernels.from_arrays(
            face_id=[0, 1],
            source_position=[[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
            source_normal=[[0.0, 0.0, 1.0], [0.0, 0.0, 1.0]],
            source_area=[1.0, 1.0],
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
        validate_release_kernels_schema(release_path)

        _write_synthetic_dust_output(dust_output_path)
        validate_dust_output_schema(dust_output_path)
        split_output_path = tmp_path / "split_dust_output"
        _write_synthetic_split_dust_output(split_output_path)
        validate_dust_output_schema(split_output_path)


def validate_beach_release_kernel() -> None:
    from drift.prepare.release_kernel import build_simple_release_kernel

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
        release_path = tmp_path / "release_kernels.h5"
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
flux = 2.0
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
        validate_release_kernels_schema(release_path)
        kernel = ReleaseKernels.read(release_path)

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
    if kernel.representative_velocity.shape[0] < 1 or kernel.representative_velocity.shape[1] != kernel.size_bin.size:
        raise AssertionError("representative velocity has unexpected shape")
    if not np.any(kernel.representative_velocity > 0.0):
        raise AssertionError("expected BEACH release to produce positive representative launch speed")
    if kernel.assignment_distance.shape != kernel.assignment_weight.shape:
        raise AssertionError("assignment distance and weight shape mismatch")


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
flux = 1.0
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

[forces]
gravity = false

[source]
flux = 1.0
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
        )
        validate_charging_lut_schema(prepare_dir / "vdist" / "grid" / "charging_lut.h5")
        validate_release_kernels_schema(prepare_dir / "release_kernels" / "release_kernels.h5")
        steps = {step["name"]: step["status"] for step in manifest["steps"]}
        if steps.get("import_grid_vdist_currents") != "done":
            raise AssertionError("prepare pipeline did not import grid vdist currents")
        if steps.get("import_surface_vdist_currents") != "done":
            raise AssertionError("prepare pipeline did not import surface vdist currents")


def _write_synthetic_dust_output(path: Path) -> None:
    import h5py

    with h5py.File(path, "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="dust_output.h5")
        _write_synthetic_particles_and_trajectory(handle)

        shape = (1, 1, 1, 1)
        _write_synthetic_output_grid(handle, shape)
        _write_synthetic_flux_groups(handle, shape)
        _write_synthetic_grid_accumulation(handle, shape)
        _write_synthetic_diagnostics(handle)


def _write_synthetic_split_dust_output(path: Path) -> None:
    import h5py

    path.mkdir()
    shape = (1, 1, 1, 1)

    with h5py.File(path / "dust_trajectories.h5", "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="dust_trajectories.h5")
        _write_synthetic_particles_and_trajectory(handle)

    with h5py.File(path / "dust_flux.h5", "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="dust_flux.h5")
        _write_synthetic_flux_groups(handle, shape)
        records = handle.create_group("records")
        record = records.create_group("record_000000")
        record.create_dataset("step", data=np.asarray([0], dtype=np.int64))
        _write_synthetic_flux_groups(record, shape)

    with h5py.File(path / "accumulation_map.h5", "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="accumulation_map.h5")
        _write_synthetic_grid_accumulation(handle, shape)
        records = handle.create_group("records")
        record = records.create_group("record_000000")
        record.create_dataset("step", data=np.asarray([0], dtype=np.int64))
        _write_synthetic_grid_accumulation(record, shape)

    with h5py.File(path / "drift_diagnostics.h5", "w") as handle:
        write_product_metadata(handle, schema="drift.dust_output", product="drift_diagnostics.h5")
        _write_synthetic_diagnostics(handle)


def _write_synthetic_particles_and_trajectory(handle: Any) -> None:
    particles = handle.create_group("particles")
    particles.create_dataset("particle_id", data=np.asarray([1], dtype=np.int64))
    particles.create_dataset("weight", data=np.asarray([1.0], dtype=np.float64))
    particles.create_dataset("size", data=np.asarray([1.0e-6], dtype=np.float64))
    particles.create_dataset("mass", data=np.asarray([1.0], dtype=np.float64))
    particles.create_dataset("source_face", data=np.asarray([0], dtype=np.int64))
    particles.create_dataset("source_area", data=np.asarray([1.0], dtype=np.float64))
    particles.create_dataset("source_time", data=np.asarray([0.0], dtype=np.float64))
    particles.create_dataset("status", data=np.asarray([b"stuck"]))

    trajectory = handle.create_group("trajectory")
    trajectory.create_dataset("record_count", data=np.asarray([2], dtype=np.int64))
    for name in ["t", "x", "y", "z", "vx", "vy", "vz", "Q", "psi"]:
        trajectory.create_dataset(name, data=np.zeros((1, 2), dtype=np.float64))
    trajectory.create_dataset("cell_id", data=np.zeros((1, 2), dtype=np.int64))


def _write_synthetic_flux_groups(handle: Any, shape: tuple[int, ...]) -> None:
    for group_name, names in {
        "dust_density": ["n_d", "rho_q", "solid_volume_fraction"],
        "dust_flux": ["Gamma_x", "Gamma_y", "Gamma_z"],
        "dust_charge_flux": ["Jx", "Jy", "Jz"],
        "dust_volume_flux": ["Vx", "Vy", "Vz"],
    }.items():
        group = handle.create_group(group_name)
        for name in names:
            group.create_dataset(name, data=np.zeros(shape, dtype=np.float64))


def _write_synthetic_output_grid(handle: Any, shape: tuple[int, ...]) -> None:
    grid = handle.create_group("grid")
    for axis, count in zip(["x", "y", "z"], shape[:3], strict=True):
        grid.create_dataset(axis, data=np.arange(count, dtype=np.float64))


def _write_synthetic_grid_accumulation(handle: Any, shape: tuple[int, ...]) -> None:
    grid = handle.create_group("grid_accumulation")
    for name in GRID_ACCUMULATION_DATASETS:
        grid.create_dataset(name, data=np.zeros(shape, dtype=np.float64))


def _write_synthetic_diagnostics(handle: Any) -> None:
    diagnostics = handle.create_group("diagnostics")
    for name in [
        "total_emission_rate",
        "total_impact_rate",
        "total_escape_rate",
        "active_rate",
        "particle_conservation_error",
        "mean_flight_time",
        "mean_flight_distance",
        "mean_charge",
        "mean_velocity",
    ]:
        diagnostics.create_dataset(name, data=np.asarray(0.0, dtype=np.float64))
    diagnostics.create_dataset(
        "escape_boundary_name",
        data=np.asarray([b"x_min", b"x_max", b"y_min", b"y_max", b"z_min", b"z_max"], dtype="S8"),
    )
    diagnostics.create_dataset("escape_boundary_count", data=np.zeros(6, dtype=np.float64))
    diagnostics.create_dataset("escape_boundary_charge", data=np.zeros(6, dtype=np.float64))


VALIDATION_CASES = {
    "release_sampling": validate_release_sampling,
    "charging_equilibrium": validate_charging_equilibrium,
    "source_scaling": validate_source_scaling,
    "beach_release_kernel": validate_beach_release_kernel,
    "prepare_pipeline": validate_prepare_pipeline,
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
    "validate_beach_release_kernel",
    "validate_charging_equilibrium",
    "validate_hdf5_schema",
    "validate_prepare_pipeline",
    "validate_release_sampling",
    "validate_source_scaling",
]
