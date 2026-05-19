from __future__ import annotations

import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

from drift.bridge.fortran.output import convert_fortran_output
from drift.bridge.fortran.pipeline import prepare_fortran_run
from drift.cli.run import run_simulation
from drift.prepare.workflow import prepare_phase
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
from drift.io.release_kernel import DistributionSpec, ReleaseKernel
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

        raw_path = tmp_path / "fortran_raw"
        _write_synthetic_fortran_raw(raw_path)
        convert_fortran_output(
            input_directory=str(raw_path),
            output_path=str(dust_output_path),
            layout="combined",
        )
        convert_fortran_output(
            input_directory=str(raw_path),
            output_path=str(split_output_path),
            layout="split",
        )
        validate_dust_output_schema(dust_output_path)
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
            charging_lut_path=str(prepare_dir / "vdist" / "grid" / "charging_lut.h5"),
            release_kernel_path=str(prepare_dir / "release_kernel" / "release_kernel.h5"),
            config_path=str(run_config_path),
            output_path=str(output_path),
        )
        validate_dust_output_schema(output_path)
        validate_charging_lut_schema(prepare_dir / "vdist" / "grid" / "charging_lut.h5")
        validate_release_kernel_schema(prepare_dir / "release_kernel" / "release_kernel.h5")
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
    "release_sampling": validate_release_sampling,
    "charging_equilibrium": validate_charging_equilibrium,
    "source_scaling": validate_source_scaling,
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
    "validate_beach_release_kernel",
    "validate_charging_equilibrium",
    "validate_fortran_pipeline_bridge",
    "validate_hdf5_schema",
    "validate_prepare_pipeline",
    "validate_release_sampling",
    "validate_source_scaling",
]
