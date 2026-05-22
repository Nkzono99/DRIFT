from __future__ import annotations

import tempfile
from pathlib import Path

import numpy as np

from .fixtures import surface_field as _surface_field

from drift.io.beach_history import BeachChargeHistory
from drift.io.hdf5_schema import validate_release_kernels_schema
from drift.io.release_kernel import ReleaseKernels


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


def validate_beach_release_kernel() -> None:
    from drift.prepare.release import build_simple_release_kernel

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


__all__ = [
    "validate_beach_release_kernel",
    "validate_release_sampling",
    "validate_source_scaling",
]
