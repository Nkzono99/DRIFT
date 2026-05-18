from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np

from drift.charging.equilibrium import EquilibriumChargingModel
from drift.cli.run import run_simulation
from drift.cli.analyze import main as analyze_main
from drift.cli.build_release_kernel import build_simple_release_kernel
from drift.cli.validate import VALIDATION_CASES
from drift.io.charging_lut import ChargingLUT
from drift.io.charging_lut import EPSILON_0
from drift.io.beach_history import BeachChargeHistory
from drift.io.field_snapshot import FieldSnapshot
from drift.io.release_kernel import DistributionSpec, ReleaseKernel
from drift.surface.geometry import SurfaceMesh
from drift.surface.signed_distance import segment_triangle_intersection
from drift.trajectory.integrator import STATUS_STUCK, TrajectoryRunConfig, run_particle


def make_surface() -> SurfaceMesh:
    vertices = np.array(
        [
            [-1.0, -1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 1.0, 0.0],
            [-1.0, 1.0, 0.0],
        ],
        dtype=np.float64,
    )
    faces = np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int64)
    return SurfaceMesh.from_arrays(vertices=vertices, faces=faces)


def make_field(electric=(0.0, 0.0, 0.0), surface=None) -> FieldSnapshot:
    x = np.linspace(-1.0, 1.0, 3)
    y = np.linspace(-1.0, 1.0, 3)
    z = np.linspace(0.0, 2.0, 3)
    shape = (x.size, y.size, z.size)
    electric = np.asarray(electric, dtype=np.float64)
    return FieldSnapshot.from_arrays(
        x=x,
        y=y,
        z=z,
        phi=np.zeros(shape, dtype=np.float64),
        electric_x=np.full(shape, electric[0], dtype=np.float64),
        electric_y=np.full(shape, electric[1], dtype=np.float64),
        electric_z=np.full(shape, electric[2], dtype=np.float64),
        surface=surface or make_surface(),
    )


def make_zero_charge_lut(field: FieldSnapshot) -> ChargingLUT:
    node_count = int(np.prod(field.shape))
    psi = np.array([-1.0, 0.0, 1.0], dtype=np.float64)
    return ChargingLUT.from_arrays(
        psi_grid=psi,
        j_e=np.tile(psi, (node_count, 1)),
        j_i=np.zeros((node_count, psi.size), dtype=np.float64),
    )


class FieldSnapshotTests(unittest.TestCase):
    def test_roundtrip_and_interpolation(self) -> None:
        field = make_field(electric=(1.0, 2.0, 3.0))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "field_snapshot.h5"
            field.write(path)
            loaded = FieldSnapshot.read(path)

        np.testing.assert_allclose(loaded.electric_field_at([0.25, -0.25, 0.5]), [1.0, 2.0, 3.0])
        self.assertEqual(loaded.surface.nfaces, 2)


class ChargingTests(unittest.TestCase):
    def test_equilibrium_root_from_lut(self) -> None:
        field = make_field()
        lut = make_zero_charge_lut(field)
        charge, psi = lut.equilibrium_charge(0, 1.0e-6)
        self.assertAlmostEqual(psi, 0.0)
        self.assertAlmostEqual(charge, 0.0)

    def test_relaxation_mode_uses_tau_q(self) -> None:
        field = make_field()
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
            position=np.array([0.0, 0.0, 1.0]),
            velocity=np.array([0.0, 0.0, 0.0]),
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
                gravity=np.array([0.0, 0.0, 0.0]),
                charging_mode="relaxation",
            ),
        )
        q_eq = 4.0 * np.pi * EPSILON_0 * radius * psi_eq
        self.assertAlmostEqual(result.charge[0], 0.0)
        self.assertAlmostEqual(result.charge[-1], q_eq * (1.0 - np.exp(-0.5)))


class BeachHistoryTests(unittest.TestCase):
    def test_roundtrip_and_target_charge(self) -> None:
        history = BeachChargeHistory.from_arrays(
            time=[0.0, 1.0],
            node_position=np.zeros((3, 3), dtype=np.float64),
            element_connectivity=np.array([[0, 1, 2], [0, 2, 1]], dtype=np.int64),
            element_area=[1.0, 2.0],
            object_id=[10, 20],
            q_mesh=np.array([[1.0, 2.0], [3.0, 4.0]], dtype=np.float64),
            phi_mesh=np.zeros((2, 2), dtype=np.float64),
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "beach_charge_history.h5"
            history.write(path)
            loaded = BeachChargeHistory.read(path)
        np.testing.assert_allclose(loaded.target_charge(object_id=20), [2.0, 4.0])

    def test_build_release_kernel_records_beach_target_charge(self) -> None:
        field = make_field()
        history = BeachChargeHistory.from_arrays(
            time=[0.0, 1.0],
            node_position=np.zeros((3, 3), dtype=np.float64),
            element_connectivity=np.array([[0, 1, 2], [0, 2, 1]], dtype=np.int64),
            element_area=[1.0, 2.0],
            object_id=[10, 20],
            q_mesh=np.array([[1.0, 2.0], [3.0, 4.0]], dtype=np.float64),
            phi_mesh=np.zeros((2, 2), dtype=np.float64),
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            beach_path = tmp_path / "beach_charge_history.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernel.h5"
            field.write(field_path)
            history.write(beach_path)
            config_path.write_text(
                """
[beach_postprocess]
target_object_id = 20
launch_height_factor = 10.0

[dust]
size_bins = [1.0e-6]

[source]
J0 = 1.0

[launch]
speed = 0.0
charge = 0.0
""",
                encoding="utf-8",
            )
            build_simple_release_kernel(
                field_path=str(field_path),
                config_path=str(config_path),
                output_path=str(output_path),
                beach_path=str(beach_path),
            )
            kernel = ReleaseKernel.read(output_path)
        np.testing.assert_allclose(kernel.diagnostics["Q_target"], [2.0, 4.0])


class ReleaseKernelTests(unittest.TestCase):
    def test_sampling_uses_emit_area_weights(self) -> None:
        field = make_field()
        kernel = ReleaseKernel.from_arrays(
            face_id=[0, 1],
            size_bin=[0],
            j_emit=np.array([[1.0], [3.0]]),
            launch_height=np.array([[0.1], [0.1]]),
            radius=[1.0e-6],
            velocity=DistributionSpec.constant(0.0),
            charge=DistributionSpec.constant(0.0),
        )
        batch = kernel.sample_launches(
            field,
            n_particles=4000,
            rng=np.random.default_rng(123),
            dust_density=3000.0,
        )
        fraction_face_1 = np.mean(batch.source_face == 1)
        self.assertGreater(fraction_face_1, 0.70)
        self.assertLess(fraction_face_1, 0.80)
        self.assertTrue(np.all(batch.position[:, 2] > 0.0))

    def test_release_kernel_roundtrip_diagnostics(self) -> None:
        kernel = ReleaseKernel.from_arrays(
            face_id=[0],
            size_bin=[0],
            j_emit=np.array([[1.0]]),
            radius=[1.0e-6],
            diagnostics={"Q_target": np.array([1.0, 2.0], dtype=np.float64)},
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "release_kernel.h5"
            kernel.write(path)
            loaded = ReleaseKernel.read(path)
        np.testing.assert_allclose(loaded.diagnostics["Q_target"], [1.0, 2.0])

    def test_direction_histogram_samples_relative_to_surface_normal(self) -> None:
        field = make_field()
        kernel = ReleaseKernel.from_arrays(
            face_id=[0],
            size_bin=[0],
            j_emit=np.array([[1.0]]),
            launch_height=np.array([[0.1]]),
            radius=[1.0e-6],
            velocity=DistributionSpec.constant(1.0),
            direction=DistributionSpec(
                representation="histogram",
                values={
                    "theta_bin_edges": np.array([0.0, 0.05], dtype=np.float64),
                    "phi_bin_edges": np.array([0.0, 2.0 * np.pi], dtype=np.float64),
                    "pdf": np.array([[1.0]], dtype=np.float64),
                },
                attrs={},
            ),
            charge=DistributionSpec.constant(0.0),
        )
        batch = kernel.sample_launches(
            field,
            n_particles=200,
            rng=np.random.default_rng(321),
            dust_density=3000.0,
        )
        normals = field.surface.face_normal[batch.source_face]
        cos_theta = np.sum(batch.velocity * normals, axis=1)
        self.assertTrue(np.all(cos_theta > np.cos(0.05)))


class CollisionTests(unittest.TestCase):
    def test_segment_triangle_intersection(self) -> None:
        triangle = make_surface().triangle(0)
        hit = segment_triangle_intersection(
            np.array([0.0, 0.0, 1.0]),
            np.array([0.0, 0.0, -1.0]),
            triangle,
        )
        self.assertIsNotNone(hit)
        assert hit is not None
        np.testing.assert_allclose(hit.position, [0.0, 0.0, 0.0])

    def test_particle_sticks_on_surface_collision(self) -> None:
        field = make_field()
        lut = make_zero_charge_lut(field)
        model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
        result = run_particle(
            particle_id=0,
            position=np.array([0.0, 0.0, 1.0]),
            velocity=np.array([0.0, 0.0, 0.0]),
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
                gravity=np.array([0.0, 0.0, -1.0]),
            ),
        )
        self.assertEqual(result.status, STATUS_STUCK)
        self.assertIsNotNone(result.impact)

    def test_unsupported_collision_mode_errors(self) -> None:
        field = make_field()
        lut = make_zero_charge_lut(field)
        model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
        with self.assertRaisesRegex(ValueError, "collision_mode"):
            run_particle(
                particle_id=0,
                position=np.array([0.0, 0.0, 1.0]),
                velocity=np.array([0.0, 0.0, 0.0]),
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
                    max_steps=1,
                    max_time=0.05,
                    gravity=np.array([0.0, 0.0, -1.0]),
                    collision_mode="rebound",
                ),
            )


class CliRunTests(unittest.TestCase):
    def test_run_writes_spec_groups(self) -> None:
        field = make_field()
        lut = make_zero_charge_lut(field)
        kernel = ReleaseKernel.from_arrays(
            face_id=[0],
            size_bin=[0],
            j_emit=np.array([[1.0]]),
            launch_height=np.array([[0.5]]),
            radius=[1.0e-6],
            velocity=DistributionSpec.constant(0.0),
            charge=DistributionSpec.constant(0.0),
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            lut_path = tmp_path / "charging_lut.h5"
            kernel_path = tmp_path / "release_kernel.h5"
            config_path = tmp_path / "drift.toml"
            output_path = tmp_path / "dust_output.h5"
            field.write(field_path)
            lut.write(lut_path)
            kernel.write(kernel_path)
            config_path.write_text(
                """
[run]
n_particles = 3
random_seed = 1

[time]
dt = 0.05
max_time = 2.0
max_steps = 80

[dust]
density = 3000.0

[charging]
use_photoemission = false

[photoemission]
Jph0 = 0.0
Eph = 2.0

[forces]
gravity = true

[gravity]
acceleration = [0.0, 0.0, -1.0]

[source]
J0 = 1.0
""",
                encoding="utf-8",
            )
            run_simulation(
                field_path=str(field_path),
                charging_lut_path=str(lut_path),
                release_kernel_path=str(kernel_path),
                config_path=str(config_path),
                output_path=str(output_path),
            )
            with h5py.File(output_path, "r") as handle:
                for group in [
                    "particles",
                    "trajectory",
                    "surface_accumulation",
                    "dust_density",
                    "dust_flux",
                    "diagnostics",
                ]:
                    self.assertIn(group, handle)
                self.assertEqual(handle["particles/particle_id"].shape, (3,))
                self.assertIn("impact_flux", handle["surface_accumulation"])
                self.assertGreater(float(handle["dust_density/n_d"][:].sum()), 0.0)
            analysis_path = tmp_path / "analysis"
            analyze_main(SimpleNamespace(input=str(output_path), field=None, output=str(analysis_path)))
            self.assertTrue((analysis_path / "summary.txt").exists())

    def test_validation_cases_run(self) -> None:
        for name in [
            "uniform_field",
            "release_sampling",
            "surface_collision",
            "charge_relaxation",
            "source_scaling",
            "flux_conservation",
            "accumulation_map",
        ]:
            with self.subTest(name=name):
                VALIDATION_CASES[name]()

    def test_run_writes_split_spec_files(self) -> None:
        field = make_field()
        lut = make_zero_charge_lut(field)
        kernel = ReleaseKernel.from_arrays(
            face_id=[0],
            size_bin=[0],
            j_emit=np.array([[1.0]]),
            launch_height=np.array([[0.5]]),
            radius=[1.0e-6],
            velocity=DistributionSpec.constant(0.0),
            charge=DistributionSpec.constant(0.0),
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            lut_path = tmp_path / "charging_lut.h5"
            kernel_path = tmp_path / "release_kernel.h5"
            config_path = tmp_path / "drift.toml"
            output_dir = tmp_path / "output"
            field.write(field_path)
            lut.write(lut_path)
            kernel.write(kernel_path)
            config_path.write_text(
                """
[run]
n_particles = 2
random_seed = 1

[time]
dt = 0.05
max_time = 2.0
max_steps = 80

[dust]
density = 3000.0

[charging]
use_photoemission = false

[photoemission]
Jph0 = 0.0
Eph = 2.0

[forces]
gravity = true

[gravity]
acceleration = [0.0, 0.0, -1.0]

[source]
J0 = 1.0

[output]
layout = "split"
""",
                encoding="utf-8",
            )
            run_simulation(
                field_path=str(field_path),
                charging_lut_path=str(lut_path),
                release_kernel_path=str(kernel_path),
                config_path=str(config_path),
                output_path=str(output_dir),
            )
            for name in [
                "dust_trajectories.h5",
                "dust_flux.h5",
                "accumulation_map.h5",
                "drift_diagnostics.h5",
            ]:
                self.assertTrue((output_dir / name).exists(), name)
            with h5py.File(output_dir / "drift_diagnostics.h5", "r") as handle:
                self.assertIn("total_emission_rate", handle["diagnostics"])
            analysis_path = tmp_path / "split_analysis"
            analyze_main(SimpleNamespace(input=str(output_dir), field=None, output=str(analysis_path)))
            self.assertTrue((analysis_path / "summary.txt").exists())


if __name__ == "__main__":
    unittest.main()
