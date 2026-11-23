from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
import tempfile
import tomllib
import unittest
from pathlib import Path
from unittest import mock

import h5py
import numpy as np

from drift import Drift
from drift.charging.equilibrium import EquilibriumChargingModel
from drift.charging.raycast_photoemission import PhotoelectronRaycastModel, sun_direction_from_angles
from drift.cli import build_parser
from drift.cli.build_kernels import build_charging_kernels, build_release_kernels
from drift.cli.build_kernels import main as build_kernels_main
from drift.cli.import_mpiemses import main as import_mpiemses_main
from drift.cli.init import init_workspace
from drift.cli.inspect.beach import inspect_beach
from drift.cli.inspect.charging_lut import inspect_charging_lut
from drift.cli.inspect.field import inspect_field
from drift.cli.inspect.prepare import inspect_prepare
from drift.cli.inspect.release_kernels import inspect_release_kernels
from drift.cli.validation import VALIDATION_CASES
from drift.io.charging_lut import ChargingLUT
from drift.io.charging_lut import EPSILON_0
from drift.io.beach_history import BeachChargeHistory
from drift.io.emses_units import EmsesUnitSystem
from drift.io.field_snapshot import FieldSnapshot, FinboundPrimitive
from drift.io.hdf5_schema import (
    validate_beach_charge_history_schema,
    validate_charging_lut_schema,
    validate_dust_output_schema,
    validate_field_snapshot_schema,
    validate_release_kernels_schema,
)
from drift.io.mpiemses import load_mpiemses_field_snapshot
from drift.io.mpiemses_geometry import (
    SUPPORTED_MPIEMSES_BOUNDARY_MESH_TYPES,
    import_plasma_toml_boundaries,
    import_plasma_toml_finbound_primitives,
)
from drift.io.release_launch_model import LaunchModelTable
from drift.io.release_kernel import DistributionSpec, ReleaseKernels
from drift.prepare.beach import build_beach_case_plan
from drift.prepare.release import build_simple_release_kernel
from drift.prepare.vdist import build_vdist_jobs, velocity_range_config_from_mapping
from drift.prepare.vdist import build_vdist_runlist
from drift.prepare.vdist import collect_vdist_currents
from drift.prepare.vdist import import_vdist_currents
from drift.prepare.vdist import run_vdist_runlist
from drift.prepare.workflow import prepare_phase
from drift.release.adhesion import AdhesionModel
from drift.surface.geometry import SurfaceMesh
from drift.surface.mesh_primitives import rectangle_plane
from drift.surface.signed_distance import first_surface_intersection


def _install_fake_emout_for_tests() -> None:
    if "emout" in sys.modules:
        return
    try:
        __import__("emout")
        return
    except ImportError:
        pass

    class FakeTranslator:
        def __init__(self, scale: float) -> None:
            self.scale = scale

        def reverse(self, value: float) -> float:
            return float(value) * self.scale

    class FakeUnit:
        def __init__(self, dx: float, to_c: float) -> None:
            c = 299792458.0
            elemchg = 1.602176634e-19
            massele = 9.1093837015e-31
            eps0 = 8.8541878128e-12
            qm_e = elemchg / massele
            velocity = c / float(to_c)
            length = float(dx)
            time = length / velocity
            mass = eps0 * length**3 / (qm_e**2 * time**2)
            charge = mass * qm_e
            electric_field = velocity**2 / (qm_e * length)
            magnetic_field = velocity / (qm_e * length)
            potential = electric_field * length
            charge_density = charge / length**3
            current_density = charge * velocity / length**3
            self.length = FakeTranslator(length)
            self.t = FakeTranslator(time)
            self.v = FakeTranslator(velocity)
            self.m = FakeTranslator(mass)
            self.q = FakeTranslator(charge)
            self.E = FakeTranslator(electric_field)
            self.B = FakeTranslator(magnetic_field)
            self.phi = FakeTranslator(potential)
            self.rho = FakeTranslator(charge_density)
            self.J = FakeTranslator(current_density)

    class FakeEmout:
        def __init__(self, directory: Path, *, input_path: Path, output_directory: Path) -> None:
            del directory, output_directory
            with Path(input_path).open("rb") as handle:
                data = tomllib.load(handle)
            conversion = data.get("meta", {}).get("unit_conversion", {})
            self.unit = FakeUnit(conversion["dx"], conversion["to_c"])

    fake_emout = type(sys)("emout")
    fake_emout.Emout = FakeEmout
    sys.modules["emout"] = fake_emout


_install_fake_emout_for_tests()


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


def make_charged_surface(surface_charge_density: float) -> SurfaceMesh:
    surface = make_surface()
    return SurfaceMesh.from_arrays(
        vertices=surface.vertices,
        faces=surface.faces,
        face_center=surface.face_center,
        face_area=surface.face_area,
        face_normal=surface.face_normal,
        surface_charge_density=np.full(surface.nfaces, surface_charge_density, dtype=np.float64),
    )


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


def _quote_command_arg(value: str) -> str:
    return subprocess.list2cmdline([str(value)])


def _python_script_command(script: Path, *args: str) -> str:
    parts = [_quote_command_arg(sys.executable), _quote_command_arg(str(script)), *args]
    return " ".join(parts)


def _decode_h5_attr(value: object) -> str:
    return value.decode("utf-8") if isinstance(value, bytes) else str(value)


def assert_product_metadata(testcase: unittest.TestCase, path: Path, schema: str, product: str) -> None:
    with h5py.File(path, "r") as handle:
        testcase.assertEqual(_decode_h5_attr(handle.attrs["schema"]), schema)
        testcase.assertEqual(_decode_h5_attr(handle.attrs["schema_version"]), "0.1.0-dev")
        testcase.assertEqual(_decode_h5_attr(handle.attrs["schema_status"]), "draft")
        testcase.assertEqual(_decode_h5_attr(handle.attrs["product"]), product)
        testcase.assertEqual(_decode_h5_attr(handle.attrs["unit_system"]), "SI")


class CliParserTests(unittest.TestCase):
    def test_parser_accepts_prepare_fortran_analysis_and_inspect_entry_points(self) -> None:
        parser = build_parser()
        cases = [
            (
                [
                    "tool", "prepare",
                    "--config",
                    "drift.toml",
                    "--output",
                    "prepare",
                    "--plasma-toml",
                    "plasma.toml",
                    "--vdist-targets",
                    "both",
                    "--beach-representative-count",
                    "8",
                    "--execute",
                    "--run-vdist",
                ],
                "prepare",
            ),
            (["prepare"], "prepare"),
            (["init", "drift_case"], "init"),
            (["scaffold"], "scaffold"),
            (["pre-sim"], "pre-sim"),
            (["build-kernels", "--interpolation-neighbors", "2"], "build-kernels"),
            (["build-charging-kernels", "--interpolation-neighbors", "2"], "build-charging-kernels"),
            (["build-release-kernels", "--beach", "beach_charge_history.h5"], "build-release-kernels"),
            (["import-mpiemses", "MPIEMSES3D_RUN"], "import-mpiemses"),
            (
                [
                    "import-vdist-currents",
                    "--input",
                    "currents.csv",
                    "--output",
                    "charging_lut.h5",
                    "--field",
                    "field_snapshot.h5",
                    "--interpolation-neighbors",
                    "2",
                ],
                "import-vdist-currents",
            ),
            (["inspect-field"], "inspect-field"),
            (
                ["inspect-release-kernels", "--input", "release_kernels.h5", "--field", "field_snapshot.h5"],
                "inspect-release-kernels",
            ),
            (
                [
                    "build-beach-case-plan",
                    "--field",
                    "field_snapshot.h5",
                    "--output",
                    "beach_case_plan.csv",
                    "--representative-count",
                    "8",
                    "--velocity-distribution",
                    "surface_velocity_distribution.h5",
                ],
                "build-beach-case-plan",
            ),
            (
                [
                    "build-beach-case-work",
                    "--plan",
                    "beach_case_plan.csv",
                    "--workdir",
                    "prepare/release_kernels/work",
                ],
                "build-beach-case-work",
            ),
            (["analyze", "--input", "dust_output", "--output", "analysis"], "analyze"),
            (
                ["plot-surface", "--input", "dust_output", "--field", "field_snapshot.h5", "--output", "plot.png"],
                "plot-surface",
            ),
        ]
        for argv, command in cases:
            with self.subTest(command=command):
                args = parser.parse_args(argv)
                self.assertEqual(getattr(args, "tool_command", args.command), command)
        self.assertEqual(parser.parse_args(["scaffold"]).vdist_targets, "both")
        self.assertEqual(parser.parse_args(["tool", "prepare"]).vdist_targets, "both")


class FieldSnapshotTests(unittest.TestCase):
    def test_roundtrip_and_interpolation(self) -> None:
        field = FieldSnapshot.from_arrays(
            x=np.linspace(-1.0, 1.0, 3),
            y=np.linspace(-1.0, 1.0, 3),
            z=np.linspace(0.0, 2.0, 3),
            phi=np.zeros((3, 3, 3), dtype=np.float64),
            electric_x=np.ones((3, 3, 3), dtype=np.float64),
            electric_y=np.full((3, 3, 3), 2.0, dtype=np.float64),
            electric_z=np.full((3, 3, 3), 3.0, dtype=np.float64),
            magnetic_x=np.full((3, 3, 3), 4.0, dtype=np.float64),
            magnetic_y=np.full((3, 3, 3), 5.0, dtype=np.float64),
            magnetic_z=np.full((3, 3, 3), 6.0, dtype=np.float64),
            surface=make_surface(),
            space_charge_density=np.full((3, 3, 3), 4.0, dtype=np.float64),
            accumulated_charge_density=np.full((3, 3, 3), 1.0, dtype=np.float64),
            finbound_primitives=(FinboundPrimitive(kind="plane_z", tag=7, params=(0.0,)),),
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "field_snapshot.h5"
            field.write(path)
            validate_field_snapshot_schema(path)
            loaded = FieldSnapshot.read(path)
            with h5py.File(path, "a") as handle:
                del handle["surface/face_center"]
            with self.assertRaises(KeyError):
                FieldSnapshot.read(path)
            field.write(path)
            with h5py.File(path, "a") as handle:
                del handle["geometry/finbound/tag"]
            with self.assertRaisesRegex(ValueError, "finbound.*tag"):
                FieldSnapshot.read(path)

        np.testing.assert_allclose(loaded.electric_field_at([0.25, -0.25, 0.5]), [1.0, 2.0, 3.0])
        np.testing.assert_allclose(loaded.magnetic_field_at([0.25, -0.25, 0.5]), [4.0, 5.0, 6.0])
        self.assertEqual(loaded.surface.nfaces, 2)
        np.testing.assert_allclose(loaded.space_charge_density, 4.0)
        np.testing.assert_allclose(loaded.accumulated_charge_density, 1.0)
        self.assertEqual(loaded.finbound_primitives[0].kind, "plane_z")
        self.assertEqual(loaded.finbound_primitives[0].tag, 7)
        np.testing.assert_allclose(loaded.finbound_primitives[0].params[0], 0.0)

    def test_electric_component_offsets(self) -> None:
        i, j, k = np.indices((2, 2, 2), dtype=np.float64)
        base = i + 2.0 * j + 4.0 * k
        field = FieldSnapshot.from_arrays(
            x=[0.0, 1.0],
            y=[0.0, 1.0],
            z=[0.0, 1.0],
            phi=base,
            electric_x=base,
            electric_y=10.0 * base,
            electric_z=100.0 * base,
            surface=SurfaceMesh.empty(),
            electric_x_offset=[0.50, 0.10, 0.20],
            electric_y_offset=[0.25, 0.50, 0.30],
            electric_z_offset=[0.15, 0.35, 0.50],
        )
        np.testing.assert_allclose(field.electric_field_at([1.0, 0.6, 0.7]), [3.5, 25.5, 215.0])
        np.testing.assert_allclose(
            field.electric_field_at_many([[1.0, 0.6, 0.7], [1.0, 0.6, 0.7]]),
            [[3.5, 25.5, 215.0], [3.5, 25.5, 215.0]],
        )
        self.assertAlmostEqual(field.phi_at([1.0, 0.6, 0.7]), 5.0)
        np.testing.assert_allclose(field.phi_at_many([[1.0, 0.6, 0.7], [0.0, 0.5, 0.25]]), [5.0, 2.0])

    def test_grid_node_ids_use_x_fast_order(self) -> None:
        field = FieldSnapshot.from_arrays(
            x=[0.0, 1.0],
            y=[0.0, 1.0, 2.0],
            z=[0.0, 1.0],
            phi=np.zeros((2, 3, 2), dtype=np.float64),
            electric_x=np.zeros((2, 3, 2), dtype=np.float64),
            electric_y=np.zeros((2, 3, 2), dtype=np.float64),
            electric_z=np.zeros((2, 3, 2), dtype=np.float64),
            surface=SurfaceMesh.empty(),
        )
        self.assertEqual(field.linear_grid_node_index(1, 2, 1), 11)
        self.assertEqual(field.nearest_grid_node_index([1.0, 2.0, 1.0]), 11)
        nodes, weights = field.grid_interpolation_weights([0.5, 0.5, 0.0])
        self.assertEqual(set(nodes.tolist()), {0, 1, 2, 3})
        self.assertAlmostEqual(float(np.sum(weights)), 1.0)

    def test_inspect_field_reports_offsets_boundaries_and_charge_components(self) -> None:
        field = FieldSnapshot.from_arrays(
            x=[0.0, 1.0],
            y=[0.0, 1.0],
            z=[0.0],
            phi=np.zeros((2, 2, 1), dtype=np.float64),
            electric_x=np.ones((2, 2, 1), dtype=np.float64),
            electric_y=np.full((2, 2, 1), 2.0, dtype=np.float64),
            electric_z=np.full((2, 2, 1), 3.0, dtype=np.float64),
            surface=make_surface(),
            space_charge_density=np.ones((2, 2, 1), dtype=np.float64),
            accumulated_charge_density=np.full((2, 2, 1), 2.0, dtype=np.float64),
            electric_x_offset=[0.5, 0.0, 0.0],
            periodic_axes=[1, 0, 0],
            field_boundary_mode=[0, 1, 2],
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "field_snapshot.h5"
            summary_path = Path(tmp) / "field_summary.json"
            field.write(path)
            summary = inspect_field(input_path=str(path), output_path=str(summary_path))
            summary_written = summary_path.exists()
        self.assertEqual(summary["grid_shape"], [2, 2, 1])
        self.assertEqual(summary["periodic_axes"], [True, False, False])
        self.assertEqual(summary["electric_offsets"]["Ex"], [0.5, 0.0, 0.0])
        self.assertEqual(summary["magnetic_offsets"]["Bx"], [0.0, 0.0, 0.0])
        self.assertEqual(summary["field_boundary_mode"], [0, 1, 2])
        self.assertEqual(summary["charge"]["space_charge_sum"], 4.0)
        self.assertTrue(summary_written)

    def test_periodic_axes_wrap_positions_for_lookup(self) -> None:
        field = FieldSnapshot.from_arrays(
            x=[-1.0, 0.0, 1.0],
            y=[0.0],
            z=[0.0],
            phi=np.zeros((3, 1, 1), dtype=np.float64),
            electric_x=np.array([[[1.0]], [[2.0]], [[3.0]]], dtype=np.float64),
            electric_y=np.zeros((3, 1, 1), dtype=np.float64),
            electric_z=np.zeros((3, 1, 1), dtype=np.float64),
            surface=SurfaceMesh.empty(),
            periodic_axes=[1, 0, 0],
        )
        np.testing.assert_allclose(field.wrap_periodic([1.25, 0.0, 0.0]), [-0.75, 0.0, 0.0])
        self.assertTrue(field.contains_nonperiodic([10.0, 0.0, 0.0]))
        np.testing.assert_allclose(field.electric_field_at([1.25, 0.0, 0.0]), [1.25, 0.0, 0.0])

    def test_build_vdist_jobs_exports_grid_and_surface_targets(self) -> None:
        field = FieldSnapshot.from_arrays(
            x=[0.0, 1.0],
            y=[0.0],
            z=[0.0],
            phi=np.array([[[1.0]], [[2.0]]], dtype=np.float64),
            electric_x=np.ones((2, 1, 1), dtype=np.float64),
            electric_y=np.full((2, 1, 1), 2.0, dtype=np.float64),
            electric_z=np.full((2, 1, 1), 3.0, dtype=np.float64),
            surface=make_surface(),
            space_charge_density=np.full((2, 1, 1), 4.0, dtype=np.float64),
            accumulated_charge_density=np.full((2, 1, 1), 5.0, dtype=np.float64),
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = tmp_path / "vdist_jobs.csv"
            field.write(field_path)
            build_vdist_jobs(field_path=str(field_path), output_path=str(jobs_path), targets="both")
            lines = jobs_path.read_text(encoding="utf-8").strip().splitlines()
        self.assertIn("target_kind,target_id", lines[0])
        self.assertEqual(len(lines), 1 + 2 + field.surface.nfaces)
        self.assertTrue(any(line.startswith("grid,0,") for line in lines[1:]))
        self.assertTrue(any(line.startswith("surface,0,") for line in lines[1:]))

    def test_build_vdist_jobs_caps_grid_targets_by_default(self) -> None:
        nx = 9000
        shape = (nx, 1, 1)
        field = FieldSnapshot.from_arrays(
            x=np.linspace(0.0, 1.0, nx),
            y=[0.0],
            z=[0.0],
            phi=np.zeros(shape, dtype=np.float64),
            electric_x=np.ones(shape, dtype=np.float64),
            electric_y=np.zeros(shape, dtype=np.float64),
            electric_z=np.zeros(shape, dtype=np.float64),
            surface=SurfaceMesh.empty(),
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            capped_path = tmp_path / "capped_jobs.csv"
            all_path = tmp_path / "all_jobs.csv"
            field.write(field_path)
            build_vdist_jobs(field_path=str(field_path), output_path=str(capped_path), targets="grid")
            build_vdist_jobs(
                field_path=str(field_path),
                output_path=str(all_path),
                targets="grid",
                grid_selection="all",
            )
            capped_rows = capped_path.read_text(encoding="utf-8").strip().splitlines()
            all_rows = all_path.read_text(encoding="utf-8").strip().splitlines()

        self.assertEqual(len(capped_rows), 1 + 8192)
        self.assertEqual(len(all_rows), 1 + nx)

    def test_build_vdist_jobs_caps_surface_targets(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = tmp_path / "vdist_jobs.csv"
            field.write(field_path)
            build_vdist_jobs(
                field_path=str(field_path),
                output_path=str(jobs_path),
                targets="surface",
                max_surface_targets=1,
            )
            with jobs_path.open("r", encoding="utf-8", newline="") as stream:
                rows = list(csv.DictReader(stream))

        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["target_kind"], "surface")

    def test_build_vdist_jobs_uses_offset_electric_interpolation(self) -> None:
        field = FieldSnapshot.from_arrays(
            x=[0.0, 1.0],
            y=[0.0],
            z=[0.0],
            phi=np.zeros((2, 1, 1), dtype=np.float64),
            electric_x=np.array([[[10.0]], [[20.0]]], dtype=np.float64),
            electric_y=np.zeros((2, 1, 1), dtype=np.float64),
            electric_z=np.zeros((2, 1, 1), dtype=np.float64),
            surface=SurfaceMesh.empty(),
            electric_x_offset=[0.5, 0.0, 0.0],
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = tmp_path / "vdist_jobs.csv"
            field.write(field_path)
            build_vdist_jobs(field_path=str(field_path), output_path=str(jobs_path), targets="grid")
            with jobs_path.open("r", encoding="utf-8", newline="") as stream:
                rows = list(csv.DictReader(stream))

        row_by_target = {int(row["target_id"]): row for row in rows}
        self.assertEqual(float(row_by_target[0]["Ex"]), 10.0)
        self.assertEqual(float(row_by_target[1]["Ex"]), 15.0)

    def test_import_vdist_currents_builds_charging_lut(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            currents_path = tmp_path / "vdist_currents.csv"
            lut_path = tmp_path / "charging_lut.h5"
            currents_path.write_text(
                "node,target_kind,target_id,psi,j_e,j_i,j_photo,tau_Q,statistical_error\n"
                "0,grid,0,-1.0,-2.0,1.0,0.0,0.5,0.01\n"
                "0,grid,0,0.0,-1.0,1.0,0.0,0.5,0.02\n"
                "0,grid,0,1.0,0.0,1.0,0.0,0.5,0.03\n"
                "1,grid,1,-1.0,-3.0,1.0,1.0,1.5,0.04\n"
                "1,grid,1,0.0,-2.0,1.0,1.0,1.5,0.05\n"
                "1,grid,1,1.0,-1.0,1.0,1.0,1.5,0.06\n",
                encoding="utf-8",
            )
            import_vdist_currents(input_path=str(currents_path), output_path=str(lut_path))
            validate_charging_lut_schema(lut_path)
            summary_path = tmp_path / "charging_lut_summary.json"
            summary = inspect_charging_lut(input_path=str(lut_path), output_path=str(summary_path))
            summary_written = summary_path.exists()
            lut = ChargingLUT.read(lut_path)
        self.assertEqual(lut.node_count, 2)
        self.assertEqual(summary["node_count"], 2)
        self.assertEqual(summary["psi_count"], 3)
        self.assertTrue(summary["has_tau_Q"])
        self.assertTrue(summary["has_j_photo"])
        self.assertTrue(summary["has_equilibrium_status"])
        self.assertTrue(summary_written)
        np.testing.assert_allclose(lut.psi_grid, [-1.0, 0.0, 1.0])
        np.testing.assert_allclose(lut.electron_current_density[1], [-3.0, -2.0, -1.0])
        np.testing.assert_allclose(lut.photoelectron_current_density[1], [1.0, 1.0, 1.0])
        np.testing.assert_allclose(lut.total_current_density[1], [-1.0, 0.0, 1.0])
        np.testing.assert_allclose(lut.tau_q, [0.5, 1.5])
        np.testing.assert_allclose(lut.psi_eq, [0.0, 0.0])
        np.testing.assert_array_equal(lut.equilibrium_status, [0, 0])
        self.assertEqual(summary["equilibrium_status_counts"], {"0": 2})

    def test_import_vdist_currents_flags_no_equilibrium_crossing(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            currents_path = tmp_path / "vdist_currents.csv"
            lut_path = tmp_path / "charging_lut.h5"
            currents_path.write_text(
                "node,target_kind,target_id,psi,j_e,j_i\n"
                "0,grid,0,-1.0,1.0,0.0\n"
                "0,grid,0,0.0,2.0,0.0\n"
                "0,grid,0,1.0,3.0,0.0\n",
                encoding="utf-8",
            )
            import_vdist_currents(input_path=str(currents_path), output_path=str(lut_path))
            lut = ChargingLUT.read(lut_path)
            summary = inspect_charging_lut(input_path=str(lut_path))

        np.testing.assert_allclose(lut.psi_eq, [-1.0])
        np.testing.assert_array_equal(lut.equilibrium_status, [1])
        self.assertEqual(summary["equilibrium_status_counts"], {"1": 1})

    def test_import_vdist_currents_flags_multiple_equilibrium_crossings(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            currents_path = tmp_path / "vdist_currents.csv"
            lut_path = tmp_path / "charging_lut.h5"
            currents_path.write_text(
                "node,target_kind,target_id,psi,j_e,j_i\n"
                "0,grid,0,-1.0,-1.0,0.0\n"
                "0,grid,0,0.0,1.0,0.0\n"
                "0,grid,0,1.0,-1.0,0.0\n"
                "0,grid,0,2.0,1.0,0.0\n",
                encoding="utf-8",
            )
            import_vdist_currents(input_path=str(currents_path), output_path=str(lut_path))
            lut = ChargingLUT.read(lut_path)

        np.testing.assert_allclose(lut.psi_eq, [0.5])
        np.testing.assert_array_equal(lut.equilibrium_status, [2])

    def test_import_vdist_currents_computes_missing_equilibrium_metadata_per_node(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            currents_path = tmp_path / "vdist_currents.csv"
            lut_path = tmp_path / "charging_lut.h5"
            currents_path.write_text(
                "node,target_kind,target_id,psi,j_e,j_i,psi_eq,equilibrium_status\n"
                "0,grid,0,-1.0,-1.0,0.0,0.25,2\n"
                "0,grid,0,0.0,1.0,0.0,0.25,2\n"
                "0,grid,0,1.0,-1.0,0.0,0.25,2\n"
                "1,grid,1,-1.0,2.0,0.0,,\n"
                "1,grid,1,0.0,1.0,0.0,,\n"
                "1,grid,1,1.0,-1.0,0.0,,\n",
                encoding="utf-8",
            )
            import_vdist_currents(input_path=str(currents_path), output_path=str(lut_path))
            lut = ChargingLUT.read(lut_path)

        np.testing.assert_allclose(lut.psi_eq, [0.25, 0.5])
        np.testing.assert_array_equal(lut.equilibrium_status, [2, 0])

    def test_import_vdist_currents_converts_emses_units_to_si(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            currents_path = tmp_path / "vdist_currents.csv"
            lut_path = tmp_path / "charging_lut.h5"
            plasma_toml = tmp_path / "plasma.toml"
            plasma_toml.write_text("[meta.unit_conversion]\ndx = 0.5\nto_c = 1000.0\n", encoding="utf-8")
            units = EmsesUnitSystem.from_toml_file(plasma_toml)
            currents_path.write_text(
                "node,target_kind,target_id,psi,j_e,j_i,tau_Q,psi_eq\n"
                "0,grid,0,-1.0,-2.0,1.0,0.5,0.25\n"
                "0,grid,0,0.0,-1.0,1.0,0.5,0.25\n",
                encoding="utf-8",
            )
            import_vdist_currents(
                input_path=str(currents_path),
                output_path=str(lut_path),
                input_unit_system="emses",
                plasma_toml=str(plasma_toml),
            )
            lut = ChargingLUT.read(lut_path)

        np.testing.assert_allclose(lut.psi_grid, [-units.potential, 0.0])
        np.testing.assert_allclose(lut.electron_current_density[0], np.array([-2.0, -1.0]) * units.current_density)
        np.testing.assert_allclose(lut.ion_current_density[0], np.array([1.0, 1.0]) * units.current_density)
        np.testing.assert_allclose(lut.tau_q, [0.5 * units.time])
        np.testing.assert_allclose(lut.psi_eq, [0.25 * units.potential])

    def test_import_vdist_currents_rejects_legacy_alias_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            currents_path = tmp_path / "legacy_currents.csv"
            currents_path.write_text(
                "target_id,psi,electron_current_density,ion_current_density\n"
                "0,0.0,-1.0,1.0\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "missing required columns: node, target_kind, j_e, j_i"):
                import_vdist_currents(
                    input_path=str(currents_path),
                    output_path=str(tmp_path / "charging_lut.h5"),
                )

    def test_import_vdist_currents_rejects_unknown_current_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            currents_path = tmp_path / "vdist_currents.csv"
            currents_path.write_text(
                "node,target_kind,target_id,psi,j_e,j_i,electron_current_density\n"
                "0,grid,0,0.0,-1.0,1.0,-1.0\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "unknown columns: electron_current_density"):
                import_vdist_currents(
                    input_path=str(currents_path),
                    output_path=str(tmp_path / "charging_lut.h5"),
                )

    def test_build_vdist_jobs_converts_si_field_to_emses_units(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            plasma_toml = tmp_path / "plasma.toml"
            plasma_toml.write_text("[meta.unit_conversion]\ndx = 0.5\nto_c = 1000.0\n", encoding="utf-8")
            units = EmsesUnitSystem.from_toml_file(plasma_toml)
            shape = (1, 1, 1)
            field = FieldSnapshot.from_arrays(
                x=[1.0 * units.length],
                y=[2.0 * units.length],
                z=[3.0 * units.length],
                phi=np.full(shape, 4.0 * units.potential, dtype=np.float64),
                electric_x=np.full(shape, 5.0 * units.electric_field, dtype=np.float64),
                electric_y=np.full(shape, 6.0 * units.electric_field, dtype=np.float64),
                electric_z=np.full(shape, 7.0 * units.electric_field, dtype=np.float64),
                space_charge_density=np.full(shape, 8.0 * units.charge_density, dtype=np.float64),
                accumulated_charge_density=np.full(shape, 9.0 * units.charge_density, dtype=np.float64),
                surface=make_surface(),
            )
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = tmp_path / "vdist_jobs.csv"
            field.write(field_path)
            build_vdist_jobs(
                field_path=str(field_path),
                output_path=str(jobs_path),
                targets="grid",
                input_unit_system="emses",
                plasma_toml=str(plasma_toml),
            )
            with jobs_path.open("r", encoding="utf-8", newline="") as stream:
                row = next(csv.DictReader(stream))

        self.assertEqual(row["target_kind"], "grid")
        self.assertAlmostEqual(float(row["x"]), 1.0)
        self.assertAlmostEqual(float(row["y"]), 2.0)
        self.assertAlmostEqual(float(row["z"]), 3.0)
        self.assertAlmostEqual(float(row["phi"]), 4.0)
        self.assertAlmostEqual(float(row["Ex"]), 5.0)
        self.assertAlmostEqual(float(row["Ey"]), 6.0)
        self.assertAlmostEqual(float(row["Ez"]), 7.0)
        self.assertAlmostEqual(float(row["space_charge_density"]), 8.0)
        self.assertAlmostEqual(float(row["accumulated_charge_density"]), 9.0)

    def test_build_vdist_runlist_writes_json_inputs(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = tmp_path / "vdist_jobs.csv"
            runlist_path = tmp_path / "vdist_runlist.csv"
            field.write(field_path)
            build_vdist_jobs(field_path=str(field_path), output_path=str(jobs_path), targets="surface")
            build_vdist_runlist(
                jobs_path=str(jobs_path),
                output_path=str(runlist_path),
                command_template=(
                    "python solve.py --input {input_json_q} "
                    "--output {output_csv_q} --target {target_id}"
                ),
                psi_grid=[-1.0, 0.0, 1.0],
            )
            rows = runlist_path.read_text(encoding="utf-8").strip().splitlines()
            first_input = tmp_path / "work" / "job_000000" / "input.json"
            first_script = tmp_path / "work" / "job_000000" / "job.sh"
            first_payload = json.loads(first_input.read_text(encoding="utf-8"))
            first_script_text = first_script.read_text(encoding="utf-8")
        self.assertEqual(
            rows[0],
            "job_id,target_job_id,target_kind,target_id,species_name,species_index,"
            "species_charge,species_mass,input_json,output_csv,workdir,command",
        )
        self.assertIn("./job.sh", rows[1])
        self.assertIn("--target 0", first_script_text)
        self.assertEqual(first_payload["target"]["target_kind"], "surface")
        self.assertEqual(first_payload["psi_grid"], [-1.0, 0.0, 1.0])

    def test_build_vdist_runlist_expands_velocity_species(self) -> None:
        field = make_field(surface=make_surface())
        velocity_config = velocity_range_config_from_mapping(
            {
                "enabled": True,
                "reference": "z_upper",
                "species": [
                    {
                        "name": "ambient_electron",
                        "species_index": 0,
                        "charge": -1.0,
                        "mass": 1.0,
                        "speed_quantile": 2.0,
                    },
                    {
                        "name": "boundary_photoelectron",
                        "species_index": 2,
                        "charge": -1.0,
                        "mass": 1.0,
                        "speed_quantile": 3.0,
                    },
                    {
                        "name": "ion",
                        "species_index": 1,
                        "charge": 1.0,
                        "mass": 2.0,
                        "speed_quantile": 1.0,
                    },
                ],
            }
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = tmp_path / "vdist_jobs.csv"
            runlist_path = tmp_path / "vdist_runlist.csv"
            field.write(field_path)
            build_vdist_jobs(
                field_path=str(field_path),
                output_path=str(jobs_path),
                targets="surface",
                velocity_range_config=velocity_config,
                max_surface_targets=1,
            )
            build_vdist_runlist(
                jobs_path=str(jobs_path),
                output_path=str(runlist_path),
                command_template="python solve.py --species {species_index} --input {input_json_q}",
                psi_grid=[0.0],
            )
            with runlist_path.open("r", encoding="utf-8", newline="") as stream:
                rows = list(csv.DictReader(stream))
            payload = json.loads((tmp_path / "work" / "job_000001" / "input.json").read_text(encoding="utf-8"))
            script_text = (tmp_path / "work" / "job_000001" / "job.sh").read_text(encoding="utf-8")

        self.assertEqual(len(rows), 3)
        self.assertEqual([row["target_job_id"] for row in rows], ["0", "0", "0"])
        self.assertEqual([row["species_name"] for row in rows], ["ambient_electron", "boundary_photoelectron", "ion"])
        self.assertEqual([row["species_index"] for row in rows], ["0", "2", "1"])
        self.assertEqual(payload["species"]["name"], "boundary_photoelectron")
        self.assertEqual(payload["species"]["species_index"], 2)
        self.assertEqual(len(payload["target"]["velocity_range"]["species"]), 1)
        self.assertEqual(payload["target"]["velocity_range"]["species"][0]["name"], "boundary_photoelectron")
        self.assertIn("--species 2", script_text)

    def test_build_vdist_runlist_converts_si_psi_grid_to_emses_units(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            plasma_toml = tmp_path / "plasma.toml"
            plasma_toml.write_text("[meta.unit_conversion]\ndx = 0.5\nto_c = 1000.0\n", encoding="utf-8")
            units = EmsesUnitSystem.from_toml_file(plasma_toml)
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = tmp_path / "vdist_jobs.csv"
            runlist_path = tmp_path / "vdist_runlist.csv"
            field.write(field_path)
            build_vdist_jobs(
                field_path=str(field_path),
                output_path=str(jobs_path),
                targets="surface",
                input_unit_system="emses",
                plasma_toml=str(plasma_toml),
            )
            build_vdist_runlist(
                jobs_path=str(jobs_path),
                output_path=str(runlist_path),
                psi_grid=[-1.0 * units.potential, 0.0],
                input_unit_system="emses",
                plasma_toml=str(plasma_toml),
            )
            payload = json.loads((tmp_path / "work" / "job_000000" / "input.json").read_text(encoding="utf-8"))

        self.assertEqual(payload["unit_system"], "emses")
        self.assertEqual(payload["psi_grid"], [-1.0, 0.0])

    def test_build_vdist_jobs_adds_energy_bound_velocity_range(self) -> None:
        surface = make_surface()
        x = np.array([-1.0, 1.0], dtype=np.float64)
        y = np.array([-1.0, 1.0], dtype=np.float64)
        z = np.array([0.0, 1.0], dtype=np.float64)
        phi = np.zeros((2, 2, 2), dtype=np.float64)
        phi[:, :, 1] = 10.0
        field = FieldSnapshot.from_arrays(
            x=x,
            y=y,
            z=z,
            phi=phi,
            electric_x=np.zeros_like(phi),
            electric_y=np.zeros_like(phi),
            electric_z=np.zeros_like(phi),
            surface=surface,
        )
        velocity_config = velocity_range_config_from_mapping(
            {
                "enabled": True,
                "reference": "z_upper",
                "margin_fraction": 0.1,
                "margin_speed": 1.0,
                "species": [
                    {
                        "name": "test_ion",
                        "charge": 1.0,
                        "mass": 2.0,
                        "speed_quantile": 3.0,
                    }
                ],
            }
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = tmp_path / "vdist_jobs.csv"
            runlist_path = tmp_path / "vdist_runlist.csv"
            field.write(field_path)
            build_vdist_jobs(
                field_path=str(field_path),
                output_path=str(jobs_path),
                targets="surface",
                velocity_range_config=velocity_config,
            )
            build_vdist_runlist(jobs_path=str(jobs_path), output_path=str(runlist_path))
            payload = json.loads((tmp_path / "work" / "job_000000" / "input.json").read_text(encoding="utf-8"))

        species = payload["target"]["velocity_range"]["species"][0]
        expected_speed_max = np.sqrt(19.0) * 1.1 + 1.0
        self.assertEqual(species["name"], "test_ion")
        self.assertEqual(species["reference_phi"], 10.0)
        self.assertEqual(species["target_phi"], 0.0)
        self.assertEqual(species["speed_quantile"], 3.0)
        self.assertNotIn("boundary_speed_quantile", species)
        self.assertAlmostEqual(species["speed_max"], expected_speed_max)

    def test_collect_vdist_currents_from_runlist_outputs(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = tmp_path / "vdist_jobs.csv"
            runlist_path = tmp_path / "vdist_runlist.csv"
            currents_path = tmp_path / "vdist_currents.csv"
            lut_path = tmp_path / "charging_lut.h5"
            field.write(field_path)
            build_vdist_jobs(field_path=str(field_path), output_path=str(jobs_path), targets="surface")
            build_vdist_runlist(
                jobs_path=str(jobs_path),
                output_path=str(runlist_path),
                workdir="work",
                psi_grid=[-1.0, 0.0],
            )
            for job_id in range(2):
                current_path = tmp_path / "work" / f"job_{job_id:06d}" / "currents.csv"
                current_path.write_text(
                    "psi,j_e,j_i,tau_Q,psi_eq,solver_status\n"
                    f"-1.0,{-2.0 - job_id},1.0,0.5,0.0,0\n"
                    f"0.0,{-1.0 - job_id},1.0,0.5,0.0,{job_id + 1}\n",
                    encoding="utf-8",
                )
            collect_vdist_currents(runlist_path=str(runlist_path), output_path=str(currents_path))
            import_vdist_currents(input_path=str(currents_path), output_path=str(lut_path))
            collected_text = currents_path.read_text(encoding="utf-8")
            summary = inspect_charging_lut(input_path=str(lut_path))
            lut = ChargingLUT.read(lut_path)
        self.assertIn("node,job_id,target_kind,target_id,psi,j_e,j_i", collected_text)
        self.assertIn("solver_status", collected_text)
        self.assertEqual(lut.node_count, 2)
        np.testing.assert_allclose(lut.electron_current_density[1], [-3.0, -2.0])
        np.testing.assert_array_equal(lut.solver_status, [[0, 1], [0, 2]])
        self.assertEqual(summary["solver_status_counts"], {"0": 2, "1": 1, "2": 1})

    def test_collect_vdist_currents_aggregates_species_jobs(self) -> None:
        field = make_field(surface=make_surface())
        velocity_config = velocity_range_config_from_mapping(
            {
                "enabled": True,
                "reference": "z_upper",
                "species": [
                    {"name": "ambient_electron", "species_index": 0, "charge": -1.0, "mass": 1.0, "speed_quantile": 2.0},
                    {"name": "boundary_photoelectron", "species_index": 2, "charge": -1.0, "mass": 1.0, "speed_quantile": 3.0},
                    {"name": "ion", "species_index": 1, "charge": 1.0, "mass": 2.0, "speed_quantile": 1.0},
                ],
            }
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = tmp_path / "vdist_jobs.csv"
            runlist_path = tmp_path / "vdist_runlist.csv"
            currents_path = tmp_path / "vdist_currents.csv"
            lut_path = tmp_path / "charging_lut.h5"
            field.write(field_path)
            build_vdist_jobs(
                field_path=str(field_path),
                output_path=str(jobs_path),
                targets="surface",
                velocity_range_config=velocity_config,
                max_surface_targets=1,
            )
            build_vdist_runlist(
                jobs_path=str(jobs_path),
                output_path=str(runlist_path),
                workdir="work",
                psi_grid=[-1.0, 0.0],
            )
            species_currents = [
                (-2.0, -1.0, 0),
                (-0.5, -0.25, 1),
                (1.0, 1.2, 2),
            ]
            for job_id, (j0, j1, status) in enumerate(species_currents):
                current_path = tmp_path / "work" / f"job_{job_id:06d}" / "currents.csv"
                current_path.write_text(
                    "psi,j,solver_status\n"
                    f"-1.0,{j0},{status}\n"
                    f"0.0,{j1},{status}\n",
                    encoding="utf-8",
                )
            collect_vdist_currents(runlist_path=str(runlist_path), output_path=str(currents_path))
            import_vdist_currents(input_path=str(currents_path), output_path=str(lut_path))
            collected_text = currents_path.read_text(encoding="utf-8")
            lut = ChargingLUT.read(lut_path)

        self.assertIn("0,0,surface,0,-1.0,-2.5,1.0", collected_text)
        self.assertEqual(lut.node_count, 1)
        np.testing.assert_allclose(lut.electron_current_density[0], [-2.5, -1.25])
        np.testing.assert_allclose(lut.ion_current_density[0], [1.0, 1.2])
        np.testing.assert_array_equal(lut.solver_status, [[2, 2]])

    def test_collect_vdist_currents_reindexes_missing_jobs(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = tmp_path / "vdist_jobs.csv"
            runlist_path = tmp_path / "vdist_runlist.csv"
            currents_path = tmp_path / "vdist_currents.csv"
            lut_path = tmp_path / "charging_lut.h5"
            field.write(field_path)
            build_vdist_jobs(field_path=str(field_path), output_path=str(jobs_path), targets="surface")
            build_vdist_runlist(
                jobs_path=str(jobs_path),
                output_path=str(runlist_path),
                workdir="work",
                psi_grid=[-1.0, 0.0],
            )
            (tmp_path / "work" / "job_000001" / "currents.csv").write_text(
                "psi,j_e,j_i,tau_Q,psi_eq\n"
                "-1.0,-3.0,1.0,0.5,0.0\n"
                "0.0,-2.0,1.0,0.5,0.0\n",
                encoding="utf-8",
            )
            collect_vdist_currents(runlist_path=str(runlist_path), output_path=str(currents_path), allow_missing=True)
            import_vdist_currents(input_path=str(currents_path), output_path=str(lut_path))
            collected_text = currents_path.read_text(encoding="utf-8")
            lut = ChargingLUT.read(lut_path)

        self.assertIn("0,1,surface,1,-1.0,-3.0,1.0", collected_text)
        self.assertEqual(lut.node_count, 1)
        np.testing.assert_allclose(lut.electron_current_density[0], [-3.0, -2.0])

    def test_collect_vdist_currents_rejects_unknown_current_columns(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = tmp_path / "vdist_jobs.csv"
            runlist_path = tmp_path / "vdist_runlist.csv"
            currents_path = tmp_path / "vdist_currents.csv"
            field.write(field_path)
            build_vdist_jobs(field_path=str(field_path), output_path=str(jobs_path), targets="surface")
            build_vdist_runlist(jobs_path=str(jobs_path), output_path=str(runlist_path), workdir="work")
            current_path = tmp_path / "work" / "job_000000" / "currents.csv"
            current_path.write_text("psi,j_e,j_i,legacy_extra\n0.0,-1.0,1.0,2.0\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "unknown columns: legacy_extra"):
                collect_vdist_currents(runlist_path=str(runlist_path), output_path=str(currents_path))

    def test_sparse_grid_vdist_interpolates_dense_charging_lut(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = tmp_path / "vdist_jobs.csv"
            currents_path = tmp_path / "vdist_currents.csv"
            lut_path = tmp_path / "charging_lut.h5"
            field.write(field_path)
            build_vdist_jobs(
                field_path=str(field_path),
                output_path=str(jobs_path),
                targets="grid",
                max_grid_targets=4,
            )
            with jobs_path.open("r", encoding="utf-8", newline="") as stream:
                jobs = list(csv.DictReader(stream))
            rows = ["node,target_kind,target_id,psi,j_e,j_i,j_photo,solver_status\n"]
            for node, job in enumerate(jobs):
                for psi in [-1.0, 0.0, 1.0]:
                    rows.append(f"{node},grid,{job['target_id']},{psi},{-1.0 + psi},1.0,0.5,{node}\n")
            currents_path.write_text("".join(rows), encoding="utf-8")
            import_vdist_currents(
                input_path=str(currents_path),
                output_path=str(lut_path),
                field_path=str(field_path),
                interpolation_neighbors=2,
            )
            lut = ChargingLUT.read(lut_path)

        self.assertLess(len(jobs), int(np.prod(field.shape)))
        self.assertEqual(lut.node_count, int(np.prod(field.shape)))
        self.assertIsNotNone(lut.photoelectron_current_density)
        self.assertIsNotNone(lut.total_current_density)
        self.assertIsNotNone(lut.psi_eq)
        self.assertIsNotNone(lut.solver_status)
        self.assertEqual(lut.solver_status.shape, lut.electron_current_density.shape)

    def test_sparse_surface_vdist_interpolates_dense_charging_lut(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = tmp_path / "vdist_jobs.csv"
            currents_path = tmp_path / "vdist_currents.csv"
            lut_path = tmp_path / "surface_charging_lut.h5"
            field.write(field_path)
            build_vdist_jobs(
                field_path=str(field_path),
                output_path=str(jobs_path),
                targets="surface",
                max_surface_targets=1,
            )
            with jobs_path.open("r", encoding="utf-8", newline="") as stream:
                jobs = list(csv.DictReader(stream))
            rows = ["node,target_kind,target_id,psi,j_e,j_i,psi_eq\n"]
            for node, job in enumerate(jobs):
                for psi in [-1.0, 0.0, 1.0]:
                    rows.append(f"{node},surface,{job['target_id']},{psi},{-1.0 + psi},1.0,0.0\n")
            currents_path.write_text("".join(rows), encoding="utf-8")
            import_vdist_currents(
                input_path=str(currents_path),
                output_path=str(lut_path),
                field_path=str(field_path),
                interpolation_neighbors=2,
            )
            lut = ChargingLUT.read(lut_path)

        self.assertEqual(len(jobs), 1)
        self.assertEqual(lut.node_count, field.surface.nfaces)
        self.assertIsNotNone(lut.total_current_density)
        self.assertIsNotNone(lut.psi_eq)

    def test_run_vdist_runlist_executes_commands(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = tmp_path / "vdist_jobs.csv"
            runlist_path = tmp_path / "vdist_runlist.csv"
            log_path = tmp_path / "vdist_execution.csv"
            currents_path = tmp_path / "vdist_currents.csv"
            writer_path = tmp_path / "write_current.py"
            writer_path.write_text(
                "from pathlib import Path\n"
                "import sys\n"
                "Path(sys.argv[1]).write_text('psi,j_e,j_i\\n0.0,-1.0,1.0\\n', encoding='utf-8')\n",
                encoding="utf-8",
            )
            field.write(field_path)
            build_vdist_jobs(field_path=str(field_path), output_path=str(jobs_path), targets="surface")
            build_vdist_runlist(
                jobs_path=str(jobs_path),
                output_path=str(runlist_path),
                command_template=_python_script_command(writer_path, "{output_csv_q}"),
                psi_grid=[0.0],
            )
            run_vdist_runlist(runlist_path=str(runlist_path), log_path=str(log_path))
            collect_vdist_currents(runlist_path=str(runlist_path), output_path=str(currents_path))
            collected_text = currents_path.read_text(encoding="utf-8")
            log_text = log_path.read_text(encoding="utf-8")
        self.assertIn("return_code", log_text)
        self.assertIn("0.0,-1.0,1.0", collected_text)

    def test_build_charging_kernels_collects_standard_scaffold_outputs(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            prepare_dir = tmp_path / "prepare"
            target_dir = prepare_dir / "vdist" / "grid"
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = target_dir / "jobs.csv"
            runlist_path = target_dir / "runlist.csv"
            field.write(field_path)
            build_vdist_jobs(field_path=str(field_path), output_path=str(jobs_path), targets="grid")
            build_vdist_runlist(
                jobs_path=str(jobs_path),
                output_path=str(runlist_path),
                workdir="work",
                psi_grid=[-1.0, 0.0],
            )
            for job_dir in sorted((target_dir / "work").glob("job_*")):
                current_path = job_dir / "currents.csv"
                current_path.write_text(
                    "psi,j_e,j_i,tau_Q,psi_eq\n"
                    "-1.0,-2.0,1.0,0.5,0.0\n"
                    "0.0,-1.0,1.0,0.5,0.0\n",
                    encoding="utf-8",
                )
            built = build_charging_kernels(prepare_dir=prepare_dir, targets="grid")
            lut = ChargingLUT.read(prepare_dir / "vdist" / "grid" / "charging_lut.h5")

        self.assertEqual(built, [prepare_dir / "vdist" / "grid" / "charging_lut.h5"])
        self.assertEqual(lut.node_count, int(np.prod(field.shape)))

    def test_build_charging_kernels_densifies_surface_targets(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            prepare_dir = tmp_path / "prepare"
            target_dir = prepare_dir / "vdist" / "surface"
            field_path = tmp_path / "field_snapshot.h5"
            jobs_path = target_dir / "jobs.csv"
            runlist_path = target_dir / "runlist.csv"
            field.write(field_path)
            build_vdist_jobs(
                field_path=str(field_path),
                output_path=str(jobs_path),
                targets="surface",
                max_surface_targets=1,
            )
            build_vdist_runlist(
                jobs_path=str(jobs_path),
                output_path=str(runlist_path),
                workdir="work",
                psi_grid=[-1.0, 0.0],
            )
            for job_dir in sorted((target_dir / "work").glob("job_*")):
                (job_dir / "currents.csv").write_text(
                    "psi,j_e,j_i,tau_Q,psi_eq\n"
                    "-1.0,-2.0,1.0,0.5,0.0\n"
                    "0.0,-1.0,1.0,0.5,0.0\n",
                    encoding="utf-8",
                )
            built = build_charging_kernels(prepare_dir=prepare_dir, targets="surface", field_path=field_path)
            lut = ChargingLUT.read(prepare_dir / "vdist" / "surface" / "surface_charging_lut.h5")

        self.assertEqual(built, [prepare_dir / "vdist" / "surface" / "surface_charging_lut.h5"])
        self.assertEqual(lut.node_count, field.surface.nfaces)

    def test_prepare_phase_writes_manifest(self) -> None:
        field = make_field(surface=make_surface())
        lut = make_zero_charge_lut(field)
        kernel = ReleaseKernels.from_arrays(
            face_id=[0, 1],
            source_position=field.surface.face_center,
            source_normal=field.surface.face_normal,
            source_area=field.surface.face_area,
            size_bin=[0],
            j_emit=np.ones((2, 1), dtype=np.float64),
            launch_height=np.full((2, 1), 1.0e-5, dtype=np.float64),
            radius=[1.0e-6],
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            lut_path = tmp_path / "charging_lut.h5"
            release_path = tmp_path / "release_kernels.h5"
            plasma_toml = tmp_path / "plasma.toml"
            config_path = tmp_path / "drift.toml"
            output_path = tmp_path / "prepare"
            field.write(field_path)
            lut.write(lut_path)
            kernel.write(release_path)
            plasma_toml.write_text(
                """
[meta.unit_conversion]
dx = 1.0
to_c = 1000.0

[tmgrid]
nx = 2
ny = 2
nz = 2

[[ptcond.boundaries]]
type = "flat-surface"
zssurf = 0.0
""",
                encoding="utf-8",
            )
            config_path.write_text("[run]\nrandom_seed = 8\n", encoding="utf-8")
            manifest = prepare_phase(
                config_path=str(config_path),
                output_directory=str(output_path),
                field_path=str(field_path),
                plasma_toml=str(plasma_toml),
                charging_lut_path=str(lut_path),
                release_kernel_path=str(release_path),
                execute=True,
            )
            self.assertTrue((output_path / "prepare_manifest.json").exists())
            summary_path = tmp_path / "prepare_summary.json"
            summary = inspect_prepare(
                input_path=str(output_path / "prepare_manifest.json"),
                output_path=str(summary_path),
            )
            self.assertEqual(sum(summary["status_counts"].values()), len(manifest["steps"]))
            self.assertTrue(summary_path.exists())
            self.assertIn("external_job_counts", summary)
            self.assertIn("next_actions", summary)
            self.assertTrue(summary["next_actions"])

    def test_prepare_phase_writes_vdist_jobs_without_charging_lut(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "drift.toml"
            output_path = tmp_path / "prepare"
            field.write(field_path)
            config_path.write_text(
                """
[run]
random_seed = 8

[vdist_velocity_range]
enabled = true
reference = "z_upper"
margin_fraction = 0.0

[[vdist_velocity_range.species]]
name = "test"
charge = 1.0
mass = 1.0
speed_quantile = 2.0
""",
                encoding="utf-8",
            )
            manifest = prepare_phase(
                config_path=str(config_path),
                output_directory=str(output_path),
                field_path=str(field_path),
                execute=True,
                vdist_targets="surface",
                vdist_command_template="python solve.py --input {input_json_q} --output {output_csv_q}",
                vdist_psi_grid=[-1.0, 0.0, 1.0],
            )
            self.assertTrue((output_path / "vdist" / "surface" / "jobs.csv").exists())
            self.assertTrue((output_path / "vdist" / "surface" / "runlist.csv").exists())
            self.assertTrue((output_path / "vdist" / "work").is_dir())
            self.assertTrue((output_path / "vdist" / "run_vdist.sh").exists())
            self.assertTrue((output_path / "vdist" / "job.sh").exists())
            self.assertTrue((output_path / "vdist" / "surface" / "work" / "job_000000" / "input.json").exists())
            self.assertTrue((output_path / "vdist" / "surface" / "work" / "job_000000" / "job.sh").exists())
            runner_script = (output_path / "vdist" / "run_vdist.sh").read_text(encoding="utf-8")
            self.assertNotIn('run_one "grid"', runner_script)
            self.assertIn('run_one "surface"', runner_script)
            first_payload = json.loads(
                (output_path / "vdist" / "surface" / "work" / "job_000000" / "input.json").read_text(
                    encoding="utf-8"
                )
            )
            steps = {step["name"]: step["status"] for step in manifest["steps"]}
            self.assertEqual(steps["build_surface_vdist_jobs"], "done")
            self.assertEqual(steps["build_surface_vdist_runlist"], "done")
            self.assertEqual(manifest["outputs"]["vdist_runner"], str(output_path / "vdist" / "job.sh"))
            self.assertNotIn("vdist_runlist", manifest["outputs"])
            self.assertNotIn("vdist_jobs", manifest["outputs"])
            self.assertNotIn("vdist_currents", manifest["outputs"])
            self.assertEqual(steps["build_surface_charging_lut_with_vdist_solver"], "pending_external")
            self.assertEqual(first_payload["target"]["velocity_range"]["species"][0]["name"], "test")
            summary = inspect_prepare(input_path=str(output_path / "prepare_manifest.json"))
            self.assertIn("build_surface_charging_lut_with_vdist_solver", summary["pending_steps"])
            self.assertGreater(summary["external_job_counts"]["vdist_surface_runlist"], 0)
            self.assertTrue(any("vdist runner" in action for action in summary["next_actions"]))

    def test_prepare_phase_rejects_release_kernel_sections_in_drift_toml(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            config_path = tmp_path / "drift.toml"
            output_path = tmp_path / "prepare"
            config_path.write_text(
                """
[run]
random_seed = 4

[beach_postprocess]
charge_history = "beach_charge_history.h5"
""",
                encoding="utf-8",
            )

            with self.assertRaisesRegex(ValueError, "unsupported section.*beach_postprocess"):
                prepare_phase(config_path=str(config_path), output_directory=str(output_path))

    def test_prepare_phase_does_not_reuse_stale_default_prepare_products_for_custom_output(self) -> None:
        field = make_field(surface=make_surface())
        stale_lut = make_zero_charge_lut(field)
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "drift.toml"
            stale_lut_path = tmp_path / "prepare" / "vdist" / "grid" / "charging_lut.h5"
            output_path = tmp_path / "fresh_prepare"
            field.write(field_path)
            stale_lut_path.parent.mkdir(parents=True)
            stale_lut.write(stale_lut_path)
            config_path.write_text("[run]\nrandom_seed = 8\n", encoding="utf-8")

            manifest = prepare_phase(
                config_path=str(config_path),
                output_directory=str(output_path),
                field_path=str(field_path),
                execute=True,
                vdist_targets="grid",
            )
            steps = {step["name"]: step["status"] for step in manifest["steps"]}

        self.assertIsNone(manifest["inputs"]["charging_lut"])
        self.assertEqual(manifest["outputs"]["charging_lut"], str(output_path / "vdist" / "grid" / "charging_lut.h5"))
        self.assertEqual(steps["build_grid_vdist_jobs"], "done")

    def test_prepare_phase_reuses_existing_product_from_requested_output(self) -> None:
        field = make_field(surface=make_surface())
        existing_lut = make_zero_charge_lut(field)
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "drift.toml"
            output_path = tmp_path / "prepare"
            lut_path = output_path / "vdist" / "grid" / "charging_lut.h5"
            field.write(field_path)
            lut_path.parent.mkdir(parents=True)
            existing_lut.write(lut_path)
            config_path.write_text("[run]\nrandom_seed = 8\n", encoding="utf-8")

            manifest = prepare_phase(
                config_path=str(config_path),
                output_directory=str(output_path),
                field_path=str(field_path),
                execute=True,
                vdist_targets="grid",
            )
            steps = {step["name"]: step["status"] for step in manifest["steps"]}

        self.assertEqual(manifest["inputs"]["charging_lut"], str(lut_path.resolve()))
        self.assertNotIn("build_grid_vdist_jobs", steps)

    def test_prepare_phase_reads_fields_emses_output_directory(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            emses_path = tmp_path / "emses"
            config_path = tmp_path / "drift.toml"
            output_path = tmp_path / "prepare"
            emses_path.mkdir()
            config_path.write_text(f'[fields]\nemses_output_directory = "{emses_path}"\n', encoding="utf-8")
            manifest = prepare_phase(config_path=str(config_path), output_directory=str(output_path))
        self.assertEqual(manifest["inputs"]["mpiemses_output"], str(emses_path))
        self.assertEqual(manifest["outputs"]["field_snapshot"], str(output_path / "field_snapshot.h5"))

    def test_prepare_phase_skips_mpiemses_import_when_field_is_explicit(self) -> None:
        field = make_field(surface=make_surface())
        lut = make_zero_charge_lut(field)
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            emses_path = tmp_path / "emses"
            field_path = tmp_path / "field_snapshot.h5"
            lut_path = tmp_path / "charging_lut.h5"
            surface_lut_path = tmp_path / "surface_charging_lut.h5"
            config_path = tmp_path / "drift.toml"
            output_path = tmp_path / "prepare"
            emses_path.mkdir()
            field.write(field_path)
            lut.write(lut_path)
            lut.write(surface_lut_path)
            config_path.write_text(f'[fields]\nemses_output_directory = "{emses_path}"\n', encoding="utf-8")

            manifest = prepare_phase(
                config_path=str(config_path),
                output_directory=str(output_path),
                field_path=str(field_path),
                charging_lut_path=str(lut_path),
                surface_charging_lut_path=str(surface_lut_path),
                execute=True,
            )
            steps = {step["name"]: step for step in manifest["steps"]}

        self.assertEqual(manifest["outputs"]["field_snapshot"], str(field_path.resolve()))
        self.assertEqual(steps["import_mpiemses_field_snapshot"]["status"], "skipped_existing")
        self.assertEqual(
            steps["import_mpiemses_field_snapshot"]["outputs"]["field_snapshot"],
            str(field_path.resolve()),
        )
        self.assertFalse((output_path / "field_snapshot.h5").exists())

    def test_prepare_phase_can_run_vdist_chain(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "drift.toml"
            output_path = tmp_path / "prepare"
            writer_path = tmp_path / "write_currents.py"
            field.write(field_path)
            config_path.write_text("[run]\nrandom_seed = 8\n", encoding="utf-8")
            writer_path.write_text(
                "from pathlib import Path\n"
                "import sys\n"
                "Path(sys.argv[1]).write_text("
                "'psi,j_e,j_i,tau_Q,psi_eq\\n"
                "-1.0,-2.0,1.0,0.5,0.0\\n"
                "0.0,-1.0,1.0,0.5,0.0\\n', "
                "encoding='utf-8')\n",
                encoding="utf-8",
            )
            manifest = prepare_phase(
                config_path=str(config_path),
                output_directory=str(output_path),
                field_path=str(field_path),
                execute=True,
                run_vdist=True,
                vdist_targets="surface",
                vdist_command_template=_python_script_command(writer_path, "{output_csv_q}"),
                vdist_psi_grid=[-1.0, 0.0],
            )
            lut = ChargingLUT.read(output_path / "vdist" / "surface" / "surface_charging_lut.h5")
            steps = {step["name"]: step["status"] for step in manifest["steps"]}
            self.assertTrue((output_path / "vdist" / "surface" / "execution.csv").exists())
            self.assertTrue((output_path / "vdist" / "surface" / "currents.csv").exists())
            self.assertEqual(lut.node_count, field.surface.nfaces)
            self.assertEqual(steps["run_surface_vdist_runlist"], "done")
            self.assertEqual(steps["collect_surface_vdist_currents"], "done")
            self.assertEqual(steps["import_surface_vdist_currents"], "done")
            self.assertNotIn("build_surface_charging_lut_with_vdist_solver", steps)
            self.assertEqual(
                manifest["inputs"]["surface_charging_lut"],
                str(output_path / "vdist" / "surface" / "surface_charging_lut.h5"),
            )

    def test_prepare_phase_builds_beach_case_plan_from_drift_toml_count(self) -> None:
        field = make_field(electric=(1.0, 0.0, 2.0), surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "drift.toml"
            output_path = tmp_path / "prepare"
            field.write(field_path)
            config_path.write_text(
                """
[run]
random_seed = 8

[beach_cases]
representative_count = 1
assignment_neighbors = 1
""",
                encoding="utf-8",
            )
            manifest = prepare_phase(
                config_path=str(config_path),
                output_directory=str(output_path),
                field_path=str(field_path),
                execute=True,
                beach_command_template="python run_beach.py --input {input_json_q} --output {output_h5_q}",
            )
            plan = (output_path / "release_kernels" / "beach_case_plan.csv").read_text(
                encoding="utf-8"
            ).strip().splitlines()
            assignment = (output_path / "release_kernels" / "release_kernel_assignment.csv").read_text(
                encoding="utf-8"
            ).strip().splitlines()
            steps = {step["name"]: step["status"] for step in manifest["steps"]}
            case_input = output_path / "release_kernels" / "work" / "case_000000" / "input.json"
            case_script = output_path / "release_kernels" / "work" / "case_000000" / "job.sh"
            case_payload = json.loads(case_input.read_text(encoding="utf-8"))
            case_script_text = case_script.read_text(encoding="utf-8")

        self.assertEqual(len(plan), 2)
        self.assertEqual(len(assignment), field.surface.nfaces + 1)
        self.assertEqual(steps["build_beach_case_plan"], "done")
        self.assertIn("beach_case_plan", manifest["outputs"])
        self.assertIn("release_kernel_assignment", manifest["outputs"])
        self.assertEqual(case_payload["case_id"], 0)
        self.assertEqual(case_payload["expected_output"], str(case_input.with_name("beach_charge_history.h5")))
        self.assertIn("--output", case_script_text)

    def test_prepare_phase_does_not_pass_grid_currents_to_beach_case_plan(self) -> None:
        field = make_field(electric=(1.0, 0.0, 2.0), surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "drift.toml"
            output_path = tmp_path / "prepare"
            field.write(field_path)
            config_path.write_text(
                """
[run]
random_seed = 8

[beach_cases]
representative_count = 1
assignment_neighbors = 1
""",
                encoding="utf-8",
            )
            manifest = prepare_phase(
                config_path=str(config_path),
                output_directory=str(output_path),
                field_path=str(field_path),
                execute=True,
                vdist_targets="grid",
            )
            beach_step = next(step for step in manifest["steps"] if step["name"] == "build_beach_case_plan")

        self.assertIsNone(beach_step["inputs"]["vdist_surface_currents"])

    def test_beach_case_plan_uses_rotation_invariant_velocity_distribution(self) -> None:
        vertices = np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [2.0, 0.0, 0.0],
                [2.0, 1.0, 0.0],
            ],
            dtype=np.float64,
        )
        faces = np.array([[0, 1, 2], [1, 3, 4], [1, 4, 2]], dtype=np.int64)
        field = make_field(surface=SurfaceMesh.from_arrays(vertices=vertices, faces=faces))
        pdf = np.zeros((3, 1, 2, 2), dtype=np.float64)
        pdf[0, 0, 0, :] = [0.9, 0.1]
        pdf[1, 0, 0, :] = [0.1, 0.9]
        pdf[2, 0, 1, :] = [0.5, 0.5]
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            velocity_path = tmp_path / "surface_velocity_distribution.h5"
            config_path = tmp_path / "drift.toml"
            plan_path = tmp_path / "beach_case_plan.csv"
            assignment_path = tmp_path / "release_kernel_assignment.csv"
            prepare_output = tmp_path / "prepare"
            field.write(field_path)
            with h5py.File(velocity_path, "w") as handle:
                group = handle.create_group("surface_velocity_distribution")
                group.attrs["coordinate_system"] = "local_normal_polar"
                group.create_dataset("face_id", data=[0, 1, 2])
                group.create_dataset("pdf", data=pdf)
            build_beach_case_plan(
                field_path=str(field_path),
                output_path=str(plan_path),
                assignment_path=str(assignment_path),
                representative_count=2,
                velocity_distribution_path=str(velocity_path),
                feature_weight=0.0,
                velocity_weight=1.0,
                neighbors=1,
            )
            plan_rows = plan_path.read_text(encoding="utf-8").strip().splitlines()
            assignment_rows = assignment_path.read_text(encoding="utf-8").strip().splitlines()
            config_path.write_text(
                """
[beach_cases]
representative_count = 2
velocity_distribution = "surface_velocity_distribution.h5"
feature_weight = 0.0
assignment_neighbors = 1
""",
                encoding="utf-8",
            )
            manifest = prepare_phase(
                config_path=str(config_path),
                output_directory=str(prepare_output),
                field_path=str(field_path),
                execute=True,
            )
            prepare_assignment_rows = (
                prepare_output / "release_kernels" / "release_kernel_assignment.csv"
            ).read_text(encoding="utf-8").strip().splitlines()

        self.assertEqual({int(row.split(",")[1]) for row in plan_rows[1:]}, {0, 2})
        face1_assignment = assignment_rows[2].split(",")
        self.assertEqual(int(face1_assignment[0]), 1)
        self.assertEqual(int(face1_assignment[2]), 0)
        self.assertEqual(float(face1_assignment[4]), 0.0)
        self.assertEqual(
            manifest["inputs"]["surface_velocity_distribution"],
            str(velocity_path.resolve()),
        )
        prepare_face1_assignment = prepare_assignment_rows[2].split(",")
        self.assertEqual(int(prepare_face1_assignment[2]), 0)
        self.assertEqual(float(prepare_face1_assignment[4]), 0.0)

    def test_beach_case_plan_rejects_velocity_distribution_compat_aliases(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            velocity_path = tmp_path / "surface_velocity_distribution.h5"
            field.write(field_path)
            with h5py.File(velocity_path, "w") as handle:
                group = handle.create_group("surface_velocity_distribution")
                group.create_dataset("face_id", data=[0, 1])
                group.create_dataset("axisymmetric_pdf", data=np.ones((2, 1, 2), dtype=np.float64))

            with self.assertRaisesRegex(ValueError, "velocity distance metric"):
                build_beach_case_plan(
                    field_path=str(field_path),
                    output_path=str(tmp_path / "beach_case_plan.csv"),
                    representative_count=1,
                    velocity_distribution_path=str(velocity_path),
                    velocity_distance_metric="axisymmetric_hellinger",
                    feature_weight=0.0,
                    velocity_weight=1.0,
                )

            legacy_velocity_path = tmp_path / "legacy_surface_velocity_distribution.h5"
            with h5py.File(legacy_velocity_path, "w") as handle:
                group = handle.create_group("surface_velocity_distribution")
                group.create_dataset("face_id", data=[0, 1])
                group.create_dataset("pdf_axisymmetric", data=np.ones((2, 1, 2), dtype=np.float64))

            with self.assertRaisesRegex(KeyError, "pdf or axisymmetric_pdf"):
                build_beach_case_plan(
                    field_path=str(field_path),
                    output_path=str(tmp_path / "legacy_beach_case_plan.csv"),
                    representative_count=1,
                    velocity_distribution_path=str(legacy_velocity_path),
                    feature_weight=0.0,
                    velocity_weight=1.0,
                )

    def test_prepare_phase_splits_grid_and_surface_vdist_luts_for_beach_release(self) -> None:
        field = make_field(surface=make_surface())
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
            target_flag=[0, 1],
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            beach_path = tmp_path / "beach_charge_history.h5"
            drift_config_path = tmp_path / "drift.toml"
            release_config_path = tmp_path / "release.toml"
            output_path = tmp_path / "prepare"
            writer_path = tmp_path / "write_currents.py"
            field.write(field_path)
            history.write(beach_path)
            drift_config_path.write_text("[run]\nrandom_seed = 4\n", encoding="utf-8")
            release_config_path.write_text(
                """
[dust]
size_bins = [1.0e-6]
density = 3000.0

[source]
flux = 1.0
use_beach_charging_time = false
use_charging_lut_release_gate = true

[adhesion]
model = "vdw_work"
hamaker_constant = 1.0e-40
contact_distance = 1.0e-9
cutoff_distance = 11.0e-9
roughness_factor = 0.5
contact_geometry = "sphere_sphere"
contact_count = 2.0
peel_factor = 0.25
""",
                encoding="utf-8",
            )
            writer_path.write_text(
                "import json\n"
                "from pathlib import Path\n"
                "import sys\n"
                "payload = json.loads(Path(sys.argv[1]).read_text(encoding='utf-8'))\n"
                "psi_eq = 1.0e6 if payload['target']['target_kind'] == 'surface' else 0.0\n"
                "Path(sys.argv[2]).write_text("
                "f'psi,j_e,j_i,tau_Q,psi_eq\\n"
                "-1.0,-2.0,1.0,0.5,{psi_eq}\\n"
                "0.0,-1.0,1.0,0.5,{psi_eq}\\n', "
                "encoding='utf-8')\n",
                encoding="utf-8",
            )
            manifest = prepare_phase(
                config_path=str(drift_config_path),
                output_directory=str(output_path),
                field_path=str(field_path),
                beach_path=str(beach_path),
                release_config_path=str(release_config_path),
                execute=True,
                run_vdist=True,
                vdist_targets="both",
                vdist_command_template=_python_script_command(writer_path, "{input_json_q}", "{output_csv_q}"),
                vdist_psi_grid=[-1.0, 0.0],
            )
            grid_lut = ChargingLUT.read(output_path / "vdist" / "grid" / "charging_lut.h5")
            surface_lut = ChargingLUT.read(output_path / "vdist" / "surface" / "surface_charging_lut.h5")
            kernel = ReleaseKernels.read(output_path / "release_kernels" / "release_kernels.h5")
            steps = {step["name"]: step["status"] for step in manifest["steps"]}

        self.assertEqual(grid_lut.node_count, int(np.prod(field.shape)))
        self.assertEqual(surface_lut.node_count, field.surface.nfaces)
        self.assertEqual(steps["import_grid_vdist_currents"], "done")
        self.assertEqual(steps["import_surface_vdist_currents"], "done")
        self.assertEqual(manifest["inputs"]["charging_lut"], str(output_path / "vdist" / "grid" / "charging_lut.h5"))
        self.assertEqual(
            manifest["inputs"]["surface_charging_lut"],
            str(output_path / "vdist" / "surface" / "surface_charging_lut.h5"),
        )
        self.assertIn("Q_eq_release", kernel.diagnostics)
        self.assertGreater(float(kernel.diagnostics["Q_eq_release"][0, 0]), 0.0)

    def test_prepare_phase_can_build_release_kernel_from_beach(self) -> None:
        field = make_field(surface=make_surface())
        lut = make_zero_charge_lut(field)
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
            q_mesh=np.array([[1.0e-16, 2.0e-16], [2.0e-16, 4.0e-16]], dtype=np.float64),
            phi_mesh=np.zeros((2, 2), dtype=np.float64),
            target_flag=[0, 1],
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            lut_path = tmp_path / "charging_lut.h5"
            beach_path = tmp_path / "beach_charge_history.h5"
            drift_config_path = tmp_path / "drift.toml"
            release_config_path = tmp_path / "release.toml"
            output_path = tmp_path / "prepare"
            field.write(field_path)
            lut.write(lut_path)
            history.write(beach_path)
            drift_config_path.write_text("[run]\nrandom_seed = 4\n", encoding="utf-8")
            release_config_path.write_text(
                """
[dust]
size_bins = [1.0e-6]
density = 3000.0

[source]
flux = 1.0

[adhesion]
model = "vdw_work"
hamaker_constant = 1.0e-32
contact_distance = 1.0e-9
cutoff_distance = 11.0e-9
roughness_factor = 0.5
contact_geometry = "sphere_sphere"
contact_count = 2.0
peel_factor = 0.25
""",
                encoding="utf-8",
            )
            manifest = prepare_phase(
                config_path=str(drift_config_path),
                output_directory=str(output_path),
                field_path=str(field_path),
                charging_lut_path=str(lut_path),
                beach_path=str(beach_path),
                release_config_path=str(release_config_path),
                execute=True,
            )
            self.assertTrue((output_path / "release_kernels" / "release_kernels.h5").exists())
            steps = {step["name"]: step["status"] for step in manifest["steps"]}
            self.assertEqual(steps["build_release_kernel_from_beach"], "done")

    def test_prepare_phase_does_not_use_grid_lut_for_release_gate(self) -> None:
        field = make_field(surface=make_surface())
        grid_lut = make_zero_charge_lut(field)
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
            q_mesh=np.array([[1.0e-16, 2.0e-16], [2.0e-16, 4.0e-16]], dtype=np.float64),
            phi_mesh=np.zeros((2, 2), dtype=np.float64),
            target_flag=[0, 1],
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            grid_lut_path = tmp_path / "charging_lut.h5"
            beach_path = tmp_path / "beach_charge_history.h5"
            drift_config_path = tmp_path / "drift.toml"
            release_config_path = tmp_path / "release.toml"
            output_path = tmp_path / "prepare"
            field.write(field_path)
            grid_lut.write(grid_lut_path)
            history.write(beach_path)
            drift_config_path.write_text("[run]\nrandom_seed = 4\n", encoding="utf-8")
            release_config_path.write_text(
                """
[dust]
size_bins = [1.0e-6]
density = 3000.0

[source]
flux = 1.0
use_charging_lut_release_gate = true

[adhesion]
model = "vdw_work"
hamaker_constant = 1.0e-32
contact_distance = 1.0e-9
cutoff_distance = 11.0e-9
roughness_factor = 0.5
contact_geometry = "sphere_sphere"
contact_count = 2.0
peel_factor = 0.25
""",
                encoding="utf-8",
            )
            prepare_phase(
                config_path=str(drift_config_path),
                output_directory=str(output_path),
                field_path=str(field_path),
                charging_lut_path=str(grid_lut_path),
                beach_path=str(beach_path),
                release_config_path=str(release_config_path),
                execute=True,
            )
            kernel = ReleaseKernels.read(output_path / "release_kernels" / "release_kernels.h5")

        self.assertNotIn("Q_eq_release", kernel.diagnostics)
        self.assertNotIn("release_allowed_by_charging_lut", kernel.diagnostics)

    def test_hdf5_schema_validates_field_charging_lut_and_release_kernel(self) -> None:
        field = make_field(surface=make_surface())
        lut = make_zero_charge_lut(field)
        kernel = ReleaseKernels.from_arrays(
            face_id=[0, 1],
            source_position=field.surface.face_center,
            source_normal=field.surface.face_normal,
            source_area=field.surface.face_area,
            size_bin=[0],
            j_emit=np.ones((2, 1), dtype=np.float64),
            launch_height=np.ones((2, 1), dtype=np.float64),
            radius=[1.0e-6],
            diagnostics={
                "J_emit_charging_weight": np.ones((2, 1), dtype=np.float64),
                "v0_samples": np.ones((3, 1), dtype=np.float64),
            },
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            lut_path = tmp_path / "charging_lut.h5"
            release_path = tmp_path / "release_kernels.h5"
            broken_path = tmp_path / "broken_field_snapshot.h5"
            field.write(field_path)
            lut.write(lut_path)
            kernel.write(release_path)
            with h5py.File(broken_path, "w") as handle:
                handle.create_group("grid").create_dataset("x", data=[0.0])

            validate_field_snapshot_schema(field_path)
            validate_charging_lut_schema(lut_path)
            validate_release_kernels_schema(release_path)
            assert_product_metadata(self, field_path, "drift.field_snapshot", "field_snapshot.h5")
            assert_product_metadata(self, lut_path, "drift.charging_lut", "charging_lut.h5")
            assert_product_metadata(self, release_path, "drift.release_kernels", "release_kernels.h5")
            with h5py.File(field_path, "r") as handle:
                self.assertEqual(_decode_h5_attr(handle["grid/x"].attrs["unit"]), "m")
                self.assertEqual(_decode_h5_attr(handle["grid/Ex"].attrs["unit"]), "V/m")
            with h5py.File(lut_path, "r") as handle:
                self.assertEqual(_decode_h5_attr(handle["charging_lut/psi_grid"].attrs["unit"]), "V")
            with h5py.File(release_path, "r") as handle:
                self.assertEqual(_decode_h5_attr(handle["release/J_emit"].attrs["unit"]), "1/(m^2 s)")
            with self.assertRaisesRegex(ValueError, "attr"):
                validate_field_snapshot_schema(broken_path)


class DriftAnalysisTests(unittest.TestCase):
    def test_grid_accumulation_rows_and_totals_read_hdf5_chunks(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "dust_output.h5"
            shape = (3, 2, 2, 2)
            generated_count = np.zeros(shape, dtype=np.float64)
            generated_charge = np.zeros(shape, dtype=np.float64)
            generated_count[0, 1, 0, 1] = 2.0
            generated_charge[2, 0, 1, 0] = 3.0
            with h5py.File(path, "w") as handle:
                grid = handle.create_group("grid_accumulation")
                grid.create_dataset("generated_count", data=generated_count)
                grid.create_dataset("generated_charge", data=generated_charge, chunks=(1, 2, 2, 2))
                grid.create_dataset("generated_volume", data=np.zeros(shape, dtype=np.float64))

            result = Drift(path)
            rows = result.generated_grid(nonzero=True)
            totals = result.grid_accumulation_totals()
            summed_grid = result.grid_accumulation_grid("generated_count")
            size_grid = result.grid_accumulation_grid("generated_count", size_bin=1)

        self.assertEqual(rows.size, 2)
        self.assertEqual(set(rows["cell_id"].tolist()), {3, 8})
        self.assertEqual(totals["generated_count"], 2.0)
        self.assertEqual(totals["generated_charge"], 3.0)
        np.testing.assert_allclose(summed_grid[0, 1, 0], 2.0)
        np.testing.assert_allclose(size_grid[0, 1, 0], 2.0)


class MpiemsesImportTests(unittest.TestCase):
    def test_emses_units_prefers_emout_unit_translators(self) -> None:
        class FakeTranslator:
            def __init__(self, scale: float) -> None:
                self.scale = scale

            def reverse(self, value: float) -> float:
                return float(value) * self.scale

        class FakeUnit:
            length = FakeTranslator(1.0)
            t = FakeTranslator(2.0)
            v = FakeTranslator(3.0)
            m = FakeTranslator(4.0)
            q = FakeTranslator(5.0)
            E = FakeTranslator(6.0)
            B = FakeTranslator(7.0)
            phi = FakeTranslator(8.0)
            rho = FakeTranslator(9.0)
            J = FakeTranslator(10.0)

        class FakeEmout:
            calls: list[tuple[Path, Path, Path]] = []

            def __init__(self, directory: Path, *, input_path: Path, output_directory: Path) -> None:
                self.calls.append((Path(directory), Path(input_path), Path(output_directory)))
                self.unit = FakeUnit()

        fake_emout = type(sys)("emout")
        fake_emout.Emout = FakeEmout
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            plasma_toml = tmp_path / "plasma.toml"
            plasma_toml.write_text("[meta.unit_conversion]\ndx = 0.5\nto_c = 1000.0\n", encoding="utf-8")
            with mock.patch.dict(sys.modules, {"emout": fake_emout}):
                units = EmsesUnitSystem.from_toml_file(plasma_toml)

        self.assertEqual(FakeEmout.calls, [(tmp_path, plasma_toml, tmp_path)])
        self.assertEqual(units.length, 1.0)
        self.assertEqual(units.time, 2.0)
        self.assertEqual(units.velocity, 3.0)
        self.assertEqual(units.mass, 4.0)
        self.assertEqual(units.charge, 5.0)
        self.assertEqual(units.electric_field, 6.0)
        self.assertEqual(units.magnetic_field, 7.0)
        self.assertEqual(units.potential, 8.0)
        self.assertEqual(units.charge_density, 9.0)
        self.assertEqual(units.current_density, 10.0)

    def test_import_plasma_toml_objects_when_no_finbound_boundaries(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            plasma_toml = tmp_path / "plasma.toml"
            plasma_toml.write_text(
                """
[ptcond.object_groups.probe]
geotype = 3
bdyradius = 2.0

[[ptcond.objects]]
group_id = "probe"
bdycoord = [1.0, 2.0, 3.0]

[[ptcond.objects]]
geotype = 0
xlpc = 10.0
xupc = 12.0
ylpc = 20.0
yupc = 22.0
zlpc = 30.0
zupc = 32.0
""",
                encoding="utf-8",
            )

            imported = import_plasma_toml_boundaries(plasma_toml, domain_shape=(16, 16, 16))

        self.assertEqual(imported.boundary_types, ("object:sphere", "object:box"))
        self.assertEqual(imported.unsupported, ())
        self.assertGreater(imported.surface.nfaces, 12)
        np.testing.assert_allclose(np.max(imported.surface.vertices[:, 2]), 32.0)

    def test_import_plasma_toml_boundaries_and_charge_components(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            plasma_toml = tmp_path / "plasma.toml"
            plasma_toml.write_text(
                """
[meta.unit_conversion]
dx = 0.5
to_c = 1000.0

[tmgrid]
nx = 2
ny = 2
nz = 2

[system]
field_boundary_mode = [0, 0, 1]
particle_boundary_mode = [0, 0, 2]
potential_boundary_mode = [0, 0, 1]

[[ptcond.boundaries]]
type = "flat-surface"
zssurf = 0.0

[emissn]
pe_ray_cast = true
decrease_current_according_to_incident_angle = true

[[species]]
label = "photoelectron"
nflag_emit = 2
curf = 2.0
ray_zenith_angle_deg = 0.0
ray_azimuth_angle_deg = 0.0
""",
                encoding="utf-8",
            )

            imported = import_plasma_toml_boundaries(plasma_toml, domain_shape=(3, 3, 3))
            self.assertEqual(imported.boundary_types, ("flat-surface",))
            self.assertEqual(imported.surface.nfaces, 2)
            self.assertEqual(imported.periodic_axes, (True, True, False))

            def write_grid(name: str, values: np.ndarray) -> None:
                with h5py.File(tmp_path / f"{name}00_0000.h5", "w") as handle:
                    group = handle.create_group(name)
                    group.create_dataset("0000", data=values)

            shape_zyx = (3, 3, 3)
            write_grid("ex", np.ones(shape_zyx))
            write_grid("ey", np.full(shape_zyx, 2.0))
            write_grid("ez", np.full(shape_zyx, 3.0))
            write_grid("phisp", np.zeros(shape_zyx))
            write_grid("rho", np.full(shape_zyx, 5.0))
            write_grid("rhobkac3", np.full(shape_zyx, 2.0))

            field = load_mpiemses_field_snapshot(output_directory=tmp_path, plasma_toml=plasma_toml)
            units = EmsesUnitSystem.from_toml_file(plasma_toml)

        self.assertEqual(field.shape, (3, 3, 3))
        self.assertEqual(field.surface.nfaces, 8)
        np.testing.assert_allclose(field.x, [0.0, units.length, 2.0 * units.length])
        np.testing.assert_allclose(field.electric_x_offset, [0.5 * units.length, 0.0, 0.0])
        np.testing.assert_allclose(field.electric_y_offset, [0.0, 0.5 * units.length, 0.0])
        np.testing.assert_allclose(field.electric_z_offset, [0.0, 0.0, 0.5 * units.length])
        np.testing.assert_array_equal(field.periodic_axes, [1, 1, 0])
        np.testing.assert_array_equal(field.field_boundary_mode, [0, 0, 1])
        np.testing.assert_array_equal(field.particle_boundary_mode, [0, 0, 2])
        np.testing.assert_allclose(
            field.electric_field_at([units.length, units.length, units.length]),
            np.array([1.0, 2.0, 3.0]) * units.electric_field,
        )
        np.testing.assert_allclose(field.accumulated_charge_density, 2.0 * units.charge_density)
        np.testing.assert_allclose(field.space_charge_density, 3.0 * units.charge_density)

    def test_import_mpiemses_cli_discovers_simulation_root_and_writes_workspace_defaults(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            emses_root = tmp_path / "emses_case"
            emses_output = emses_root / "output"
            emses_output.mkdir(parents=True)
            (emses_root / "plasma.toml").write_text(
                """
[meta.unit_conversion]
dx = 1.0
to_c = 1000.0

[meta.physical]

[[meta.physical.species]]

[[meta.physical.species]]
emission_current_density_A_m2 = 4.5e-6

[tmgrid]
nx = 2
ny = 2
nz = 2

[system]
nfbnd = [0, 0, 1]
mtd_vbnd = [0, 0, 1]

[[species]]
nflag_emit = 0
curf = 0.0
vdthz = 10.0
vdthxy = 190.0

[[species]]
nflag_emit = 2
curf = 3.0

[emissn]
pe_ray_cast = true
decrease_current_according_to_incident_angle = false
periodic_raycast = true
max_periodic_shift = 12.0
""",
                encoding="utf-8",
            )

            def write_grid(name: str, values: np.ndarray) -> None:
                with h5py.File(emses_output / f"{name}00_0000.h5", "w") as handle:
                    group = handle.create_group(name)
                    group.create_dataset("0000", data=values)

            shape_zyx = (3, 3, 3)
            write_grid("ex", np.ones(shape_zyx))
            write_grid("ey", np.full(shape_zyx, 2.0))
            write_grid("ez", np.full(shape_zyx, 3.0))
            write_grid("phisp", np.zeros(shape_zyx))

            drift_root = tmp_path / "drift_case"
            drift_root.mkdir()
            (drift_root / "drift.toml").write_text(
                "\n".join(
                    [
                        "[fields]",
                        'field_snapshot = "old_field.h5"',
                        'plasma_toml = "old_plasma.toml"',
                        'emses_output_directory = "old_output"',
                        "",
                    ]
                ),
                encoding="utf-8",
            )
            old_cwd = os.getcwd()
            try:
                os.chdir(drift_root)
                args = build_parser().parse_args(["import-mpiemses", str(emses_root)])
                import_mpiemses_main(args)
                self.assertTrue((drift_root / "inputs" / "field_snapshot.h5").exists())
                self.assertTrue((drift_root / "inputs" / "plasma.toml").exists())
                summary = inspect_field()
                self.assertEqual(summary["grid_shape"], [3, 3, 3])
                self.assertTrue((drift_root / "prepare" / "field_summary.json").exists())
                updated_config = (drift_root / "drift.toml").read_text(encoding="utf-8")
                self.assertIn('field_snapshot = "inputs/field_snapshot.h5"', updated_config)
                self.assertIn('plasma_toml = "inputs/plasma.toml"', updated_config)
                self.assertIn(f'emses_output_directory = "{emses_output.resolve()}"', updated_config)
                self.assertIn("[domain]", updated_config)
                self.assertIn("lower = [0.0, 0.0, 0.0]", updated_config)
                self.assertIn("upper = [2.0, 2.0, 2.0]", updated_config)
                self.assertIn("periodic_axes = [true, true, false]", updated_config)
                self.assertIn("[forces]", updated_config)
                self.assertIn("gravity = true", updated_config)
                self.assertIn("ion_drag = false", updated_config)
                self.assertIn("[gravity]", updated_config)
                self.assertIn("acceleration = [0.0, 0.0, -1.62]", updated_config)
                self.assertIn("[polarization]", updated_config)
                self.assertIn("factor = 1.0", updated_config)
                self.assertIn("[image_force]", updated_config)
                self.assertIn("min_distance = 0.0", updated_config)
                self.assertIn("[photoemission]", updated_config)
                self.assertNotIn("explicit_charging", updated_config)
                self.assertIn("current_density = 4.5e-06", updated_config)
                self.assertIn("ray_zenith_angle_deg = 10.0", updated_config)
                self.assertIn("ray_azimuth_angle_deg = 10.0", updated_config)
                self.assertIn("species_index = 1", updated_config)
                self.assertIn("decrease_current_according_to_incident_angle = false", updated_config)
                self.assertIn("periodic_raycast = true", updated_config)
                self.assertIn("max_periodic_shift = 12.0", updated_config)
            finally:
                os.chdir(old_cwd)

    def test_init_workspace_creates_standard_drift_root(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "drift_case"
            init_workspace(root=root)
            self.assertTrue((root / "drift.toml").exists())
            drift_config = (root / "drift.toml").read_text(encoding="utf-8")
            self.assertTrue(
                drift_config.startswith(
                    "#:schema https://raw.githubusercontent.com/Nkzono99/DRIFT/main/schemas/drift_config.schema.json"
                )
            )
            self.assertTrue((root / "release_kernel.toml").exists())
            self.assertTrue((root / "inputs").is_dir())
            self.assertTrue((root / "prepare").is_dir())
            self.assertTrue((root / "prepare" / "vdist" / "work").is_dir())
            self.assertTrue((root / "prepare" / "vdist" / "grid" / "work").is_dir())
            self.assertTrue((root / "prepare" / "vdist" / "surface" / "work").is_dir())
            self.assertTrue((root / "prepare" / "release_kernels").is_dir())
            self.assertTrue((root / "prepare" / "release_kernels" / "work").is_dir())
            self.assertTrue((root / "run" / "raw").is_dir())
            self.assertTrue((root / "run" / "staging").is_dir())
            self.assertTrue((root / "output").is_dir())
            self.assertTrue((root / "analysis").is_dir())

    def test_drift_config_json_schema_has_descriptions(self) -> None:
        schema_path = Path(__file__).resolve().parents[1] / "schemas" / "drift_config.schema.json"
        schema = json.loads(schema_path.read_text(encoding="utf-8"))
        self.assertEqual(schema["$id"], "https://raw.githubusercontent.com/Nkzono99/DRIFT/main/schemas/drift_config.schema.json")
        self.assertFalse(schema["additionalProperties"])
        self.assertIn("description", schema["properties"]["fields"])
        self.assertIn("description", schema["properties"]["photoemission"]["properties"]["ray_zenith_angle_deg"])
        self.assertIs(schema["properties"]["mpiemses"], False)
        self.assertIn("species_mode", schema["properties"]["vdist"]["properties"])
        for section, definition in schema["properties"].items():
            if isinstance(definition, dict) and definition.get("type") == "object":
                self.assertFalse(definition["additionalProperties"], section)
        self.assertNotIn("shape", schema["properties"]["output"]["properties"])
        species_schema = schema["properties"]["vdist_velocity_range"]["properties"]["species"]["items"]
        self.assertFalse(species_schema["additionalProperties"])
        self.assertNotIn("boundary_speed_quantile", species_schema["properties"])
        self.assertIn("species_index", species_schema["properties"])
        self.assertIn("speed_quantile", species_schema["properties"])
        self.assertIn("margin_fraction", species_schema["properties"])
        self.assertIn("margin_speed", species_schema["properties"])
        self.assertIn("speed_min", species_schema["properties"])

    def test_example_drift_config_uses_only_schema_section_keys(self) -> None:
        root = Path(__file__).resolve().parents[1]
        schema = json.loads((root / "schemas" / "drift_config.schema.json").read_text(encoding="utf-8"))
        config_text = "\n".join(
            line for line in (root / "configs" / "example_drift.toml").read_text(encoding="utf-8").splitlines()
            if not line.startswith("#:schema")
        )
        config = tomllib.loads(config_text)
        self.assertEqual(set(config) - set(schema["properties"]), set())
        for section, values in config.items():
            definition = schema["properties"].get(section)
            if not isinstance(definition, dict) or definition.get("type") != "object":
                continue
            allowed = set(definition["properties"])
            extra = set(values) - allowed
            self.assertEqual(extra, set(), section)

    def test_import_plasma_toml_v2_boundary_groups_with_plane_circle(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            plasma_toml = tmp_path / "plasma.toml"
            plasma_toml.write_text(
                """
[meta]
format_version = 2

[tmgrid]
nx = 400
ny = 200
nz = 800

[system]
nfbnd = [0, 0, 1]
mtd_vbnd = [0, 0, 1]

[ptcond]
zsbuf = 100.0
zssurf = 200.0

[ptcond.boundary_groups.lunar_surface]
enable_secondary_electron_emission = [true, true]

[[ptcond.boundaries]]
group_id = "lunar_surface"
type = "flat-surface"

[[ptcond.boundaries]]
group_id = "lunar_surface"
type = "plane-with-circlez"
plane_with_circle_radius = 50.0
plane_with_circle_origin = [200.0, 100.0, 240.0]

[[ptcond.boundaries]]
group_id = "lunar_surface"
type = "open-cylinderz"
cylinder_radius = 50.0
cylinder_height = 60.0
cylinder_origin = [200.0, 100.0, 240.0]

[[ptcond.boundaries]]
group_id = "lunar_surface"
type = "plane-with-circlez"
plane_with_circle_radius = 50.0
plane_with_circle_origin = [200.0, 100.0, 300.0]
""",
                encoding="utf-8",
            )

            imported = import_plasma_toml_boundaries(plasma_toml)
            fine_imported = import_plasma_toml_boundaries(plasma_toml, mesh_target_length=10.0)

        self.assertEqual(
            imported.boundary_types,
            ("flat-surface", "plane-with-circlez", "open-cylinderz", "plane-with-circlez"),
        )
        self.assertEqual(imported.unsupported, ())
        self.assertEqual(imported.periodic_axes, (True, True, False))
        self.assertEqual(imported.surface.nfaces, 178)
        lower_plate = imported.surface.face_center[np.isclose(imported.surface.face_center[:, 2], 240.0)]
        upper_plate = imported.surface.face_center[np.isclose(imported.surface.face_center[:, 2], 300.0)]
        self.assertEqual(lower_plate.shape[0], 64)
        self.assertEqual(upper_plate.shape[0], 64)
        lower_radius = np.linalg.norm(lower_plate[:, :2] - np.array([200.0, 100.0]), axis=1)
        self.assertGreaterEqual(float(np.min(lower_radius)), 50.0)
        self.assertGreater(fine_imported.surface.nfaces, imported.surface.nfaces)
        self.assertLessEqual(float(np.max(np.sqrt(fine_imported.surface.face_area))), 10.0)

    def test_import_plasma_toml_covers_supported_mpiemses_boundary_mesh_types(self) -> None:
        def params_for_type(btype: str) -> dict[str, object]:
            if btype == "flat-surface":
                return {"zssurf": 10.0}
            if btype in {
                "rectangle-hole",
                "dent-rectangle-hole",
                "cylinder-hole",
                "hyperboloid-hole",
                "ellipsoid-hole",
            }:
                return {
                    "zssurf": 10.0,
                    "xlrechole": [6.0, 0.0],
                    "xurechole": [10.0, 0.0],
                    "ylrechole": [6.0, 0.0],
                    "yurechole": [10.0, 0.0],
                    "zlrechole": [0.0, 4.0],
                    "rcurv": 0.5,
                }
            if btype == "plane-with-circle-hole":
                return {
                    "plane_with_circle_hole_zlower": 4.0,
                    "plane_with_circle_hole_height": 6.0,
                    "plane_with_circle_hole_radius": 2.0,
                }
            if btype == "rectangle":
                return {"rectangle_shape": [2.0, 8.0, 2.0, 8.0, 5.0, 5.0]}
            if btype == "rectangle-corners":
                return {
                    "rectangle_corners": [
                        [2.0, 2.0, 6.0],
                        [8.0, 2.0, 6.0],
                        [8.0, 8.0, 6.0],
                        [2.0, 8.0, 6.0],
                    ]
                }
            if btype == "cuboid":
                return {"cuboid_shape": [1.0, 4.0, 1.0, 5.0, 1.0, 6.0]}
            if btype == "sphere":
                return {"sphere_origin": [10.0, 10.0, 10.0], "sphere_radius": 2.0}
            if btype.startswith("circle"):
                return {"circle_origin": [10.0, 10.0, 10.0], "circle_radius": 2.0}
            if btype.startswith("cylinder") or btype.startswith("open-cylinder"):
                return {
                    "cylinder_origin": [8.0, 8.0, 4.0],
                    "cylinder_radius": 2.0,
                    "cylinder_height": 6.0,
                }
            if btype.startswith("disk"):
                return {
                    "disk_origin": [10.0, 10.0, 7.0],
                    "disk_height": 2.0,
                    "disk_radius": 3.0,
                    "disk_inner_radius": 1.0,
                }
            if btype.startswith("plane-with-circle"):
                return {
                    "plane_with_circle_origin": [10.0, 10.0, 10.0],
                    "plane_with_circle_radius": 2.0,
                }
            raise AssertionError(f"missing test parameters for {btype}")

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            plasma_toml = tmp_path / "plasma.toml"
            lines = ["[tmgrid]", "nx = 20", "ny = 20", "nz = 20", "", "[ptcond]", ""]
            for index, btype in enumerate(SUPPORTED_MPIEMSES_BOUNDARY_MESH_TYPES, start=1):
                lines.extend(
                    [
                        "[[ptcond.boundaries]]",
                        f'type = "{btype}"',
                        f"tag = {index}",
                    ]
                )
                for key, value in params_for_type(btype).items():
                    lines.append(f"{key} = {json.dumps(value)}")
                lines.append("")
            plasma_toml.write_text("\n".join(lines), encoding="utf-8")

            imported = import_plasma_toml_boundaries(plasma_toml, domain_shape=(21, 21, 21))
            primitives = import_plasma_toml_finbound_primitives(
                plasma_toml,
                domain_shape=(21, 21, 21),
            )

        self.assertEqual(imported.boundary_types, SUPPORTED_MPIEMSES_BOUNDARY_MESH_TYPES)
        self.assertEqual(imported.unsupported, ())
        self.assertGreaterEqual(imported.surface.nfaces, len(SUPPORTED_MPIEMSES_BOUNDARY_MESH_TYPES))
        self.assertEqual(
            {primitive.tag for primitive in primitives},
            set(range(1, len(SUPPORTED_MPIEMSES_BOUNDARY_MESH_TYPES) + 1)),
        )

    def test_import_plasma_toml_rejects_malformed_axis_boundary_types(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            plasma_toml = tmp_path / "plasma.toml"
            plasma_toml.write_text(
                """
[tmgrid]
nx = 20
ny = 20
nz = 20

[ptcond]

[[ptcond.boundaries]]
type = "cylinder-extra-z"
cylinder_origin = [8.0, 8.0, 4.0]
cylinder_radius = 2.0
cylinder_height = 6.0

[[ptcond.boundaries]]
type = "plane-with-circle-extra-z"
plane_with_circle_origin = [10.0, 10.0, 10.0]
plane_with_circle_radius = 2.0
""",
                encoding="utf-8",
            )

            imported = import_plasma_toml_boundaries(plasma_toml, domain_shape=(21, 21, 21))
            primitives = import_plasma_toml_finbound_primitives(
                plasma_toml,
                domain_shape=(21, 21, 21),
            )

        self.assertEqual(imported.boundary_types, ("cylinder-extra-z", "plane-with-circle-extra-z"))
        self.assertEqual(imported.unsupported, ("cylinder-extra-z", "plane-with-circle-extra-z"))
        self.assertEqual(imported.surface.nfaces, 0)
        self.assertEqual(primitives, ())

    def test_import_plasma_toml_finbound_surface_holes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            plasma_toml = tmp_path / "plasma.toml"
            plasma_toml.write_text(
                """
[tmgrid]
nx = 10
ny = 10
nz = 10

[[ptcond.boundaries]]
type = "rectangle-hole"
zssurf = 3.0
xlrechole = 4.0
xurechole = 6.0
ylrechole = 4.0
yurechole = 6.0
zlrechole = 0.0

[[ptcond.boundaries]]
type = "plane-with-circle-hole"
plane_with_circle_hole_zlower = 1.0
plane_with_circle_hole_height = 2.0
plane_with_circle_hole_radius = 1.0
""",
                encoding="utf-8",
            )

            imported = import_plasma_toml_boundaries(plasma_toml)

        self.assertEqual(imported.boundary_types, ("rectangle-hole", "plane-with-circle-hole"))
        self.assertEqual(imported.unsupported, ())
        self.assertGreater(imported.surface.nfaces, 180)
        cap_hit = first_surface_intersection(
            imported.surface,
            np.array([2.0, 5.0, 5.0]),
            np.array([2.0, 5.0, 2.0]),
        )
        self.assertIsNotNone(cap_hit)
        assert cap_hit is not None
        self.assertAlmostEqual(float(cap_hit.position[2]), 3.0)

    def test_imported_field_snapshot_embeds_si_finbound_primitives(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            plasma_toml = tmp_path / "plasma.toml"
            plasma_toml.write_text(
                """
[meta.unit_conversion]
dx = 0.5
to_c = 1000.0

[tmgrid]
nx = 10
ny = 10
nz = 10

[[ptcond.boundaries]]
type = "cylinder-hole"
zssurf = 3.0
xlrechole = 4.0
xurechole = 6.0
ylrechole = 4.0
yurechole = 6.0
zlrechole = 1.0
""",
                encoding="utf-8",
            )

            primitives = import_plasma_toml_finbound_primitives(plasma_toml)
            units = EmsesUnitSystem.from_toml_file(plasma_toml)
            field = make_field(
                surface=make_surface(),
            )
            field = FieldSnapshot.from_arrays(
                x=field.x,
                y=field.y,
                z=field.z,
                phi=field.phi,
                electric_x=field.electric_x,
                electric_y=field.electric_y,
                electric_z=field.electric_z,
                surface=field.surface,
                finbound_primitives=(
                    FinboundPrimitive(
                        kind=primitive.kind,
                        tag=primitive.tag,
                        params=tuple(value * units.length for value in primitive.params),
                    )
                    for primitive in primitives
                ),
            )
            field_path = tmp_path / "field_snapshot.h5"
            field.write(field_path)
            loaded = FieldSnapshot.read(field_path)

        self.assertEqual([primitive.kind for primitive in primitives], ["plane_circle_hole_z", "cylinder_z", "circle_z"])
        np.testing.assert_allclose(primitives[1].params[:5], [5.0, 5.0, 1.0, 1.0, 2.0])
        self.assertEqual([primitive.kind for primitive in loaded.finbound_primitives], ["plane_circle_hole_z", "cylinder_z", "circle_z"])
        np.testing.assert_allclose(loaded.finbound_primitives[1].params[:5], [2.5, 2.5, 0.5, 0.5, 1.0])

    def test_import_plasma_toml_finbound_objects(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            plasma_toml = tmp_path / "plasma.toml"
            plasma_toml.write_text(
                """
[tmgrid]
nx = 10
ny = 10
nz = 10

[ptcond]

[[ptcond.boundaries]]
type = "diskz"
disk_origin = [5.0, 5.0, 1.0]
disk_height = 2.0
disk_radius = 2.0
disk_inner_radius = 1.0

[[ptcond.boundaries]]
type = "rectangle-corners"
rectangle_corners = [
    [0.0, 0.0, 4.0],
    [2.0, 0.0, 4.0],
    [2.0, 2.0, 4.0],
    [0.0, 2.0, 4.0],
]
""",
                encoding="utf-8",
            )

            imported = import_plasma_toml_boundaries(plasma_toml)

        self.assertEqual(imported.boundary_types, ("diskz", "rectangle-corners"))
        self.assertEqual(imported.unsupported, ())

        annular_hit = first_surface_intersection(
            imported.surface,
            np.array([6.5, 5.0, 5.0]),
            np.array([6.5, 5.0, 0.0]),
        )
        self.assertIsNotNone(annular_hit)
        assert annular_hit is not None
        self.assertAlmostEqual(float(annular_hit.position[2]), 3.0)

        inner_hole = first_surface_intersection(
            imported.surface,
            np.array([5.5, 5.0, 5.0]),
            np.array([5.5, 5.0, 0.0]),
        )
        self.assertIsNone(inner_hole)

        quad_hit = first_surface_intersection(
            imported.surface,
            np.array([1.0, 1.0, 5.0]),
            np.array([1.0, 1.0, 3.0]),
        )
        self.assertIsNotNone(quad_hit)
        assert quad_hit is not None
        self.assertAlmostEqual(float(quad_hit.position[2]), 4.0)


class ChargingTests(unittest.TestCase):
    def test_equilibrium_root_from_lut(self) -> None:
        field = make_field()
        lut = make_zero_charge_lut(field)
        charge, psi = lut.equilibrium_charge(0, 1.0e-6)
        self.assertAlmostEqual(psi, 0.0)
        self.assertAlmostEqual(charge, 0.0)

    def test_equilibrium_model_interpolates_full_grid_lut(self) -> None:
        field = FieldSnapshot.from_arrays(
            x=[0.0, 1.0],
            y=[0.0, 1.0],
            z=[0.0, 1.0],
            phi=np.zeros((2, 2, 2), dtype=np.float64),
            electric_x=np.zeros((2, 2, 2), dtype=np.float64),
            electric_y=np.zeros((2, 2, 2), dtype=np.float64),
            electric_z=np.zeros((2, 2, 2), dtype=np.float64),
            surface=SurfaceMesh.empty(),
        )
        psi_eq = np.zeros((8, 1), dtype=np.float64)
        tau_q = np.zeros((8, 1), dtype=np.float64)
        for k in range(2):
            for j in range(2):
                for i in range(2):
                    node = field.linear_grid_node_index(i, j, k)
                    psi_eq[node, 0] = float(i + j + k)
                    tau_q[node, 0] = 10.0 * psi_eq[node, 0]
        lut = ChargingLUT.from_arrays(
            psi_grid=[0.0, 1.0],
            j_e=np.zeros((8, 2), dtype=np.float64),
            j_i=np.zeros((8, 2), dtype=np.float64),
            psi_eq=psi_eq,
            tau_q=tau_q,
        )
        model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
        charge, psi = model.charge_at(np.array([0.5, 0.5, 0.5], dtype=np.float64), 1.0e-6)
        self.assertAlmostEqual(psi, 1.5)
        np.testing.assert_allclose(charge, 4.0 * np.pi * EPSILON_0 * 1.0e-6 * 1.5)
        self.assertAlmostEqual(
            model.relaxation_time_at(np.array([0.5, 0.5, 0.5], dtype=np.float64)),
            15.0,
        )

    def test_equilibrium_model_interpolates_current_density_before_root(self) -> None:
        field = FieldSnapshot.from_arrays(
            x=[0.0, 1.0],
            y=[0.0],
            z=[0.0],
            phi=np.zeros((2, 1, 1), dtype=np.float64),
            electric_x=np.zeros((2, 1, 1), dtype=np.float64),
            electric_y=np.zeros((2, 1, 1), dtype=np.float64),
            electric_z=np.zeros((2, 1, 1), dtype=np.float64),
            surface=SurfaceMesh.empty(),
        )
        psi_grid = np.array([-1.0, 0.0, 1.0, 2.0], dtype=np.float64)
        node_roots = np.array([0.0, 1.0], dtype=np.float64)
        lut = ChargingLUT.from_arrays(
            psi_grid=psi_grid,
            j_e=psi_grid[None, :] - node_roots[:, None],
            j_i=np.zeros((2, psi_grid.size), dtype=np.float64),
        )
        model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
        _charge, psi = model.charge_at(np.array([0.25, 0.0, 0.0], dtype=np.float64), 1.0e-6)
        self.assertAlmostEqual(psi, 0.25)

    def test_raycast_photoelectron_shadowing(self) -> None:
        ground = make_surface()
        wall_vertices = np.array(
            [
                [0.5, -1.0, 0.0],
                [0.5, 1.0, 0.0],
                [0.5, 1.0, 2.0],
                [0.5, -1.0, 2.0],
            ],
            dtype=np.float64,
        )
        vertices = np.vstack([ground.vertices, wall_vertices])
        faces = np.vstack([ground.faces, np.array([[4, 5, 6], [4, 6, 7]], dtype=np.int64)])
        surface = SurfaceMesh.from_arrays(vertices=vertices, faces=faces)
        model = PhotoelectronRaycastModel(
            current_density=1.0,
            sun_direction=np.array([1.0, 0.0, 0.0], dtype=np.float64),
        )
        self.assertFalse(model.is_illuminated(np.array([0.0, 0.0, 0.5]), surface))
        accelerated_flags, accelerated_angles = model.surface_illumination(surface)
        brute_flags, brute_angles = model.surface_illumination(surface, use_acceleration=False)
        np.testing.assert_array_equal(accelerated_flags, brute_flags)
        np.testing.assert_allclose(accelerated_angles, brute_angles)

    def test_raycast_photoelectron_plasma_toml_uses_emissn_angles_before_drift_fallback(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "plasma.toml"
            path.write_text(
                """
[[meta.physical.species]]

[[meta.physical.species]]
emission_current_density_A_m2 = 4.5e-6

[[species]]
nflag_emit = 0
vdthz = 10.0
vdthxy = 190.0

[[species]]
nflag_emit = 2
curf = 3.0

[emissn]
ray_zenith_angle_deg = [0.0, 20.0]
ray_azimuth_angle_deg = [0.0, 40.0]
decrease_current_according_to_incident_angle = false
""",
                encoding="utf-8",
            )
            model = PhotoelectronRaycastModel.from_plasma_toml(path)
            self.assertAlmostEqual(model.current_density, 4.5e-6)
            np.testing.assert_allclose(model.sun_direction, sun_direction_from_angles(20.0, 40.0))

            path.write_text(
                """
[[species]]
nflag_emit = 0
vdthz = 10.0
vdthxy = 190.0

[[species]]
nflag_emit = 2
curf = 3.0

[emissn]
ray_zenith_angle_deg = [9999.0, 9999.0]
ray_azimuth_angle_deg = [9999.0, 9999.0]
""",
                encoding="utf-8",
            )
            fallback = PhotoelectronRaycastModel.from_plasma_toml(path)
            np.testing.assert_allclose(fallback.sun_direction, sun_direction_from_angles(10.0, 10.0))


class BeachHistoryTests(unittest.TestCase):
    def test_beach_charge_history_schema_validation(self) -> None:
        history = BeachChargeHistory.from_arrays(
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
            element_area=[0.5, 0.5],
            object_id=[0, 1],
            q_mesh=np.array([[1.0e-16, 2.0e-16], [1.5e-16, 2.5e-16]], dtype=np.float64),
            phi_mesh=np.zeros((2, 2), dtype=np.float64),
            object_name=np.asarray([b"bed", b"target"]),
            target_flag=np.asarray([0, 1], dtype=np.int8),
            selected_snapshot_ids=[0, 1],
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "beach_charge_history.h5"
            history.write(path)
            validate_beach_charge_history_schema(path)
            assert_product_metadata(self, path, "drift.beach_charge_history", "beach_charge_history.h5")
            with h5py.File(path, "r") as handle:
                self.assertEqual(_decode_h5_attr(handle["charge_history/q_mesh"].attrs["unit"]), "C")

            with h5py.File(path, "a") as handle:
                del handle["charge_history/phi_mesh"]
                handle["charge_history"].create_dataset("phi_mesh", data=np.zeros((1, 2), dtype=np.float64))
            with self.assertRaises(ValueError):
                validate_beach_charge_history_schema(path)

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
            summary_path = Path(tmp) / "beach_summary.json"
            summary = inspect_beach(
                input_path=str(path),
                output_path=str(summary_path),
                target_object_id=20,
            )
            summary_written = summary_path.exists()
        np.testing.assert_allclose(loaded.target_charge(object_id=20), [2.0, 4.0])
        self.assertEqual(summary["snapshots"], 2)
        self.assertEqual(summary["target"]["charge_last"], 4.0)
        self.assertTrue(summary_written)

    def test_object_metadata_ids_drive_name_and_flag_selection(self) -> None:
        history = BeachChargeHistory.from_arrays(
            time=[0.0, 1.0],
            node_position=np.zeros((3, 3), dtype=np.float64),
            element_connectivity=np.array([[0, 1, 2], [0, 2, 1], [1, 2, 0]], dtype=np.int64),
            element_area=[1.0, 2.0, 3.0],
            object_id=[10, 20, 30],
            q_mesh=np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]], dtype=np.float64),
            phi_mesh=np.zeros((2, 3), dtype=np.float64),
            object_metadata_id=np.asarray([10, 20, 30], dtype=np.int64),
            object_name=np.asarray([b"bed", b"target", b"wall"]),
            target_flag=np.asarray([0, 1, 0], dtype=np.int8),
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "beach_charge_history.h5"
            history.write(path)
            validate_beach_charge_history_schema(path)
            summary = inspect_beach(input_path=str(path), target_object_name="target")
            loaded = BeachChargeHistory.read(path)
            with h5py.File(path, "r") as handle:
                np.testing.assert_array_equal(handle["object/object_id"], [10, 20, 30])

        np.testing.assert_allclose(loaded.target_charge(object_name="target"), [2.0, 5.0])
        np.testing.assert_allclose(loaded.target_charge(), [2.0, 5.0])
        self.assertEqual(summary["target"]["charge_last"], 5.0)

    def test_rejects_beach_output_directory(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(ValueError, "beach_charge_history.h5"):
                BeachChargeHistory.read(Path(tmp))

    def test_build_release_kernel_records_beach_target_charge(self) -> None:
        field = make_field()
        object_names = np.asarray([str(i) for i in range(21)], dtype="S128")
        object_names[20] = b"top_particle"
        history = BeachChargeHistory.from_arrays(
            time=[0.0, 1.0],
            node_position=np.array(
                [
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, -1.0],
                    [1.0, 0.0, -1.0],
                    [0.0, 1.0, -1.0],
                ],
                dtype=np.float64,
            ),
            element_connectivity=np.array([[3, 4, 5], [0, 1, 2]], dtype=np.int64),
            element_area=[1.0, 2.0],
            object_id=[10, 20],
            q_mesh=np.array([[1.0e-12, 2.0e-12], [3.0e-12, 4.0e-12]], dtype=np.float64),
            phi_mesh=np.zeros((2, 2), dtype=np.float64),
            object_name=object_names,
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            beach_path = tmp_path / "beach_charge_history.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernels.h5"
            field.write(field_path)
            history.write(beach_path)
            config_path.write_text(
                """
[beach_postprocess]
target_object_name = "top_particle"
launch_height_factor = 10.0

[dust]
size_bins = [1.0e-6]

[source]
flux = 1.0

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
peel_factor = 0.25
""",
                encoding="utf-8",
            )
            build_simple_release_kernel(
                field_path=str(field_path),
                config_path=str(config_path),
                output_path=str(output_path),
                beach_path=str(beach_path),
            )
            kernel = ReleaseKernels.read(output_path)
        np.testing.assert_allclose(kernel.diagnostics["Q_target"], [2.0e-12, 4.0e-12])
        self.assertIn("F_adh_mean", kernel.diagnostics)
        self.assertIn("W_adh_mean", kernel.diagnostics)
        self.assertIn("W_elec_time", kernel.diagnostics)
        self.assertIn("Q_crit_mean", kernel.diagnostics)
        self.assertIn("t_charge_mean", kernel.diagnostics)
        self.assertIn("launch_probability", kernel.diagnostics)
        self.assertEqual(kernel.diagnostics["W_adh_mean"].shape, (2, 1))
        self.assertEqual(kernel.diagnostics["W_elec_time"].shape, (2, 1))
        np.testing.assert_allclose(kernel.representative_charge[0], kernel.diagnostics["Q_crit_mean"][0])

    def test_build_release_kernel_preserves_surface_lut_indexing_when_counts_match(self) -> None:
        surface = rectangle_plane([0.0, 2.0, 0.0, 2.0, 0.0, 0.0], target_length=1.0)
        shape = (2, 2, 2)
        field = FieldSnapshot.from_arrays(
            x=[0.0, 2.0], y=[0.0, 2.0], z=[0.0, 2.0],
            phi=np.zeros(shape), electric_x=np.zeros(shape),
            electric_y=np.zeros(shape), electric_z=np.zeros(shape), surface=surface,
        )
        self.assertEqual(surface.nfaces, int(np.prod(field.shape)))
        expected_psi = np.where(surface.face_center[:, 0] < 1.0, 1.0, -1.0)
        radius = 1.0e-6
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            field_path = root / "field_snapshot.h5"
            currents_path = root / "currents.csv"
            lut_path = root / "surface_charging_lut.h5"
            config_path = root / "release.toml"
            output_path = root / "release_kernels.h5"
            field.write(field_path)
            rows = ["node,target_kind,target_id,psi,j_e,j_i\n"]
            for face, equilibrium in enumerate(expected_psi):
                for psi in [-2.0, 0.0, 2.0]:
                    electron_current = (equilibrium - psi - 4.0) * 1.0e-6
                    rows.append(f"{face},surface,{face},{psi},{electron_current},4.0e-6\n")
            currents_path.write_text("".join(rows), encoding="utf-8")
            import_vdist_currents(
                input_path=str(currents_path), output_path=str(lut_path), field_path=str(field_path),
            )
            config_path.write_text("[dust]\nsize_bins = [1.0e-6]\n", encoding="utf-8")
            build_simple_release_kernel(
                field_path=str(field_path), config_path=str(config_path),
                output_path=str(output_path), charging_lut_path=str(lut_path),
            )
            kernel = ReleaseKernels.read(output_path)
            actual_psi = kernel.diagnostics["Q_eq_release"][:, 0] / (4.0 * np.pi * EPSILON_0 * radius)
            np.testing.assert_allclose(actual_psi, expected_psi[kernel.face_id])

            # Legacy surface LUTs lack target metadata, including when grids
            # and surfaces happen to have the same number of rows.
            with h5py.File(lut_path, "r+") as handle:
                handle.attrs.pop("target_kind", None)
            for use_gate in ("false", "true"):
                config_path.write_text(
                    "[dust]\nsize_bins = [1.0e-6]\n"
                    f"[source]\nuse_charging_lut_release_gate = {use_gate}\n",
                    encoding="utf-8",
                )
                build_simple_release_kernel(
                    field_path=str(field_path), config_path=str(config_path),
                    output_path=str(output_path), charging_lut_path=str(lut_path),
                )
                kernel = ReleaseKernels.read(output_path)
                actual_psi = kernel.diagnostics["Q_eq_release"][:, 0] / (4.0 * np.pi * EPSILON_0 * radius)
                np.testing.assert_allclose(actual_psi, expected_psi[kernel.face_id])

            with h5py.File(lut_path, "r+") as handle:
                handle.attrs["target_kind"] = "grid"
            with self.assertRaisesRegex(ValueError, "requires a surface charging LUT"):
                build_simple_release_kernel(
                    field_path=str(field_path), config_path=str(config_path),
                    output_path=str(output_path), charging_lut_path=str(lut_path),
                )

            # A surface LUT must cover every mesh face, even if sources are coarsened.
            incomplete = ChargingLUT.from_arrays(
                psi_grid=[-2.0, 2.0], j_e=np.zeros((surface.nfaces - 1, 2)),
                j_i=np.zeros((surface.nfaces - 1, 2)), psi_eq=expected_psi[:-1],
            )
            incomplete.write(lut_path)
            with self.assertRaisesRegex(ValueError, "surface charging LUT node count"):
                build_simple_release_kernel(
                    field_path=str(field_path), config_path=str(config_path),
                    output_path=str(output_path), charging_lut_path=str(lut_path),
                )

    def test_build_release_kernel_uses_charging_lut_release_gate(self) -> None:
        field = make_field()
        object_names = np.asarray([str(i) for i in range(21)], dtype="S128")
        object_names[20] = b"top_particle"
        history = BeachChargeHistory.from_arrays(
            time=[0.0, 1.0],
            node_position=np.array(
                [
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, -1.0],
                    [1.0, 0.0, -1.0],
                    [0.0, 1.0, -1.0],
                ],
                dtype=np.float64,
            ),
            element_connectivity=np.array([[3, 4, 5], [0, 1, 2]], dtype=np.int64),
            element_area=[1.0, 2.0],
            object_id=[10, 20],
            q_mesh=np.array([[1.0e-12, 2.0e-12], [3.0e-12, 4.0e-12]], dtype=np.float64),
            phi_mesh=np.zeros((2, 2), dtype=np.float64),
            object_name=object_names,
        )
        lut = ChargingLUT.from_arrays(
            psi_grid=[0.0, 1.0],
            j_e=np.zeros((field.surface.nfaces, 2), dtype=np.float64),
            j_i=np.zeros((field.surface.nfaces, 2), dtype=np.float64),
            psi_eq=np.array([[1.0e6], [0.0]], dtype=np.float64),
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            beach_path = tmp_path / "beach_charge_history.h5"
            lut_path = tmp_path / "charging_lut.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernels.h5"
            field.write(field_path)
            history.write(beach_path)
            lut.write(lut_path)
            config_path.write_text(
                """
[beach_postprocess]
target_object_name = "top_particle"
launch_height_factor = 10.0

[dust]
size_bins = [1.0e-6]

[source]
flux = 1.0
use_beach_charging_time = false
use_charging_lut_release_gate = true

[adhesion]
model = "vdw_work"
hamaker_constant = 1.0e-40
contact_distance = 1.0e-9
cutoff_distance = 11.0e-9
roughness_factor = 0.5
contact_geometry = "sphere_sphere"
contact_count = 2.0
peel_factor = 0.25
""",
                encoding="utf-8",
            )
            build_simple_release_kernel(
                field_path=str(field_path),
                config_path=str(config_path),
                output_path=str(output_path),
                beach_path=str(beach_path),
                charging_lut_path=str(lut_path),
            )
            kernel = ReleaseKernels.read(output_path)

        self.assertIn("Q_eq_release", kernel.diagnostics)
        self.assertIn("release_allowed_by_charging_lut", kernel.diagnostics)
        self.assertGreater(float(kernel.diagnostics["Q_eq_release"][0, 0]), 0.0)
        np.testing.assert_array_equal(kernel.diagnostics["release_allowed_by_charging_lut"], [[1.0], [0.0]])
        np.testing.assert_allclose(kernel.j_emit, [[1.0], [0.0]])

    def test_build_release_kernels_requires_explicit_charging_lut_for_release_gate(self) -> None:
        field = make_field()
        object_names = np.asarray([str(i) for i in range(21)], dtype="S128")
        object_names[20] = b"top_particle"
        history = BeachChargeHistory.from_arrays(
            time=[0.0, 1.0],
            node_position=np.array(
                [
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, -1.0],
                    [1.0, 0.0, -1.0],
                    [0.0, 1.0, -1.0],
                ],
                dtype=np.float64,
            ),
            element_connectivity=np.array([[3, 4, 5], [0, 1, 2]], dtype=np.int64),
            element_area=[1.0, 2.0],
            object_id=[10, 20],
            q_mesh=np.array([[1.0e-12, 2.0e-12], [3.0e-12, 4.0e-12]], dtype=np.float64),
            phi_mesh=np.zeros((2, 2), dtype=np.float64),
            object_name=object_names,
        )
        stale_lut = ChargingLUT.from_arrays(
            psi_grid=[0.0, 1.0],
            j_e=np.zeros((field.surface.nfaces, 2), dtype=np.float64),
            j_i=np.zeros((field.surface.nfaces, 2), dtype=np.float64),
            psi_eq=np.array([[1.0e6], [0.0]], dtype=np.float64),
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            beach_path = tmp_path / "beach_charge_history.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernels.h5"
            prepare_dir = tmp_path / "prepare"
            stale_lut_path = prepare_dir / "vdist" / "surface" / "surface_charging_lut.h5"
            stale_lut_path.parent.mkdir(parents=True)
            field.write(field_path)
            history.write(beach_path)
            stale_lut.write(stale_lut_path)
            config_path.write_text(
                """
[beach_postprocess]
target_object_name = "top_particle"

[dust]
size_bins = [1.0e-6]

[source]
flux = 1.0
use_charging_lut_release_gate = true

[adhesion]
model = "vdw_work"
hamaker_constant = 1.0e-40
contact_distance = 1.0e-9
cutoff_distance = 11.0e-9
roughness_factor = 0.5
contact_geometry = "sphere_sphere"
contact_count = 2.0
peel_factor = 0.25
""",
                encoding="utf-8",
            )
            build_release_kernels(
                field_path=field_path,
                beach_path=beach_path,
                release_config_path=config_path,
                output_path=output_path,
                prepare_dir=prepare_dir,
            )
            kernel = ReleaseKernels.read(output_path)

        self.assertNotIn("Q_eq_release", kernel.diagnostics)
        self.assertNotIn("release_allowed_by_charging_lut", kernel.diagnostics)
        np.testing.assert_allclose(kernel.j_emit, [[1.0], [1.0]])

    def test_release_kernel_rejects_empty_beach_workdir(self) -> None:
        field = make_field()
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernels.h5"
            workdir = tmp_path / "work"
            (workdir / "case_000000").mkdir(parents=True)
            field.write(field_path)
            config_path.write_text("[source]\nflux = 1.0\n", encoding="utf-8")

            with self.assertRaisesRegex(ValueError, "beach_charge_history.h5"):
                build_simple_release_kernel(
                    field_path=str(field_path),
                    config_path=str(config_path),
                    output_path=str(output_path),
                    beach_path=str(workdir),
                    require_beach=True,
                )

    def test_release_kernel_rejects_assignment_without_selected_faces(self) -> None:
        field = make_field()
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "release.toml"
            assignment_path = tmp_path / "release_kernel_assignment.csv"
            output_path = tmp_path / "release_kernels.h5"
            field.write(field_path)
            config_path.write_text(
                """
[source]
flux = 1.0

[source_geometry]
method = "area_stratified"
max_sources = 1
""",
                encoding="utf-8",
            )
            assignment_path.write_text(
                "face_id,representative_face,case_id,rank,weight,distance\n999,999,0,0,1.0,0.0\n",
                encoding="utf-8",
            )

            with self.assertRaisesRegex(ValueError, "no rows for selected source faces"):
                build_simple_release_kernel(
                    field_path=str(field_path),
                    config_path=str(config_path),
                    output_path=str(output_path),
                    assignment_path=str(assignment_path),
                )

    def test_release_kernel_rejects_stale_source_geometry_aliases(self) -> None:
        field = make_field()
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernels.h5"
            field.write(field_path)
            config_path.write_text(
                """
[source_geometry]
method = "coarse"
""",
                encoding="utf-8",
            )

            with self.assertRaisesRegex(ValueError, "area_stratified"):
                build_simple_release_kernel(
                    field_path=str(field_path),
                    config_path=str(config_path),
                    output_path=str(output_path),
                )

    def test_release_kernel_rejects_uncapped_source_geometry(self) -> None:
        field = make_field()
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernels.h5"
            field.write(field_path)
            config_path.write_text(
                """
[source_geometry]
max_sources = 0
""",
                encoding="utf-8",
            )

            with self.assertRaisesRegex(ValueError, "max_sources"):
                build_simple_release_kernel(
                    field_path=str(field_path),
                    config_path=str(config_path),
                    output_path=str(output_path),
                )

    def test_beach_monte_carlo_scales_emit_and_velocity_distribution(self) -> None:
        field = make_field()
        object_names = np.asarray([str(i) for i in range(21)], dtype="S128")
        object_names[20] = b"top_particle"
        history = BeachChargeHistory.from_arrays(
            time=[0.0, 1.0],
            node_position=np.array(
                [
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, -1.0],
                    [1.0, 0.0, -1.0],
                    [0.0, 1.0, -1.0],
                ],
                dtype=np.float64,
            ),
            element_connectivity=np.array([[3, 4, 5], [0, 1, 2]], dtype=np.int64),
            element_area=[1.0, 2.0],
            object_id=[10, 20],
            q_mesh=np.array([[1.0e-12, 2.0e-12], [3.0e-12, 4.0e-12]], dtype=np.float64),
            phi_mesh=np.zeros((2, 2), dtype=np.float64),
            object_name=object_names,
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            beach_path = tmp_path / "beach_charge_history.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernels.h5"
            field.write(field_path)
            history.write(beach_path)
            config_path.write_text(
                """
[beach_postprocess]
target_object_name = "top_particle"
launch_height_factor = 10.0

[dust]
size_bins = [1.0e-6]

[source]
flux = 2.0
use_beach_charging_time = true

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
n_samples = 64
seed = 11
""",
                encoding="utf-8",
            )
            build_simple_release_kernel(
                field_path=str(field_path),
                config_path=str(config_path),
                output_path=str(output_path),
                beach_path=str(beach_path),
            )
            kernel = ReleaseKernels.read(output_path)

        self.assertIn("J_emit_charging_weight", kernel.diagnostics)
        self.assertIn("v0_samples", kernel.diagnostics)
        self.assertIn("release_sample_weight", kernel.diagnostics)
        self.assertGreater(float(np.sum(kernel.diagnostics["release_sample_weight"])), 0.0)
        self.assertGreater(float(np.sum(kernel.diagnostics["v0_samples"])), 0.0)
        np.testing.assert_allclose(
            kernel.j_emit,
            2.0 * kernel.diagnostics["J_emit_charging_weight"],
        )
        self.assertGreater(float(np.max(kernel.representative_velocity)), 0.0)

    def test_beach_monte_carlo_preserves_explicit_speed_distribution(self) -> None:
        field = make_field()
        object_names = np.asarray([str(i) for i in range(21)], dtype="S128")
        object_names[20] = b"top_particle"
        history = BeachChargeHistory.from_arrays(
            time=[0.0, 1.0],
            node_position=np.array(
                [
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, -1.0],
                    [1.0, 0.0, -1.0],
                    [0.0, 1.0, -1.0],
                ],
                dtype=np.float64,
            ),
            element_connectivity=np.array([[3, 4, 5], [0, 1, 2]], dtype=np.int64),
            element_area=[1.0, 2.0],
            object_id=[10, 20],
            q_mesh=np.array([[1.0e-12, 2.0e-12], [3.0e-12, 4.0e-12]], dtype=np.float64),
            phi_mesh=np.zeros((2, 2), dtype=np.float64),
            object_name=object_names,
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            beach_path = tmp_path / "beach_charge_history.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernels.h5"
            field.write(field_path)
            history.write(beach_path)
            config_path.write_text(
                """
[beach_postprocess]
target_object_name = "top_particle"

[dust]
size_bins = [1.0e-6]

[source]
flux = 1.0
use_beach_charging_time = true

[launch]
speed_bin_edges = [10.0, 20.0, 30.0]
speed_pdf = [0.0, 1.0]

[adhesion]
model = "vdw_work"
hamaker_constant = 1.0e-32
contact_distance = 1.0e-9
cutoff_distance = 11.0e-9
roughness_factor = 0.5
contact_geometry = "sphere_sphere"
contact_count = 2.0
peel_factor = 0.5

[monte_carlo]
n_samples = 64
seed = 11
""",
                encoding="utf-8",
            )
            build_simple_release_kernel(
                field_path=str(field_path),
                config_path=str(config_path),
                output_path=str(output_path),
                beach_path=str(beach_path),
            )
            kernel = ReleaseKernels.read(output_path)

        self.assertIn("v0_samples", kernel.diagnostics)
        np.testing.assert_allclose(kernel.representative_velocity, [[25.0]])

    def test_adhesion_model_from_handoff_formulas(self) -> None:
        model = AdhesionModel.from_config(
            {
                "model": "vdw_work",
                "hamaker_constant": 1.0e-19,
                "contact_distance": 1.0e-9,
                "cutoff_distance": 11.0e-9,
                "roughness_factor": 0.5,
                "contact_geometry": "sphere_sphere",
                "contact_count": 2.0,
                "peel_factor": 0.25,
            }
        )
        radius = np.array([2.0e-6], dtype=np.float64)
        np.testing.assert_allclose(model.effective_radius(radius), [1.0e-6])
        expected_force = 2.0 * 0.5 * 1.0e-19 * 1.0e-6 / (6.0 * 1.0e-18)
        expected_work = 0.25 * 2.0 * 0.5 * 1.0e-19 * 1.0e-6 / 6.0
        expected_work *= 1.0 / 1.0e-9 - 1.0 / 11.0e-9
        np.testing.assert_allclose(model.pull_off_force(radius), [expected_force])
        np.testing.assert_allclose(model.adhesion_work(radius), [expected_work])


class ReleaseKernelsTests(unittest.TestCase):
    def test_sampling_uses_emit_area_weights(self) -> None:
        field = make_field()
        kernel = ReleaseKernels.from_arrays(
            face_id=[0, 1],
            source_position=field.surface.face_center,
            source_normal=field.surface.face_normal,
            source_area=field.surface.face_area,
            size_bin=[0],
            j_emit=np.array([[1.0], [3.0]]),
            launch_height=np.array([[0.1], [0.1]]),
            radius=[1.0e-6],
            velocity=DistributionSpec.constant(0.0),
            charge=DistributionSpec.constant(0.0),
        )
        batch = kernel.sample_launches(
            n_particles=4000,
            rng=np.random.default_rng(123),
            dust_density=3000.0,
        )
        fraction_face_1 = np.mean(batch.source_face == 1)
        self.assertGreater(fraction_face_1, 0.70)
        self.assertLess(fraction_face_1, 0.80)
        self.assertTrue(np.all(batch.position[:, 2] > 0.0))

    def test_release_kernel_roundtrip_diagnostics(self) -> None:
        surface = make_surface()
        surface = SurfaceMesh.from_arrays(
            vertices=surface.vertices,
            faces=surface.faces,
            face_center=surface.face_center,
            face_area=[1.0, 2.0],
            face_normal=surface.face_normal,
        )
        field = make_field(surface=surface)
        kernel = ReleaseKernels.from_arrays(
            face_id=[0, 1],
            source_position=surface.face_center,
            source_normal=surface.face_normal,
            source_area=surface.face_area,
            size_bin=[0],
            j_emit=np.array([[1.0], [1.0]]),
            radius=[1.0e-6],
            radius_edges=[0.5e-6, 1.5e-6],
            radius_sampling="log_uniform",
            diagnostics={"Q_target": np.array([1.0, 2.0], dtype=np.float64)},
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "release_kernels.h5"
            field_path = Path(tmp) / "field_snapshot.h5"
            summary_path = Path(tmp) / "release_summary.json"
            field.write(field_path)
            kernel.write(path)
            summary = inspect_release_kernels(input_path=str(path), output_path=str(summary_path), field_path=str(field_path))
            summary_written = summary_path.exists()
            loaded = ReleaseKernels.read(path)
        np.testing.assert_allclose(loaded.diagnostics["Q_target"], [1.0, 2.0])
        np.testing.assert_allclose(loaded.radius_edges, [0.5e-6, 1.5e-6])
        self.assertEqual(loaded.radius_sampling, "log_uniform")
        self.assertEqual(summary["face_count"], 2)
        self.assertEqual(summary["size_bin_count"], 1)
        self.assertEqual(summary["total_source_strength_density"], 2.0)
        self.assertEqual(summary["total_source_strength"], 3.0)
        self.assertIn("Q_target", summary["diagnostic_names"])
        self.assertTrue(summary_written)

    def test_release_kernel_reader_requires_canonical_datasets(self) -> None:
        kernel = ReleaseKernels.from_arrays(
            face_id=[0],
            source_position=[[0.0, 0.0, 0.0]],
            source_normal=[[0.0, 0.0, 1.0]],
            source_area=[1.0],
            size_bin=[0],
            j_emit=np.array([[1.0]]),
            launch_height=np.array([[0.1]]),
            radius=[1.0e-6],
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "release_kernels.h5"
            kernel.write(path)
            with h5py.File(path, "a") as handle:
                del handle["release/radius"]
            with self.assertRaises(KeyError):
                ReleaseKernels.read(path)

    def test_build_release_kernel_reads_launch_distributions(self) -> None:
        field = make_field()
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernels.h5"
            field.write(field_path)
            config_path.write_text(
                """
[dust]
size_bins = [1.0e-6]

[source]
flux = 1.0

[source_geometry]
max_sources = 1

[launch]
speed_bin_edges = [1.0, 2.0, 3.0]
speed_pdf = [0.0, 1.0]
charge_distribution = "normal"
charge_mean = 1.0e-15
charge_std = 2.0e-16
direction = "cone"
direction_theta_rms_deg = 5.0
""",
                encoding="utf-8",
            )
            build_simple_release_kernel(
                field_path=str(field_path),
                config_path=str(config_path),
                output_path=str(output_path),
            )
            validate_release_kernels_schema(output_path)
            kernel = ReleaseKernels.read(output_path)

        self.assertEqual(kernel.representative_velocity.shape, (1, 1))
        self.assertEqual(kernel.face_id.size, 1)
        self.assertAlmostEqual(float(np.sum(kernel.source_area)), float(np.sum(field.surface.face_area)))
        self.assertGreater(float(kernel.representative_velocity[0, 0]), 0.0)
        self.assertEqual(kernel.representative_charge.shape, (1, 1))
        self.assertAlmostEqual(float(kernel.representative_charge[0, 0]), 1.0e-15)
        self.assertEqual(kernel.direction.representation, "cone")
        self.assertAlmostEqual(float(kernel.direction.attrs["theta_rms"]), np.deg2rad(5.0))

    def test_build_release_kernel_writes_analytic_launch_models(self) -> None:
        surface = make_surface()
        surface = SurfaceMesh.from_arrays(
            vertices=surface.vertices,
            faces=surface.faces,
            face_center=surface.face_center,
            face_area=surface.face_area,
            face_normal=surface.face_normal,
            illumination_flag=[1, 0],
        )
        field = make_field(surface=surface)
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernels.h5"
            field.write(field_path)
            config_path.write_text(
                """
[dust]
size_bins = [1.0e-6]

[source_geometry]
max_sources = 2

[launch.default.speed]
distribution = "constant"
value = 0.01

[launch.default.angle]
distribution = "surface_normal"

[launch.illuminated.speed]
distribution = "energy_exponential"
mean_speed = 0.20

[launch.illuminated.angle]
distribution = "cosine_power"
power = 1.0

[launch.shadow.speed]
distribution = "lognormal"
mean = 0.03
sigma_ln = 0.5

[launch.shadow.angle]
distribution = "cone"
direction_theta_rms_deg = 5.0

[launch.local_selector]
kind = "illumination_flag"
illuminated_values = [1]
shadow_values = [0]
""",
                encoding="utf-8",
            )
            build_simple_release_kernel(
                field_path=str(field_path),
                config_path=str(config_path),
                output_path=str(output_path),
            )
            kernel = ReleaseKernels.read(output_path)

        self.assertIsNotNone(kernel.launch_models)
        assert kernel.launch_models is not None
        np.testing.assert_array_equal(kernel.launch_model_id, [1, 2])
        self.assertEqual(kernel.launch_models.model_name, ("default", "illuminated", "shadow"))
        self.assertEqual(kernel.launch_models.speed_distribution[1], "energy_exponential")
        self.assertEqual(kernel.launch_models.speed_distribution[2], "lognormal")
        self.assertEqual(kernel.launch_models.angle_distribution[1], "cosine_power")
        self.assertEqual(kernel.launch_models.angle_distribution[2], "cone")

    def test_build_release_kernels_cli_builds_model_only_kernel(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernels.h5"
            prepare_dir = tmp_path / "prepare"
            field.write(field_path)
            config_path.write_text(
                """
[dust]
size_bins = [1.0e-6]

[source]
flux = 2.5

[source_geometry]
max_sources = 1

[launch.default.speed]
distribution = "maxwell_flux"
mean_speed = 0.12

[launch.default.angle]
distribution = "cosine_power"
power = 2.0
""",
                encoding="utf-8",
            )
            args = build_parser().parse_args(
                [
                    "build-release-kernels",
                    "--field",
                    str(field_path),
                    "--release-config",
                    str(config_path),
                    "--output",
                    str(output_path),
                    "--prepare",
                    str(prepare_dir),
                ]
            )
            with mock.patch("builtins.print") as print_mock:
                self.assertEqual(build_kernels_main(args), 0)
            kernel = ReleaseKernels.read(output_path)

        print_mock.assert_any_call(f"wrote {output_path}")
        self.assertIsNotNone(kernel.launch_models)
        assert kernel.launch_models is not None
        self.assertEqual(kernel.launch_models.speed_distribution, ("maxwell_flux",))
        self.assertEqual(kernel.launch_models.angle_distribution, ("cosine_power",))
        np.testing.assert_allclose(kernel.j_emit, [[2.5]])

    def test_release_kernel_schema_and_inspect_report_launch_models(self) -> None:
        surface = make_surface()
        surface = SurfaceMesh.from_arrays(
            vertices=surface.vertices,
            faces=surface.faces,
            face_center=surface.face_center,
            face_area=surface.face_area,
            face_normal=surface.face_normal,
            illumination_flag=[1, 0],
        )
        field = make_field(surface=surface)
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernels.h5"
            summary_path = tmp_path / "release_summary.json"
            field.write(field_path)
            config_path.write_text(
                """
[dust]
size_bins = [1.0e-6]

[source_geometry]
max_sources = 2

[launch.default.speed]
distribution = "constant"
value = 0.01

[launch.default.angle]
distribution = "surface_normal"

[launch.illuminated.speed]
distribution = "maxwell_flux"
mean_speed = 0.20

[launch.illuminated.angle]
distribution = "cosine_power"
power = 1.0

[launch.shadow.speed]
distribution = "lognormal"
mean = 0.03
sigma_ln = 0.5

[launch.shadow.angle]
distribution = "cone"
direction_theta_rms_deg = 5.0

[launch.local_selector]
kind = "illumination_flag"
illuminated_values = [1]
shadow_values = [0]
""",
                encoding="utf-8",
            )
            build_simple_release_kernel(
                field_path=str(field_path),
                config_path=str(config_path),
                output_path=str(output_path),
            )
            validate_release_kernels_schema(output_path)
            summary = inspect_release_kernels(
                input_path=str(output_path),
                output_path=str(summary_path),
                field_path=str(field_path),
            )
            summary_written = summary_path.exists()

        self.assertEqual(summary["launch_model_count"], 3)
        self.assertEqual(summary["launch_model_selector"], "illumination_flag")
        self.assertEqual(summary["launch_models"]["name"], ["default", "illuminated", "shadow"])
        self.assertEqual(summary["launch_models"]["speed_distribution"][1], "maxwell_flux")
        self.assertEqual(summary["launch_models"]["angle_distribution"][1], "cosine_power")
        self.assertTrue(summary_written)

    def test_launch_model_histogram_offsets_are_per_model(self) -> None:
        field = make_field()
        _, launch_models = LaunchModelTable.from_config(
            {
                "default": {
                    "speed": {
                        "distribution": "histogram",
                        "bin_edges": [1.0, 2.0],
                        "pdf": [1.0],
                    },
                    "angle": {
                        "distribution": "histogram",
                        "theta_bin_edges": [0.0, 0.1],
                        "phi_bin_edges": [0.0, 1.0],
                        "pdf": [[1.0]],
                    },
                },
                "shadow": {
                    "speed": {
                        "distribution": "histogram",
                        "bin_edges": [10.0, 11.0],
                        "pdf": [1.0],
                    },
                    "angle": {
                        "distribution": "histogram",
                        "theta_bin_edges": [0.7, 0.8],
                        "phi_bin_edges": [2.0, 3.0],
                        "pdf": [[1.0]],
                    },
                },
            },
            surface=field.surface,
            face_id=np.array([0], dtype=np.int64),
            legacy_speed=0.0,
        )
        assert launch_models is not None

        self.assertEqual(int(launch_models.speed_histogram_start[1]), 1)
        self.assertEqual(int(launch_models.angle_histogram_start[1]), 1)
        shadow_speed = np.asarray(
            [launch_models.sample_speed(1, mass=1.0, rng=np.random.default_rng(seed)) for seed in range(20)]
        )
        shadow_direction = np.asarray(
            [
                launch_models.sample_direction(1, field.surface.face_normal[0], rng=np.random.default_rng(seed))
                for seed in range(20)
            ]
        )
        shadow_theta = np.arccos(np.clip(shadow_direction @ field.surface.face_normal[0], -1.0, 1.0))
        self.assertGreaterEqual(float(shadow_speed.min()), 10.0)
        self.assertLessEqual(float(shadow_speed.max()), 11.0)
        self.assertGreaterEqual(float(shadow_theta.min()), 0.7)
        self.assertLessEqual(float(shadow_theta.max()), 0.8)
        kernel = ReleaseKernels.from_arrays(
            face_id=[0],
            source_position=field.surface.face_center[[0]],
            source_normal=field.surface.face_normal[[0]],
            source_area=field.surface.face_area[[0]],
            size_bin=[0],
            j_emit=np.array([[1.0]]),
            launch_height=np.array([[0.1]]),
            radius=[1.0e-6],
            launch_model_id=np.array([1], dtype=np.int64),
            launch_models=launch_models,
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "release_kernels.h5"
            kernel.write(path)
            validate_release_kernels_schema(path)
            loaded = ReleaseKernels.read(path)
        assert loaded.launch_models is not None
        self.assertEqual(int(loaded.launch_models.speed_histogram_start[1]), 1)
        self.assertEqual(int(loaded.launch_models.angle_histogram_start[1]), 1)

    def test_build_release_kernel_reads_direction_histogram_config(self) -> None:
        field = make_field()
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernels.h5"
            field.write(field_path)
            config_path.write_text(
                """
[source_geometry]
max_sources = 1

[launch]
direction = "histogram"
direction_theta_bin_edges = [0.0, 0.05]
direction_phi_bin_edges = [0.0, 6.283185307179586]
direction_pdf = [[1.0]]
""",
                encoding="utf-8",
            )
            build_simple_release_kernel(
                field_path=str(field_path),
                config_path=str(config_path),
                output_path=str(output_path),
            )
            kernel = ReleaseKernels.read(output_path)

        self.assertEqual(kernel.direction.representation, "histogram")
        np.testing.assert_allclose(kernel.direction.values["theta_bin_edges"], [0.0, 0.05])
        np.testing.assert_allclose(kernel.direction.values["phi_bin_edges"], [0.0, 2.0 * np.pi])

    def test_build_release_kernel_rejects_stale_direction_histogram_keys(self) -> None:
        field = make_field()
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernels.h5"
            field.write(field_path)
            config_path.write_text(
                """
[launch]
direction = "histogram"
theta_bin_edges = [0.0, 0.05]
phi_bin_edges = [0.0, 6.283185307179586]
direction_pdf = [[1.0]]
""",
                encoding="utf-8",
            )

            with self.assertRaisesRegex(ValueError, "direction_theta_bin_edges"):
                build_simple_release_kernel(
                    field_path=str(field_path),
                    config_path=str(config_path),
                    output_path=str(output_path),
                )

    def test_radius_sampling_within_size_bin(self) -> None:
        field = make_field()
        kernel = ReleaseKernels.from_arrays(
            face_id=[0],
            source_position=field.surface.face_center[[0]],
            source_normal=field.surface.face_normal[[0]],
            source_area=field.surface.face_area[[0]],
            size_bin=[0],
            j_emit=np.array([[1.0]]),
            launch_height=np.array([[0.1]]),
            radius=[1.0e-6],
            radius_edges=[0.5e-6, 1.5e-6],
            radius_sampling="uniform",
            velocity=DistributionSpec.constant(0.0),
            charge=DistributionSpec.constant(0.0),
        )
        batch = kernel.sample_launches(
            n_particles=1000,
            rng=np.random.default_rng(456),
            dust_density=3000.0,
        )
        self.assertGreaterEqual(float(batch.radius.min()), 0.5e-6)
        self.assertLessEqual(float(batch.radius.max()), 1.5e-6)
        self.assertGreater(float(np.std(batch.radius)), 0.0)

    def test_python_sampling_uses_analytic_speed_and_angle_models(self) -> None:
        field = make_field()
        launch_model_id, launch_models = LaunchModelTable.from_config(
            {
                "default": {
                    "speed": {"distribution": "lognormal", "mean": 1.0, "sigma_ln": 0.25},
                    "angle": {"distribution": "cosine_power", "power": 4.0},
                }
            },
            surface=field.surface,
            face_id=np.array([0], dtype=np.int64),
            legacy_speed=0.0,
        )
        kernel = ReleaseKernels.from_arrays(
            face_id=[0],
            source_position=field.surface.face_center[[0]],
            source_normal=field.surface.face_normal[[0]],
            source_area=field.surface.face_area[[0]],
            size_bin=[0],
            j_emit=np.array([[1.0]]),
            launch_height=np.array([[0.1]]),
            radius=[1.0e-6],
            velocity=DistributionSpec.constant(10.0),
            charge=DistributionSpec.constant(0.0),
            launch_model_id=launch_model_id,
            launch_models=launch_models,
        )
        batch = kernel.sample_launches(
            n_particles=4000,
            rng=np.random.default_rng(987),
            dust_density=3000.0,
        )

        speed = np.linalg.norm(batch.velocity, axis=1)
        self.assertGreater(float(np.std(speed)), 0.1)
        self.assertGreater(float(np.mean(speed)), 0.9)
        self.assertLess(float(np.mean(speed)), 1.1)
        direction = batch.velocity / speed[:, None]
        cos_theta = np.sum(direction * field.surface.face_normal[0], axis=1)
        self.assertGreater(float(np.mean(cos_theta)), 0.78)
        self.assertLess(float(np.mean(cos_theta)), 0.88)

    def test_direction_histogram_samples_relative_to_surface_normal(self) -> None:
        field = make_field()
        kernel = ReleaseKernels.from_arrays(
            face_id=[0],
            source_position=field.surface.face_center[[0]],
            source_normal=field.surface.face_normal[[0]],
            source_area=field.surface.face_area[[0]],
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
            n_particles=200,
            rng=np.random.default_rng(321),
            dust_density=3000.0,
        )
        normals = field.surface.face_normal[batch.source_face]
        speed = np.linalg.norm(batch.velocity, axis=1)
        direction = batch.velocity / speed[:, None]
        cos_theta = np.sum(direction * normals, axis=1)
        self.assertTrue(np.all(cos_theta > np.cos(0.05)))
        self.assertGreater(float(np.max(np.linalg.norm(direction - normals, axis=1))), 0.0)

    def test_release_kernel_schema_validates_direction_distribution(self) -> None:
        kernel = ReleaseKernels.from_arrays(
            face_id=[0],
            source_position=[[0.0, 0.0, 0.0]],
            source_normal=[[0.0, 0.0, 1.0]],
            source_area=[1.0],
            size_bin=[0],
            j_emit=np.array([[1.0]]),
            radius=[1.0e-6],
            direction=DistributionSpec(representation="cone", values={}, attrs={"theta_rms": 0.1}),
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "release_kernels.h5"
            kernel.write(path)
            validate_release_kernels_schema(path)
            with h5py.File(path, "a") as handle:
                handle["representatives/direction"].attrs["theta_rms"] = -0.1
            with self.assertRaisesRegex(ValueError, "theta_rms"):
                validate_release_kernels_schema(path)
            kernel.write(path)
            with h5py.File(path, "a") as handle:
                handle["release/source_area"][...] = [-1.0]
            with self.assertRaisesRegex(ValueError, "source_area"):
                validate_release_kernels_schema(path)
            kernel = ReleaseKernels.from_arrays(
                face_id=[0],
                source_position=[[0.0, 0.0, 0.0]],
                source_normal=[[0.0, 0.0, 1.0]],
                source_area=[1.0],
                size_bin=[0],
                j_emit=np.array([[1.0]]),
                radius=[1.0e-6],
                direction=DistributionSpec(
                    representation="histogram",
                    values={
                        "theta_bin_edges": np.array([0.0, 0.2], dtype=np.float64),
                        "phi_bin_edges": np.array([0.0, 1.0], dtype=np.float64),
                        "pdf": np.array([[1.0]], dtype=np.float64),
                    },
                    attrs={},
                ),
            )
            kernel.write(path)
            with h5py.File(path, "a") as handle:
                handle["representatives/direction/theta_bin_edges"][...] = [0.2, 0.0]
            with self.assertRaisesRegex(ValueError, "strictly increasing"):
                validate_release_kernels_schema(path)
            kernel.write(path)
            with h5py.File(path, "a") as handle:
                handle["representatives/direction/pdf"][...] = [[-1.0]]
            with self.assertRaisesRegex(ValueError, "positive sum|non-negative"):
                validate_release_kernels_schema(path)


class CliRunTests(unittest.TestCase):
    def test_validation_cases_run(self) -> None:
        for name in [
            "release_sampling",
            "charging_equilibrium",
            "source_scaling",
            "beach_release_kernel",
            "prepare_pipeline",
            "hdf5_schema",
        ]:
            with self.subTest(name=name):
                VALIDATION_CASES[name]()


if __name__ == "__main__":
    unittest.main()
