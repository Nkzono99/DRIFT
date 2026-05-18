from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import h5py
import numpy as np

from drift import Drift
from drift.analysis import plot_surface_quantity
from drift.charging.equilibrium import EquilibriumChargingModel
from drift.charging.raycast_photoemission import PhotoelectronRaycastModel
from drift.cli import build_parser
from drift.cli.build_charging_table import build_charging_table
from drift.cli.build_beach_case_plan import build_beach_case_plan
from drift.cli.build_field_table import build_field_table
from drift.cli.build_finbound_table import build_finbound_table
from drift.cli.build_launch_table import build_launch_table
from drift.cli.build_surface_table import build_surface_table
from drift.cli.build_vdist_jobs import build_vdist_jobs, velocity_range_config_from_mapping
from drift.cli.build_vdist_runlist import build_vdist_runlist
from drift.cli.collect_vdist_currents import collect_vdist_currents
from drift.cli.convert_fortran_output import convert_fortran_output
from drift.cli.import_vdist_currents import import_vdist_currents
from drift.cli.inspect_charging_lut import inspect_charging_lut
from drift.cli.inspect_field import inspect_field
from drift.cli.inspect_release_kernel import inspect_release_kernel
from drift.cli.inspect_output import inspect_output
from drift.cli.inspect_prepare import inspect_prepare
from drift.cli.run_fortran_pipeline import prepare_fortran_run
from drift.cli.prepare import prepare_phase
from drift.cli.run import _force_options, run_simulation
from drift.cli.run_vdist_runlist import run_vdist_runlist
from drift.cli.inspect_beach import inspect_beach
from drift.cli.analyze import main as analyze_main
from drift.cli.build_release_kernel import build_simple_release_kernel
from drift.cli.validate import VALIDATION_CASES
from drift.io.charging_lut import ChargingLUT
from drift.io.charging_lut import EPSILON_0
from drift.io.beach_history import BeachChargeHistory
from drift.io.field_snapshot import FieldSnapshot
from drift.io.hdf5_schema import (
    validate_beach_charge_history_schema,
    validate_charging_lut_schema,
    validate_dust_output_schema,
    validate_field_snapshot_schema,
    validate_release_kernel_schema,
)
from drift.io.mpiemses import (
    import_plasma_toml_boundaries,
    import_plasma_toml_finbound_primitives,
    load_mpiemses_field_snapshot,
)
from drift.io.release_kernel import DistributionSpec, ReleaseKernel
from drift.launch.adhesion import AdhesionModel
from drift.surface.geometry import SurfaceMesh
from drift.surface.signed_distance import first_surface_intersection, nearest_surface_point, segment_triangle_intersection
from drift.trajectory.forces import (
    image_force_acceleration,
    ion_drag_acceleration,
    near_surface_acceleration,
    polarization_acceleration,
)
from drift.trajectory.integrator import STATUS_ESCAPED, STATUS_STUCK, STATUS_TERMINATED, TrajectoryRunConfig, run_particle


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
                    "prepare",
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
            (
                [
                    "run-fortran-pipeline",
                    "--config",
                    "drift.toml",
                    "--output",
                    "dust_output",
                    "--layout",
                    "split",
                ],
                "run-fortran-pipeline",
            ),
            (
                ["inspect-release-kernel", "--input", "release_kernel.h5", "--field", "field_snapshot.h5"],
                "inspect-release-kernel",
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
            (["analyze", "--input", "dust_output", "--output", "analysis"], "analyze"),
            (
                ["plot-surface", "--input", "dust_output", "--field", "field_snapshot.h5", "--output", "plot.png"],
                "plot-surface",
            ),
        ]
        for argv, command in cases:
            with self.subTest(command=command):
                self.assertEqual(parser.parse_args(argv).command, command)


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
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "field_snapshot.h5"
            field.write(path)
            loaded = FieldSnapshot.read(path)

        np.testing.assert_allclose(loaded.electric_field_at([0.25, -0.25, 0.5]), [1.0, 2.0, 3.0])
        np.testing.assert_allclose(loaded.magnetic_field_at([0.25, -0.25, 0.5]), [4.0, 5.0, 6.0])
        self.assertEqual(loaded.surface.nfaces, 2)
        np.testing.assert_allclose(loaded.space_charge_density, 4.0)
        np.testing.assert_allclose(loaded.accumulated_charge_density, 1.0)

    def test_electric_component_offsets(self) -> None:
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
        np.testing.assert_allclose(field.electric_field_at([0.5, 0.0, 0.0]), [10.0, 0.0, 0.0])
        np.testing.assert_allclose(field.electric_field_at([1.0, 0.0, 0.0]), [15.0, 0.0, 0.0])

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

    def test_build_field_table_samples_snapshot_interpolator(self) -> None:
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
            table_path = tmp_path / "field_table.csv"
            field.write(field_path)
            build_field_table(field_path=str(field_path), output_path=str(table_path))
            lines = table_path.read_text(encoding="utf-8").strip().splitlines()
        self.assertEqual(lines[0], "i,j,k,x,y,z,Ex,Ey,Ez")
        self.assertEqual(len(lines), 3)
        self.assertIn("1.0000000000000000e+01", lines[1])
        self.assertIn("1.5000000000000000e+01", lines[2])

    def test_build_surface_table_exports_triangles(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            table_path = Path(tmp) / "surface_table.csv"
            field_path = Path(tmp) / "field_snapshot.h5"
            field.write(field_path)
            build_surface_table(field_path=str(field_path), output_path=str(table_path))
            lines = table_path.read_text(encoding="utf-8").strip().splitlines()
        self.assertEqual(
            lines[0],
            "face_id,x0,y0,z0,x1,y1,z1,x2,y2,z2,area,nx,ny,nz,"
            "surface_phi,surface_charge_density,illumination_flag,solar_incidence_angle",
        )
        self.assertEqual(len(lines), 3)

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

    def test_import_vdist_currents_builds_charging_lut(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            currents_path = tmp_path / "vdist_currents.csv"
            lut_path = tmp_path / "charging_lut.h5"
            currents_path.write_text(
                "target_id,psi,j_e,j_i,tau_Q,psi_eq,statistical_error\n"
                "0,-1.0,-2.0,1.0,0.5,0.0,0.01\n"
                "0,0.0,-1.0,1.0,0.5,0.0,0.02\n"
                "0,1.0,0.0,1.0,0.5,0.0,0.03\n"
                "1,-1.0,-3.0,1.0,1.5,0.5,0.04\n"
                "1,0.0,-2.0,1.0,1.5,0.5,0.05\n"
                "1,1.0,-1.0,1.0,1.5,0.5,0.06\n",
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
        self.assertTrue(summary_written)
        np.testing.assert_allclose(lut.psi_grid, [-1.0, 0.0, 1.0])
        np.testing.assert_allclose(lut.electron_current_density[1], [-3.0, -2.0, -1.0])
        np.testing.assert_allclose(lut.tau_q, [0.5, 1.5])
        np.testing.assert_allclose(lut.psi_eq, [0.0, 0.5])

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
            first_input = tmp_path / "vdist_work" / "job_000000" / "input.json"
            first_payload = json.loads(first_input.read_text(encoding="utf-8"))
        self.assertEqual(rows[0], "job_id,target_kind,target_id,input_json,output_csv,workdir,command")
        self.assertIn("--target 0", rows[1])
        self.assertEqual(first_payload["target"]["target_kind"], "surface")
        self.assertEqual(first_payload["psi_grid"], [-1.0, 0.0, 1.0])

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
            payload = json.loads((tmp_path / "vdist_work" / "job_000000" / "input.json").read_text(encoding="utf-8"))

        species = payload["target"]["velocity_range"]["species"][0]
        expected_speed_max = np.sqrt(19.0) * 1.1 + 1.0
        self.assertEqual(species["name"], "test_ion")
        self.assertEqual(species["reference_phi"], 10.0)
        self.assertEqual(species["target_phi"], 0.0)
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
                psi_grid=[-1.0, 0.0],
            )
            for job_id in range(2):
                current_path = tmp_path / "vdist_work" / f"job_{job_id:06d}" / "currents.csv"
                current_path.write_text(
                    "psi,j_e,j_i,tau_Q,psi_eq\n"
                    f"-1.0,{-2.0 - job_id},1.0,0.5,0.0\n"
                    f"0.0,{-1.0 - job_id},1.0,0.5,0.0\n",
                    encoding="utf-8",
                )
            collect_vdist_currents(runlist_path=str(runlist_path), output_path=str(currents_path))
            import_vdist_currents(input_path=str(currents_path), output_path=str(lut_path))
            collected_text = currents_path.read_text(encoding="utf-8")
            lut = ChargingLUT.read(lut_path)
        self.assertIn("node,job_id,target_kind,target_id,psi,j_e,j_i", collected_text)
        self.assertEqual(lut.node_count, 2)
        np.testing.assert_allclose(lut.electron_current_density[1], [-3.0, -2.0])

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

    def test_prepare_fortran_run_builds_bridge_tables(self) -> None:
        field = make_field(surface=make_surface())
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
            plasma_toml = tmp_path / "plasma.toml"
            config_path = tmp_path / "drift.toml"
            output_path = tmp_path / "drift_h5"
            staging_path = tmp_path / "stage"
            field.write(field_path)
            make_zero_charge_lut(field).write(lut_path)
            kernel.write(release_path)
            plasma_toml.write_text(
                """
[tmgrid]
nx = 2
ny = 2
nz = 2

[ptcond]
boundary_type = "flat-surface"
zssurf = 0.0
""",
                encoding="utf-8",
            )
            config_path.write_text(
                """
[run]
n_particles = 2
random_seed = 7

[time]
dt = 1.0e-3
max_steps = 1

[output]
directory = "raw_from_config"

[fields]
field_snapshot = "field_snapshot.h5"
plasma_toml = "plasma.toml"

[charging]
charging_lut = "charging_lut.h5"

[source]
release_kernel = "release_kernel.h5"

[dust]
density = 3000.0
""",
                encoding="utf-8",
            )
            prepared = prepare_fortran_run(
                config_path=str(config_path),
                output_path=str(output_path),
                staging_directory=str(staging_path),
            )
            prepared_text = prepared.config_path.read_text(encoding="utf-8")
            self.assertTrue((staging_path / "field_table.csv").exists())
            self.assertTrue((staging_path / "finbound_table.csv").exists())
            self.assertTrue((staging_path / "surface_table.csv").exists())
            self.assertTrue((staging_path / "launch_table.csv").exists())
            self.assertTrue((staging_path / "charging_table.csv").exists())
            self.assertEqual(prepared.raw_output_directory, tmp_path / "raw_from_config")
            self.assertEqual(prepared.hdf5_output, output_path.resolve())
            self.assertIn("Generated by drift run-fortran-pipeline", prepared_text)
            self.assertIn("field_table", prepared_text)
            self.assertIn("finbound_table", prepared_text)
            self.assertIn("surface_table", prepared_text)
            self.assertIn("launch_table", prepared_text)
            self.assertIn("charging_table", prepared_text)

    def test_prepare_phase_writes_manifest_and_bridge_tables(self) -> None:
        field = make_field(surface=make_surface())
        lut = make_zero_charge_lut(field)
        kernel = ReleaseKernel.from_arrays(
            face_id=[0, 1],
            size_bin=[0],
            j_emit=np.ones((2, 1), dtype=np.float64),
            launch_height=np.full((2, 1), 1.0e-5, dtype=np.float64),
            radius=[1.0e-6],
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            lut_path = tmp_path / "charging_lut.h5"
            release_path = tmp_path / "release_kernel.h5"
            plasma_toml = tmp_path / "plasma.toml"
            config_path = tmp_path / "drift.toml"
            output_path = tmp_path / "prepare"
            field.write(field_path)
            lut.write(lut_path)
            kernel.write(release_path)
            plasma_toml.write_text(
                """
[tmgrid]
nx = 2
ny = 2
nz = 2

[ptcond]
boundary_type = "flat-surface"
zssurf = 0.0
""",
                encoding="utf-8",
            )
            config_path.write_text("[run]\nn_particles = 8\n", encoding="utf-8")
            manifest = prepare_phase(
                config_path=str(config_path),
                output_directory=str(output_path),
                field_path=str(field_path),
                plasma_toml=str(plasma_toml),
                charging_lut_path=str(lut_path),
                release_kernel_path=str(release_path),
                execute=True,
                n_particles=8,
            )
            self.assertTrue((output_path / "prepare_manifest.json").exists())
            self.assertTrue((output_path / "field_table.csv").exists())
            self.assertTrue((output_path / "finbound_table.csv").exists())
            self.assertTrue((output_path / "surface_table.csv").exists())
            self.assertTrue((output_path / "launch_table.csv").exists())
            self.assertTrue((output_path / "charging_table.csv").exists())
            self.assertEqual(manifest["steps"][-1]["status"], "done")
            self.assertIn("build_finbound_table", [step["name"] for step in manifest["steps"]])
            self.assertIn("build_launch_table", [step["name"] for step in manifest["steps"]])
            summary_path = tmp_path / "prepare_summary.json"
            summary = inspect_prepare(
                input_path=str(output_path / "prepare_manifest.json"),
                output_path=str(summary_path),
            )
            self.assertEqual(summary["status_counts"]["done"], len(manifest["steps"]))
            self.assertTrue(summary["outputs"]["field_table"]["exists"])
            self.assertTrue(summary["outputs"]["finbound_table"]["exists"])
            self.assertTrue(summary_path.exists())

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
n_particles = 8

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
            self.assertTrue((output_path / "vdist_jobs.csv").exists())
            self.assertTrue((output_path / "vdist_runlist.csv").exists())
            self.assertTrue((output_path / "vdist_work" / "job_000000" / "input.json").exists())
            first_payload = json.loads(
                (output_path / "vdist_work" / "job_000000" / "input.json").read_text(encoding="utf-8")
            )
            steps = {step["name"]: step["status"] for step in manifest["steps"]}
            self.assertEqual(steps["build_vdist_jobs"], "done")
            self.assertEqual(steps["build_vdist_runlist"], "done")
            self.assertEqual(steps["build_charging_lut_with_vdist_solver"], "pending_external")
            self.assertEqual(first_payload["target"]["velocity_range"]["species"][0]["name"], "test")

    def test_prepare_phase_can_run_vdist_chain(self) -> None:
        field = make_field(surface=make_surface())
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "drift.toml"
            output_path = tmp_path / "prepare"
            writer_path = tmp_path / "write_currents.py"
            field.write(field_path)
            config_path.write_text("[run]\nn_particles = 8\n", encoding="utf-8")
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
            lut = ChargingLUT.read(output_path / "charging_lut.h5")
            steps = {step["name"]: step["status"] for step in manifest["steps"]}
            self.assertTrue((output_path / "vdist_execution.csv").exists())
            self.assertTrue((output_path / "vdist_currents.csv").exists())
            self.assertEqual(lut.node_count, field.surface.nfaces)
            self.assertEqual(steps["run_vdist_runlist"], "done")
            self.assertEqual(steps["collect_vdist_currents"], "done")
            self.assertEqual(steps["import_vdist_currents"], "done")
            self.assertNotIn("build_charging_lut_with_vdist_solver", steps)
            self.assertEqual(manifest["inputs"]["charging_lut"], str(output_path / "charging_lut.h5"))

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
n_particles = 8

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
            )
            plan = (output_path / "beach_case_plan.csv").read_text(encoding="utf-8").strip().splitlines()
            assignment = (output_path / "release_kernel_assignment.csv").read_text(
                encoding="utf-8"
            ).strip().splitlines()
            steps = {step["name"]: step["status"] for step in manifest["steps"]}

        self.assertEqual(len(plan), 2)
        self.assertEqual(len(assignment), field.surface.nfaces + 1)
        self.assertEqual(steps["build_beach_case_plan"], "done")
        self.assertIn("beach_case_plan", manifest["outputs"])
        self.assertIn("release_kernel_assignment", manifest["outputs"])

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
            prepare_assignment_rows = (prepare_output / "release_kernel_assignment.csv").read_text(
                encoding="utf-8"
            ).strip().splitlines()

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
            drift_config_path.write_text("[run]\nn_particles = 4\n", encoding="utf-8")
            release_config_path.write_text(
                """
[dust]
size_bins = [1.0e-6]
density = 3000.0

[source]
J0 = 1.0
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
                n_particles=4,
            )
            grid_lut = ChargingLUT.read(output_path / "charging_lut.h5")
            surface_lut = ChargingLUT.read(output_path / "surface_charging_lut.h5")
            kernel = ReleaseKernel.read(output_path / "release_kernel.h5")
            charging_table = (output_path / "charging_table.csv").read_text(encoding="utf-8")
            steps = {step["name"]: step["status"] for step in manifest["steps"]}

        self.assertEqual(grid_lut.node_count, int(np.prod(field.shape)))
        self.assertEqual(surface_lut.node_count, field.surface.nfaces)
        self.assertEqual(steps["import_grid_vdist_currents"], "done")
        self.assertEqual(steps["import_surface_vdist_currents"], "done")
        self.assertEqual(manifest["inputs"]["charging_lut"], str(output_path / "charging_lut.h5"))
        self.assertEqual(manifest["inputs"]["surface_charging_lut"], str(output_path / "surface_charging_lut.h5"))
        self.assertIn("Q_eq_release", kernel.diagnostics)
        self.assertGreater(float(kernel.diagnostics["Q_eq_release"][0, 0]), 0.0)
        self.assertIn("0.0000000000000000e+00", charging_table)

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
            drift_config_path.write_text("[run]\nn_particles = 4\n", encoding="utf-8")
            release_config_path.write_text(
                """
[dust]
size_bins = [1.0e-6]
density = 3000.0

[source]
J0 = 1.0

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
                n_particles=4,
            )
            self.assertTrue((output_path / "release_kernel.h5").exists())
            self.assertTrue((output_path / "launch_table.csv").exists())
            self.assertTrue((output_path / "charging_table.csv").exists())
            steps = {step["name"]: step["status"] for step in manifest["steps"]}
            self.assertEqual(steps["build_release_kernel_from_beach"], "done")

    def test_hdf5_schema_validates_field_charging_lut_and_release_kernel(self) -> None:
        field = make_field(surface=make_surface())
        lut = make_zero_charge_lut(field)
        kernel = ReleaseKernel.from_arrays(
            face_id=[0, 1],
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
            release_path = tmp_path / "release_kernel.h5"
            broken_path = tmp_path / "broken_field_snapshot.h5"
            field.write(field_path)
            lut.write(lut_path)
            kernel.write(release_path)
            with h5py.File(broken_path, "w") as handle:
                handle.create_group("grid").create_dataset("x", data=[0.0])

            validate_field_snapshot_schema(field_path)
            validate_charging_lut_schema(lut_path)
            validate_release_kernel_schema(release_path)
            assert_product_metadata(self, field_path, "drift.field_snapshot", "field_snapshot.h5")
            assert_product_metadata(self, lut_path, "drift.charging_lut", "charging_lut.h5")
            assert_product_metadata(self, release_path, "drift.release_kernel", "release_kernel.h5")
            with h5py.File(field_path, "r") as handle:
                self.assertEqual(_decode_h5_attr(handle["grid/x"].attrs["unit"]), "m")
                self.assertEqual(_decode_h5_attr(handle["grid/Ex"].attrs["unit"]), "V/m")
            with h5py.File(lut_path, "r") as handle:
                self.assertEqual(_decode_h5_attr(handle["charging_lut/psi_grid"].attrs["unit"]), "V")
            with h5py.File(release_path, "r") as handle:
                self.assertEqual(_decode_h5_attr(handle["release/J_emit"].attrs["unit"]), "1/(m^2 s)")
            with self.assertRaisesRegex(ValueError, "attr"):
                validate_field_snapshot_schema(broken_path)


class MpiemsesImportTests(unittest.TestCase):
    def test_import_plasma_toml_objects_when_no_finbound_boundaries(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            plasma_toml = tmp_path / "plasma.toml"
            plasma_toml.write_text(
                """
[ptcond.object_groups.probe]
geotype = 3
bdyradius = 2.0

[ptcond]
boundary_type = "none"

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
[tmgrid]
nx = 2
ny = 2
nz = 2

[system]
field_boundary_mode = [0, 0, 1]
particle_boundary_mode = [0, 0, 2]
potential_boundary_mode = [0, 0, 1]

[ptcond]
boundary_type = "flat-surface"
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

        self.assertEqual(field.shape, (3, 3, 3))
        self.assertEqual(field.surface.nfaces, 2)
        np.testing.assert_allclose(field.electric_x_offset, [0.5, 0.0, 0.0])
        np.testing.assert_allclose(field.electric_y_offset, [0.0, 0.5, 0.0])
        np.testing.assert_allclose(field.electric_z_offset, [0.0, 0.0, 0.5])
        np.testing.assert_array_equal(field.periodic_axes, [1, 1, 0])
        np.testing.assert_array_equal(field.field_boundary_mode, [0, 0, 1])
        np.testing.assert_array_equal(field.particle_boundary_mode, [0, 0, 2])
        np.testing.assert_allclose(field.electric_field_at([1.0, 1.0, 1.0]), [1.0, 2.0, 3.0])
        np.testing.assert_allclose(field.accumulated_charge_density, 2.0)
        np.testing.assert_allclose(field.space_charge_density, 3.0)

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

[ptcond]
zssurf = 3.0
xlrechole = [4.0, 0.0]
xurechole = [6.0, 0.0]
ylrechole = [4.0, 0.0]
yurechole = [6.0, 0.0]
zlrechole = [0.0, 1.0]

[[ptcond.boundaries]]
type = "rectangle-hole"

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

    def test_build_finbound_table_keeps_emses_grid_primitives(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            plasma_toml = tmp_path / "plasma.toml"
            table_path = tmp_path / "finbound_table.csv"
            plasma_toml.write_text(
                """
[tmgrid]
nx = 10
ny = 10
nz = 10

[ptcond]
zssurf = 3.0
xlrechole = [4.0, 0.0]
xurechole = [6.0, 0.0]
ylrechole = [4.0, 0.0]
yurechole = [6.0, 0.0]
zlrechole = [0.0, 1.0]

[[ptcond.boundaries]]
type = "cylinder-hole"
""",
                encoding="utf-8",
            )

            primitives = import_plasma_toml_finbound_primitives(plasma_toml)
            count = build_finbound_table(plasma_toml=str(plasma_toml), output_path=str(table_path))
            table_text = table_path.read_text(encoding="utf-8")

        self.assertEqual(count, len(primitives))
        self.assertEqual([primitive.kind for primitive in primitives], ["plane_circle_hole_z", "cylinder_z", "circle_z"])
        self.assertIn("primitive_id,type,tag,p0", table_text)
        self.assertIn("cylinder_z", table_text)
        np.testing.assert_allclose(primitives[1].params[:5], [5.0, 5.0, 1.0, 1.0, 2.0])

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

    def test_explicit_raycast_photoelectron_charge_increment(self) -> None:
        field = make_field()
        lut = make_zero_charge_lut(field)
        model = EquilibriumChargingModel(
            lut=lut,
            field=field,
            use_photoemission=False,
            raycast_photoemission=PhotoelectronRaycastModel(
                current_density=2.0,
                sun_direction=np.array([0.0, 0.0, 1.0], dtype=np.float64),
            ),
        )
        result = run_particle(
            particle_id=0,
            position=np.array([0.0, 0.0, 1.0]),
            velocity=np.zeros(3, dtype=np.float64),
            initial_charge=0.0,
            radius=1.0,
            mass=1.0,
            weight=1.0,
            source_face=0,
            size_bin=0,
            field=field,
            charging_model=model,
            config=TrajectoryRunConfig(
                dt=0.5,
                max_steps=1,
                max_time=0.5,
                gravity=np.zeros(3, dtype=np.float64),
                charging_mode="explicit",
                explicit_photoelectron_charging=True,
            ),
        )
        self.assertAlmostEqual(result.charge[0], 0.0)
        self.assertAlmostEqual(result.charge[-1], np.pi)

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


class TrajectoryForceTests(unittest.TestCase):
    def test_nearest_surface_point_finds_triangle_projection(self) -> None:
        surface = make_surface()
        proximity = nearest_surface_point(surface, np.array([0.25, -0.25, 0.5], dtype=np.float64))
        self.assertIsNotNone(proximity)
        assert proximity is not None
        np.testing.assert_allclose(proximity.position, [0.25, -0.25, 0.0])
        np.testing.assert_allclose(proximity.vector, [0.0, 0.0, 0.5])
        self.assertAlmostEqual(proximity.distance, 0.5)

    def test_image_force_acceleration_attracts_charge_to_surface(self) -> None:
        surface = make_surface()
        charge = 2.0
        mass = 4.0
        acceleration = image_force_acceleration(
            surface=surface,
            position=np.array([0.0, 0.0, 0.5], dtype=np.float64),
            charge=charge,
            mass=mass,
        )

        expected_z = -(charge**2) / (16.0 * np.pi * EPSILON_0 * 0.5**2 * mass)
        np.testing.assert_allclose(acceleration, [0.0, 0.0, expected_z], rtol=1.0e-12, atol=0.0)

    def test_polarization_acceleration_uses_electric_energy_gradient(self) -> None:
        x = np.linspace(0.0, 2.0, 5)
        y = np.array([0.0])
        z = np.array([0.0])
        electric_x = x[:, None, None]
        field = FieldSnapshot.from_arrays(
            x=x,
            y=y,
            z=z,
            phi=np.zeros((5, 1, 1), dtype=np.float64),
            electric_x=electric_x,
            electric_y=np.zeros((5, 1, 1), dtype=np.float64),
            electric_z=np.zeros((5, 1, 1), dtype=np.float64),
            surface=SurfaceMesh.empty(),
        )

        acceleration = polarization_acceleration(
            field=field,
            position=np.array([1.0, 0.0, 0.0], dtype=np.float64),
            radius=2.0,
            mass=4.0,
            step=0.25,
        )

        expected = 2.0 * np.pi * EPSILON_0 * 2.0**3 * 2.0 / 4.0
        np.testing.assert_allclose(acceleration, [expected, 0.0, 0.0], rtol=1.0e-12, atol=0.0)

    def test_ion_drag_acceleration_uses_background_ion_momentum_flux(self) -> None:
        acceleration = ion_drag_acceleration(
            particle_velocity=np.array([1.0, 0.0, 0.0], dtype=np.float64),
            radius=2.0,
            mass=5.0,
            ion_velocity=np.array([4.0, 0.0, 0.0], dtype=np.float64),
            ion_density=3.0,
            ion_mass=7.0,
            coefficient=0.5,
            thermal_speed=4.0,
        )

        expected_x = 0.5 * np.pi * 2.0**2 * 3.0 * 7.0 * 5.0 * 3.0 / 5.0
        np.testing.assert_allclose(acceleration, [expected_x, 0.0, 0.0], rtol=1.0e-12, atol=0.0)

    def test_near_surface_acceleration_uses_local_charged_plane(self) -> None:
        surface = make_charged_surface(surface_charge_density=2.0 * EPSILON_0)
        acceleration = near_surface_acceleration(
            surface=surface,
            position=np.array([0.0, 0.0, 0.5], dtype=np.float64),
            charge=3.0,
            mass=6.0,
            debye_length=1.0,
        )

        expected_z = 0.5 * np.exp(-0.5)
        np.testing.assert_allclose(acceleration, [0.0, 0.0, expected_z], rtol=1.0e-12, atol=0.0)

    def test_trajectory_can_disable_electrostatic_force(self) -> None:
        field = make_field(electric=(10.0, 0.0, 0.0), surface=SurfaceMesh.empty())
        lut = make_zero_charge_lut(field)
        model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
        result = run_particle(
            particle_id=0,
            position=np.array([0.0, 0.0, 1.0], dtype=np.float64),
            velocity=np.zeros(3, dtype=np.float64),
            initial_charge=1.0,
            radius=1.0e-6,
            mass=1.0,
            weight=1.0,
            source_face=-1,
            size_bin=0,
            field=field,
            charging_model=model,
            config=TrajectoryRunConfig(
                dt=0.1,
                max_steps=1,
                max_time=0.1,
                gravity=np.zeros(3, dtype=np.float64),
                charging_mode="explicit",
                electrostatic=False,
            ),
        )

        np.testing.assert_allclose(result.velocity[-1], [0.0, 0.0, 0.0])
        np.testing.assert_allclose(result.position[-1], [0.0, 0.0, 1.0])

    def test_trajectory_includes_lorentz_magnetic_force(self) -> None:
        field = make_field(surface=SurfaceMesh.empty())
        lut = make_zero_charge_lut(field)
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

        np.testing.assert_allclose(result.position[-1], [dt, -0.5 * dt * dt, 0.0])
        np.testing.assert_allclose(result.velocity[-1], [1.0 - 0.5 * dt * dt, -dt, 0.0])

    def test_trajectory_image_force_moves_particle_toward_surface(self) -> None:
        field = make_field(surface=make_surface())
        lut = make_zero_charge_lut(field)
        model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
        result = run_particle(
            particle_id=0,
            position=np.array([0.0, 0.0, 1.0], dtype=np.float64),
            velocity=np.zeros(3, dtype=np.float64),
            initial_charge=1.0e-6,
            radius=1.0e-6,
            mass=1.0,
            weight=1.0,
            source_face=-1,
            size_bin=0,
            field=field,
            charging_model=model,
            config=TrajectoryRunConfig(
                dt=0.1,
                max_steps=1,
                max_time=0.1,
                gravity=np.zeros(3, dtype=np.float64),
                charging_mode="explicit",
                electrostatic=False,
                image_force=True,
            ),
        )

        self.assertLess(float(result.velocity[-1, 2]), 0.0)
        self.assertLess(float(result.position[-1, 2]), 1.0)

    def test_trajectory_ion_drag_moves_particle_with_ion_flow(self) -> None:
        field = make_field(surface=SurfaceMesh.empty())
        lut = make_zero_charge_lut(field)
        model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
        result = run_particle(
            particle_id=0,
            position=np.array([0.0, 0.0, 1.0], dtype=np.float64),
            velocity=np.zeros(3, dtype=np.float64),
            initial_charge=0.0,
            radius=1.0,
            mass=1.0,
            weight=1.0,
            source_face=-1,
            size_bin=0,
            field=field,
            charging_model=model,
            config=TrajectoryRunConfig(
                dt=0.1,
                max_steps=1,
                max_time=0.1,
                gravity=np.zeros(3, dtype=np.float64),
                charging_mode="explicit",
                electrostatic=False,
                ion_drag=True,
                ion_drag_density=1.0,
                ion_drag_ion_mass=1.0,
                ion_drag_velocity=np.array([1.0, 0.0, 0.0], dtype=np.float64),
            ),
        )

        self.assertGreater(float(result.velocity[-1, 0]), 0.0)
        self.assertGreater(float(result.position[-1, 0]), 0.0)

    def test_trajectory_near_surface_correction_moves_charged_particle_from_surface(self) -> None:
        field = make_field(surface=make_charged_surface(surface_charge_density=2.0 * EPSILON_0))
        lut = make_zero_charge_lut(field)
        model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
        result = run_particle(
            particle_id=0,
            position=np.array([0.0, 0.0, 0.5], dtype=np.float64),
            velocity=np.zeros(3, dtype=np.float64),
            initial_charge=1.0,
            radius=1.0e-6,
            mass=1.0,
            weight=1.0,
            source_face=-1,
            size_bin=0,
            field=field,
            charging_model=model,
            config=TrajectoryRunConfig(
                dt=0.1,
                max_steps=1,
                max_time=0.1,
                gravity=np.zeros(3, dtype=np.float64),
                charging_mode="explicit",
                electrostatic=False,
                near_surface=True,
                near_surface_debye_length=1.0,
            ),
        )

        self.assertGreater(float(result.velocity[-1, 2]), 0.0)
        self.assertGreater(float(result.position[-1, 2]), 0.5)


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

    def test_reads_beach_output_directory_csv_without_beach_api(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / "summary.txt").write_text(
                "\n".join(
                    [
                        "mesh_nelem=2",
                        "processed_particles=4",
                        "absorbed=4",
                        "escaped=0",
                        "batches=2",
                        "last_rel_change=1.0e-6",
                    ]
                ),
                encoding="utf-8",
            )
            (out / "charges.csv").write_text(
                "elem_idx,charge_C\n1,1.0e-16\n2,2.0e-16\n",
                encoding="utf-8",
            )
            (out / "mesh_triangles.csv").write_text(
                "elem_idx,v0x,v0y,v0z,v1x,v1y,v1z,v2x,v2y,v2z,charge_C,mesh_id\n"
                "1,0.0,0.0,-1.0,1.0,0.0,-1.0,0.0,1.0,-1.0,1.0e-16,10\n"
                "2,0.0,0.0,0.0,1.0,0.0,0.0,0.0,1.0,0.0,2.0e-16,20\n",
                encoding="utf-8",
            )
            (out / "mesh_sources.csv").write_text(
                "mesh_id,source_kind,template_kind,elem_count\n"
                "10,template,plane,1\n"
                "20,template,sphere,1\n",
                encoding="utf-8",
            )
            (out / "mesh_potential.csv").write_text(
                "elem_idx,potential_V\n"
                "1,1.5\n"
                "2,-2.5\n",
                encoding="utf-8",
            )
            (out / "charge_history.csv").write_text(
                "batch,processed_particles,rel_change,elem_idx,charge_C\n"
                "1,2,1.0e-1,1,1.0e-16\n"
                "1,2,1.0e-1,2,2.0e-16\n"
                "2,4,1.0e-6,1,2.0e-16\n"
                "2,4,1.0e-6,2,4.0e-16\n",
                encoding="utf-8",
            )
            with mock.patch.dict("sys.modules", {"beach": None}):
                history = BeachChargeHistory.read(out)

        np.testing.assert_allclose(history.time, [1.0, 2.0])
        np.testing.assert_allclose(history.target_charge(object_id=20), [2.0e-16, 4.0e-16])
        np.testing.assert_allclose(history.target_charge(object_name="template:sphere:20"), [2.0e-16, 4.0e-16])
        np.testing.assert_allclose(history.phi_mesh, [[1.5, -2.5], [1.5, -2.5]])
        self.assertEqual(history.node_position.shape, (6, 3))
        self.assertEqual(history.element_connectivity.shape, (2, 3))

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
            q_mesh=np.array([[1.0e-16, 2.0e-16], [3.0e-16, 4.0e-16]], dtype=np.float64),
            phi_mesh=np.zeros((2, 2), dtype=np.float64),
            object_name=object_names,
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
target_object_name = "top_particle"
launch_height_factor = 10.0

[dust]
size_bins = [1.0e-6]

[source]
J0 = 1.0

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
            kernel = ReleaseKernel.read(output_path)
        np.testing.assert_allclose(kernel.diagnostics["Q_target"], [2.0e-16, 4.0e-16])
        self.assertIn("F_adh_mean", kernel.diagnostics)
        self.assertIn("W_adh_mean", kernel.diagnostics)
        self.assertIn("W_elec_time", kernel.diagnostics)
        self.assertIn("Q_crit_mean", kernel.diagnostics)
        self.assertIn("t_charge_mean", kernel.diagnostics)
        self.assertIn("launch_probability", kernel.diagnostics)
        self.assertEqual(kernel.diagnostics["W_adh_mean"].shape, (2, 1))
        self.assertEqual(kernel.diagnostics["W_elec_time"].shape, (2, 1))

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
            output_path = tmp_path / "release_kernel.h5"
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
J0 = 1.0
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
            kernel = ReleaseKernel.read(output_path)

        self.assertIn("Q_eq_release", kernel.diagnostics)
        self.assertIn("release_allowed_by_charging_lut", kernel.diagnostics)
        self.assertGreater(float(kernel.diagnostics["Q_eq_release"][0, 0]), 0.0)
        np.testing.assert_array_equal(kernel.diagnostics["release_allowed_by_charging_lut"], [[1.0], [0.0]])
        np.testing.assert_allclose(kernel.j_emit, [[1.0], [0.0]])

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
            output_path = tmp_path / "release_kernel.h5"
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
J0 = 2.0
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
            kernel = ReleaseKernel.read(output_path)

        self.assertIn("J_emit_charging_weight", kernel.diagnostics)
        self.assertIn("v0_samples", kernel.diagnostics)
        self.assertIn("release_sample_weight", kernel.diagnostics)
        self.assertGreater(float(np.sum(kernel.diagnostics["release_sample_weight"])), 0.0)
        self.assertGreater(float(np.sum(kernel.diagnostics["v0_samples"])), 0.0)
        np.testing.assert_allclose(
            kernel.j_emit,
            2.0 * kernel.diagnostics["J_emit_charging_weight"],
        )
        self.assertIn(kernel.velocity.representation, {"constant", "histogram"})
        if kernel.velocity.representation == "histogram":
            self.assertGreater(float(np.sum(kernel.velocity.values["pdf"])), 0.0)
        else:
            self.assertGreater(float(kernel.velocity.values["value"]), 0.0)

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
        surface = make_surface()
        surface = SurfaceMesh.from_arrays(
            vertices=surface.vertices,
            faces=surface.faces,
            face_center=surface.face_center,
            face_area=[1.0, 2.0],
            face_normal=surface.face_normal,
        )
        field = make_field(surface=surface)
        kernel = ReleaseKernel.from_arrays(
            face_id=[0, 1],
            size_bin=[0],
            j_emit=np.array([[1.0], [1.0]]),
            radius=[1.0e-6],
            radius_edges=[0.5e-6, 1.5e-6],
            radius_sampling="log_uniform",
            diagnostics={"Q_target": np.array([1.0, 2.0], dtype=np.float64)},
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "release_kernel.h5"
            field_path = Path(tmp) / "field_snapshot.h5"
            summary_path = Path(tmp) / "release_summary.json"
            field.write(field_path)
            kernel.write(path)
            summary = inspect_release_kernel(input_path=str(path), output_path=str(summary_path), field_path=str(field_path))
            summary_written = summary_path.exists()
            loaded = ReleaseKernel.read(path)
        np.testing.assert_allclose(loaded.diagnostics["Q_target"], [1.0, 2.0])
        np.testing.assert_allclose(loaded.radius_edges, [0.5e-6, 1.5e-6])
        self.assertEqual(loaded.radius_sampling, "log_uniform")
        self.assertEqual(summary["face_count"], 2)
        self.assertEqual(summary["size_bin_count"], 1)
        self.assertEqual(summary["total_source_strength_density"], 2.0)
        self.assertEqual(summary["total_source_strength"], 3.0)
        self.assertIn("Q_target", summary["diagnostic_names"])
        self.assertTrue(summary_written)

    def test_build_release_kernel_reads_launch_distributions(self) -> None:
        field = make_field()
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            config_path = tmp_path / "release.toml"
            output_path = tmp_path / "release_kernel.h5"
            field.write(field_path)
            config_path.write_text(
                """
[dust]
size_bins = [1.0e-6]

[source]
J0 = 1.0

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
            kernel = ReleaseKernel.read(output_path)

        self.assertEqual(kernel.velocity.representation, "histogram")
        np.testing.assert_allclose(kernel.velocity.values["bin_edges"], [1.0, 2.0, 3.0])
        self.assertEqual(kernel.charge.representation, "normal")
        self.assertEqual(float(kernel.charge.attrs["mean"]), 1.0e-15)
        self.assertEqual(kernel.direction.representation, "cone")
        self.assertAlmostEqual(float(kernel.direction.attrs["theta_rms"]), np.deg2rad(5.0))

    def test_radius_sampling_within_size_bin(self) -> None:
        field = make_field()
        kernel = ReleaseKernel.from_arrays(
            face_id=[0],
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
            field,
            n_particles=1000,
            rng=np.random.default_rng(456),
            dust_density=3000.0,
        )
        self.assertGreaterEqual(float(batch.radius.min()), 0.5e-6)
        self.assertLessEqual(float(batch.radius.max()), 1.5e-6)
        self.assertGreater(float(np.std(batch.radius)), 0.0)

    def test_build_launch_table_from_release_kernel(self) -> None:
        field = make_field()
        kernel = ReleaseKernel.from_arrays(
            face_id=[0],
            size_bin=[0],
            j_emit=np.array([[2.0]]),
            launch_height=np.array([[0.1]]),
            radius=[1.0e-6],
            velocity=DistributionSpec.constant(0.0),
            charge=DistributionSpec.constant(1.0e-15),
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            kernel_path = tmp_path / "release_kernel.h5"
            config_path = tmp_path / "drift.toml"
            output_path = tmp_path / "launch_table.csv"
            field.write(field_path)
            kernel.write(kernel_path)
            config_path.write_text(
                """
[run]
n_particles = 4
random_seed = 123

[dust]
density = 3000.0

[source]
J0 = 2.0
""",
                encoding="utf-8",
            )
            build_launch_table(
                field_path=str(field_path),
                release_kernel_path=str(kernel_path),
                config_path=str(config_path),
                output_path=str(output_path),
            )
            lines = output_path.read_text(encoding="utf-8").strip().splitlines()
        self.assertEqual(lines[0], "x,y,z,vx,vy,vz,radius,mass,charge,weight_rate,source_face,size_bin")
        self.assertEqual(len(lines), 5)
        first = lines[1].split(",")
        self.assertEqual(int(first[-2]), 0)
        self.assertEqual(int(first[-1]), 0)
        self.assertGreater(float(first[9]), 0.0)

    def test_build_charging_table_from_lut(self) -> None:
        field = make_field()
        lut = ChargingLUT.from_arrays(
            psi_grid=[-1.0, 0.0, 1.0],
            j_e=np.tile([-1.0, 0.0, 1.0], (int(np.prod(field.shape)), 1)),
            j_i=np.zeros((int(np.prod(field.shape)), 3), dtype=np.float64),
            tau_q=np.full((int(np.prod(field.shape)), 1), 2.5, dtype=np.float64),
        )
        kernel = ReleaseKernel.from_arrays(
            face_id=[0],
            size_bin=[0],
            j_emit=np.array([[1.0]]),
            radius=[1.0e-6],
            velocity=DistributionSpec.constant(0.0),
            charge=DistributionSpec.constant(0.0),
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_snapshot.h5"
            lut_path = tmp_path / "charging_lut.h5"
            kernel_path = tmp_path / "release_kernel.h5"
            output_path = tmp_path / "charging_table.csv"
            field.write(field_path)
            lut.write(lut_path)
            kernel.write(kernel_path)
            build_charging_table(
                field_path=str(field_path),
                charging_lut_path=str(lut_path),
                release_kernel_path=str(kernel_path),
                output_path=str(output_path),
            )
            lines = output_path.read_text(encoding="utf-8").strip().splitlines()
        self.assertEqual(lines[0], "node,i,j,k,x,y,z,size_bin,radius,Q_eq,psi_eq,tau_Q")
        self.assertEqual(len(lines), int(np.prod(field.shape)) + 1)
        self.assertIn("2.5000000000000000e+00", lines[1])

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
        assert result.impact is not None
        self.assertIn(result.impact.face, {0, 1})

    def test_surface_detection_substep_catches_curved_path(self) -> None:
        field = make_field()
        lut = make_zero_charge_lut(field)
        model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
        common = {
            "particle_id": 0,
            "position": np.array([0.0, 0.0, 1.0]),
            "velocity": np.array([1.0, 0.0, -4.0]),
            "initial_charge": 0.0,
            "radius": 1.0e-6,
            "mass": 1.0,
            "weight": 1.0,
            "source_face": -1,
            "size_bin": 0,
            "field": field,
            "charging_model": model,
        }

        default_result = run_particle(
            **common,
            config=TrajectoryRunConfig(
                dt=1.0,
                max_steps=1,
                max_time=1.0,
                gravity=np.array([0.0, 0.0, 8.0]),
            ),
        )
        self.assertEqual(default_result.status, STATUS_TERMINATED)

        substep_result = run_particle(
            **common,
            config=TrajectoryRunConfig(
                dt=1.0,
                max_steps=1,
                max_time=1.0,
                gravity=np.array([0.0, 0.0, 8.0]),
                surface_detection_substep=0.25,
            ),
        )
        self.assertEqual(substep_result.status, STATUS_STUCK)
        self.assertIsNotNone(substep_result.impact)
        assert substep_result.impact is not None
        self.assertAlmostEqual(float(substep_result.time[-1]), 0.5)
        self.assertAlmostEqual(float(substep_result.impact.position[2]), 0.0)

    def test_particle_sticks_on_mpiemses_finbound_grid_surface(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            plasma_toml = Path(tmp) / "plasma.toml"
            plasma_toml.write_text(
                """
[tmgrid]
nx = 10
ny = 10
nz = 10

[ptcond]
zssurf = 3.0
xlrechole = [4.0, 0.0]
xurechole = [6.0, 0.0]
ylrechole = [4.0, 0.0]
yurechole = [6.0, 0.0]
zlrechole = [0.0, 1.0]

[[ptcond.boundaries]]
type = "rectangle-hole"
""",
                encoding="utf-8",
            )
            surface = import_plasma_toml_boundaries(plasma_toml).surface

        axis = np.linspace(0.0, 10.0, 11)
        shape = (axis.size, axis.size, axis.size)
        field = FieldSnapshot.from_arrays(
            x=axis,
            y=axis,
            z=axis,
            phi=np.zeros(shape, dtype=np.float64),
            electric_x=np.zeros(shape, dtype=np.float64),
            electric_y=np.zeros(shape, dtype=np.float64),
            electric_z=np.zeros(shape, dtype=np.float64),
            surface=surface,
        )
        lut = make_zero_charge_lut(field)
        model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)

        result = run_particle(
            particle_id=0,
            position=np.array([2.0, 5.0, 4.0]),
            velocity=np.array([0.0, 0.0, -2.0]),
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
                gravity=np.array([0.0, 0.0, 0.0]),
            ),
        )

        self.assertEqual(result.status, STATUS_STUCK)
        self.assertIsNotNone(result.impact)
        assert result.impact is not None
        self.assertAlmostEqual(float(result.impact.position[2]), 3.0)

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


class TrajectoryBoundaryTests(unittest.TestCase):
    def test_periodic_axis_wraps_instead_of_escaping(self) -> None:
        base = make_field(surface=SurfaceMesh.empty())
        field = FieldSnapshot.from_arrays(
            x=base.x,
            y=base.y,
            z=base.z,
            phi=base.phi,
            electric_x=base.electric_x,
            electric_y=base.electric_y,
            electric_z=base.electric_z,
            surface=base.surface,
            periodic_axes=[1, 0, 0],
        )
        lut = make_zero_charge_lut(field)
        model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
        result = run_particle(
            particle_id=0,
            position=np.array([0.9, 0.0, 1.0]),
            velocity=np.array([1.0, 0.0, 0.0]),
            initial_charge=0.0,
            radius=1.0e-6,
            mass=1.0,
            weight=1.0,
            source_face=-1,
            size_bin=0,
            field=field,
            charging_model=model,
            config=TrajectoryRunConfig(
                dt=0.3,
                max_steps=1,
                max_time=0.3,
                gravity=np.zeros(3, dtype=np.float64),
            ),
        )
        self.assertEqual(result.status, STATUS_TERMINATED)
        np.testing.assert_allclose(result.position[-1], [-0.8, 0.0, 1.0])

    def test_nonperiodic_axis_still_escapes(self) -> None:
        field = make_field(surface=SurfaceMesh.empty())
        lut = make_zero_charge_lut(field)
        model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
        result = run_particle(
            particle_id=0,
            position=np.array([0.0, 0.0, 1.9]),
            velocity=np.array([0.0, 0.0, 1.0]),
            initial_charge=0.0,
            radius=1.0e-6,
            mass=1.0,
            weight=1.0,
            source_face=-1,
            size_bin=0,
            field=field,
            charging_model=model,
            config=TrajectoryRunConfig(
                dt=0.2,
                max_steps=1,
                max_time=0.2,
                gravity=np.zeros(3, dtype=np.float64),
            ),
        )
        self.assertEqual(result.status, STATUS_ESCAPED)
        self.assertGreater(float(result.position[-1, 2]), 2.0)


class CliRunTests(unittest.TestCase):
    def test_run_parses_ion_drag_force_options(self) -> None:
        options = _force_options(
            {
                "forces": {"ion_drag": True},
                "ion_drag": {
                    "ion_density": 3.0,
                    "ion_velocity": [1.0, 2.0, 3.0],
                    "ion_mass_amu": 2.0,
                    "coefficient": 0.5,
                    "thermal_speed": 4.0,
                },
            }
        )

        self.assertTrue(options["ion_drag"])
        self.assertAlmostEqual(options["ion_drag_density"], 3.0)
        np.testing.assert_allclose(options["ion_drag_velocity"], [1.0, 2.0, 3.0])
        self.assertAlmostEqual(options["ion_drag_ion_mass"], 2.0 * 1.66053906660e-27)
        self.assertAlmostEqual(options["ion_drag_coefficient"], 0.5)
        self.assertAlmostEqual(options["ion_drag_thermal_speed"], 4.0)

    def test_run_parses_near_surface_force_options(self) -> None:
        options = _force_options(
            {
                "forces": {"near_surface": True},
                "near_surface": {
                    "debye_length": 0.25,
                    "cutoff_distance": 0.5,
                    "factor": 2.0,
                },
            }
        )

        self.assertTrue(options["near_surface"])
        self.assertAlmostEqual(options["near_surface_debye_length"], 0.25)
        self.assertAlmostEqual(options["near_surface_cutoff_distance"], 0.5)
        self.assertAlmostEqual(options["near_surface_factor"], 2.0)

    def test_run_rejects_near_surface_without_length_scale(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            config_path = Path(tmp) / "drift.toml"
            config_path.write_text(
                """
[forces]
near_surface = true
""",
                encoding="utf-8",
            )

            with self.assertRaisesRegex(ValueError, r"near_surface"):
                run_simulation(
                    field_path=str(Path(tmp) / "missing_field.h5"),
                    charging_lut_path=str(Path(tmp) / "missing_lut.h5"),
                    release_kernel_path=str(Path(tmp) / "missing_release.h5"),
                    config_path=str(config_path),
                    output_path=str(Path(tmp) / "dust_output.h5"),
                )

    def test_run_rejects_noncanonical_hdf5_input(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            field_path = tmp_path / "field_without_metadata.h5"
            config_path = tmp_path / "drift.toml"
            with h5py.File(field_path, "w"):
                pass
            config_path.write_text("", encoding="utf-8")

            with self.assertRaisesRegex(ValueError, "/ attr .* is required"):
                run_simulation(
                    field_path=str(field_path),
                    charging_lut_path=str(tmp_path / "missing_charging_lut.h5"),
                    release_kernel_path=str(tmp_path / "missing_release_kernel.h5"),
                    config_path=str(config_path),
                    output_path=str(tmp_path / "dust_output.h5"),
                )

    def test_run_writes_spec_groups(self) -> None:
        field = make_field()
        lut = make_zero_charge_lut(field)
        kernel = ReleaseKernel.from_arrays(
            face_id=[0],
            size_bin=[0],
            j_emit=np.array([[1.0]]),
            launch_height=np.array([[0.5]]),
            radius=[1.0e-6],
            velocity=DistributionSpec.constant(5.0),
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
gravity = false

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
            validate_dust_output_schema(output_path)
            assert_product_metadata(self, output_path, "drift.dust_output", "dust_output.h5")
            with h5py.File(output_path, "r") as handle:
                for group in [
                    "particles",
                    "trajectory",
                    "surface_accumulation",
                    "dust_density",
                    "dust_flux",
                    "dust_charge_flux",
                    "dust_volume_flux",
                    "diagnostics",
                ]:
                    self.assertIn(group, handle)
                self.assertEqual(handle["particles/particle_id"].shape, (3,))
                self.assertIn("impact_flux", handle["surface_accumulation"])
                self.assertIn("impact_charge", handle["surface_accumulation"])
                self.assertIn("generated_flux", handle["surface_accumulation"])
                self.assertIn("generated_volume", handle["surface_accumulation"])
                self.assertIn("rho_q", handle["dust_density"])
                self.assertIn("solid_volume_fraction", handle["dust_density"])
                self.assertIn("Jx", handle["dust_charge_flux"])
                self.assertIn("Vx", handle["dust_volume_flux"])
                self.assertIn("escape_boundary_count", handle["diagnostics"])
                self.assertGreater(float(handle["diagnostics/escape_boundary_count"][5]), 0.0)
                self.assertGreater(float(handle["dust_density/n_d"][:].sum()), 0.0)
                self.assertEqual(_decode_h5_attr(handle["trajectory/x"].attrs["unit"]), "m")
                self.assertEqual(_decode_h5_attr(handle["dust_flux/Gamma_x"].attrs["unit"]), "1/(m^2 s)")
                self.assertEqual(_decode_h5_attr(handle["surface_accumulation/generated_count"].attrs["unit"]), "1/s")
            result = Drift(output_path)
            self.assertEqual(result.particles()["particle_id"].shape, (3,))
            self.assertIn("total_escape_rate", result.diagnostics())
            self.assertGreater(result.flux_totals()["dust_density/n_d"], 0.0)
            self.assertGreater(result.escape_boundaries()["count"][5], 0.0)
            self.assertEqual(result.trajectory(particle_index=0)["x"].ndim, 1)
            self.assertEqual(result.source_to_sink(nonzero=True).dtype.names, ("source_face", "sink_face", "count"))
            self.assertIn("generated_count", result.generated_surface(nonzero=True).dtype.names)
            self.assertIn("impact_count", result.impact_surface(nonzero=True).dtype.names)
            self.assertGreater(result.surface_totals()["generated_count"], 0.0)
            scaling_rows = result.source_scaling([0.5, 2.0])
            self.assertEqual(scaling_rows.dtype.names, ("scale", "quantity", "value", "scaling"))
            self.assertIn("diagnostics/total_emission_rate", set(scaling_rows["quantity"]))
            self.assertIn("surface_accumulation/generated_count", set(scaling_rows["quantity"]))
            output_summary_path = tmp_path / "dust_summary.json"
            output_summary = inspect_output(
                input_path=str(output_path),
                output_path=str(output_summary_path),
                source_scales=[2.0],
            )
            self.assertEqual(output_summary["layout"], "combined")
            self.assertEqual(output_summary["particle_count"], 3)
            self.assertIn("dust_density/n_d", output_summary["flux_totals"])
            self.assertIn("generated_count", output_summary["surface_totals"])
            self.assertIn("source_scaling", output_summary)
            self.assertTrue(output_summary_path.exists())
            if importlib.util.find_spec("matplotlib") is not None:
                plot_path = tmp_path / "generated_count.png"
                plot_surface_quantity(
                    output_path=output_path,
                    field_path=field_path,
                    quantity="generated_count",
                    image_path=plot_path,
                )
                self.assertGreater(plot_path.stat().st_size, 0)
            analysis_path = tmp_path / "analysis"
            analyze_main(
                SimpleNamespace(
                    input=str(output_path),
                    field=str(field_path),
                    output=str(analysis_path),
                    source_scale=[0.5, 2.0],
                )
            )
            self.assertTrue((analysis_path / "summary.txt").exists())
            for name in [
                "escape_boundaries.csv",
                "flux_totals.csv",
                "generated_surface.csv",
                "impact_surface.csv",
                "source_to_sink.csv",
                "source_scaling.csv",
            ]:
                self.assertTrue((analysis_path / name).exists(), name)
            self.assertIn("quantity,total", (analysis_path / "flux_totals.csv").read_text(encoding="utf-8"))
            generated_surface = (analysis_path / "generated_surface.csv").read_text(encoding="utf-8")
            self.assertIn("face_id,x,y,z,area,nx,ny,nz,size_bin", generated_surface)
            scaling = (analysis_path / "source_scaling.csv").read_text(encoding="utf-8")
            self.assertIn("scale,quantity,value,scaling", scaling)
            self.assertIn("diagnostics/total_emission_rate", scaling)
            self.assertIn("flux/dust_density/n_d", scaling)
            self.assertIn("surface_accumulation/generated_count", scaling)

            with h5py.File(output_path, "a") as handle:
                del handle["particles/status"]
                string_dtype = h5py.string_dtype(encoding="utf-8")
                handle["particles"].create_dataset(
                    "status",
                    data=np.asarray(["active", "impacted", "failed"], dtype=object),
                    dtype=string_dtype,
                )
            validate_dust_output_schema(output_path)

            with h5py.File(output_path, "a") as handle:
                del handle["particles/status"]
                string_dtype = h5py.string_dtype(encoding="utf-8")
                handle["particles"].create_dataset(
                    "status",
                    data=np.asarray(["active", "invalid_status", "failed"], dtype=object),
                    dtype=string_dtype,
                )
            with self.assertRaisesRegex(ValueError, "/particles/status"):
                validate_dust_output_schema(output_path)

    def test_validation_cases_run(self) -> None:
        for name in [
            "ballistic_gravity",
            "uniform_field",
            "uniform_magnetic_field",
            "release_sampling",
            "surface_collision",
            "charging_equilibrium",
            "charge_relaxation",
            "polarization_force",
            "image_force",
            "ion_drag_force",
            "near_surface_correction",
            "source_scaling",
            "flux_conservation",
            "accumulation_map",
            "beach_release_kernel",
            "prepare_pipeline",
            "fortran_pipeline_bridge",
            "hdf5_schema",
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
            validate_dust_output_schema(output_dir)
            for name in [
                "dust_trajectories.h5",
                "dust_flux.h5",
                "accumulation_map.h5",
                "drift_diagnostics.h5",
            ]:
                self.assertTrue((output_dir / name).exists(), name)
            assert_product_metadata(self, output_dir / "dust_trajectories.h5", "drift.dust_output", "dust_trajectories.h5")
            assert_product_metadata(self, output_dir / "dust_flux.h5", "drift.dust_output", "dust_flux.h5")
            assert_product_metadata(self, output_dir / "accumulation_map.h5", "drift.dust_output", "accumulation_map.h5")
            assert_product_metadata(self, output_dir / "drift_diagnostics.h5", "drift.dust_output", "drift_diagnostics.h5")
            with h5py.File(output_dir / "drift_diagnostics.h5", "r") as handle:
                self.assertIn("total_emission_rate", handle["diagnostics"])
                self.assertIn("escape_boundary_count", handle["diagnostics"])
            with h5py.File(output_dir / "dust_flux.h5", "r") as handle:
                self.assertIn("dust_charge_flux", handle)
                self.assertIn("dust_volume_flux", handle)
            with h5py.File(output_dir / "accumulation_map.h5", "r") as handle:
                self.assertIn("generated_count", handle["surface_accumulation"])
                self.assertIn("generated_volume", handle["surface_accumulation"])
            analysis_path = tmp_path / "split_analysis"
            analyze_main(SimpleNamespace(input=str(output_dir), field=None, output=str(analysis_path)))
            self.assertTrue((analysis_path / "summary.txt").exists())
            self.assertTrue((analysis_path / "flux_totals.csv").exists())
            self.assertTrue((analysis_path / "generated_surface.csv").exists())

    def test_convert_fortran_output_writes_split_hdf5(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            source = tmp_path / "fortran"
            output = tmp_path / "converted"
            source.mkdir()
            (source / "dust_trajectories.csv").write_text(
                "\n".join(
                    [
                        "particle_id,step,t,x,y,z,vx,vy,vz,Q,psi,cell_id,weight,radius,mass,source_time,source_face,size_bin,status",
                        "1,0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,2.0,5.0,4,3.0,1.0e-6,4.0,0.25,7,2,0",
                        "1,1,1.0,1.0,0.0,0.0,1.0,0.0,0.0,2.0,6.0,5,3.0,1.0e-6,4.0,0.25,7,2,1",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            (source / "dust_flux.csv").write_text(
                "i,j,k,size_bin,n_d,rho_q,solid_volume_fraction,Gamma_x,Gamma_y,Gamma_z,Jx,Jy,Jz,Vx,Vy,Vz\n"
                "1,1,1,2,1.0,2.0,3.0,4.0,5.0,6.0,7.0,8.0,9.0,10.0,11.0,12.0\n",
                encoding="utf-8",
            )
            (source / "generated_dust.csv").write_text(
                "source_face,size_bin,generated_count,generated_flux,generated_charge,"
                "generated_charge_flux,generated_volume,generated_volume_flux\n"
                "7,2,3.0,3.0,6.0,6.0,9.0,9.0\n",
                encoding="utf-8",
            )
            (source / "accumulation_map.csv").write_text(
                "face_id,size_bin,face_name,impact_count,impact_flux,impact_charge,impact_charge_flux,"
                "impact_volume,impact_volume_flux,sticking_count,sticking_flux,sticking_charge,"
                "sticking_charge_flux,sticking_volume,sticking_volume_flux,"
                "mean_impact_velocity,mean_impact_charge\n"
                "0,2,x_min,3.0,3.0,6.0,6.0,9.0,9.0,3.0,3.0,6.0,6.0,9.0,9.0,4.0,2.0\n",
                encoding="utf-8",
            )
            (source / "source_to_sink_matrix.csv").write_text(
                "source_face,sink_face,count\n"
                "7,0,3.0\n",
                encoding="utf-8",
            )
            (source / "drift_diagnostics.txt").write_text(
                "total_emission_rate=3.0\n"
                "total_escape_rate=3.0\n"
                "escape_boundary_count=x_min,x_max,y_min,y_max,z_min,z_max,3.0,0,0,0,0,0,\n",
                encoding="utf-8",
            )
            convert_fortran_output(input_directory=str(source), output_path=str(output), layout="split")
            validate_dust_output_schema(output)
            assert_product_metadata(self, output / "dust_trajectories.h5", "drift.dust_output", "dust_trajectories.h5")
            assert_product_metadata(self, output / "dust_flux.h5", "drift.dust_output", "dust_flux.h5")
            with h5py.File(output / "dust_trajectories.h5", "r") as handle:
                self.assertEqual(handle["particles/source_face"][0], 7)
                self.assertEqual(float(handle["particles/source_time"][0]), 0.25)
                self.assertEqual(handle["trajectory/record_count"][0], 2)
                self.assertEqual(float(handle["trajectory/psi"][0, 1]), 6.0)
                self.assertEqual(int(handle["trajectory/cell_id"][0, 1]), 5)
            with h5py.File(output / "dust_flux.h5", "r") as handle:
                self.assertEqual(handle["dust_volume_flux/Vx"].shape, (1, 1, 1, 3))
                self.assertEqual(float(handle["dust_volume_flux/Vx"][0, 0, 0, 2]), 10.0)
            with h5py.File(output / "accumulation_map.h5", "r") as handle:
                self.assertEqual(handle["surface_accumulation/generated_count"].shape, (8, 3))
                self.assertEqual(handle["surface_accumulation/impact_count"].shape, (1, 3))
                self.assertEqual(float(handle["surface_accumulation/impact_count"][0, 2]), 3.0)
                self.assertEqual(float(handle["surface_accumulation/mean_impact_velocity"][0, 2]), 4.0)
                self.assertEqual(float(handle["surface_accumulation/mean_impact_charge"][0, 2]), 2.0)
                self.assertEqual(handle["surface_accumulation/source_to_sink_matrix"].shape, (8, 1))
                self.assertEqual(float(handle["surface_accumulation/source_to_sink_matrix"][7, 0]), 3.0)
            with h5py.File(output / "drift_diagnostics.h5", "r") as handle:
                names = [_decode_h5_attr(value) for value in handle["diagnostics/escape_boundary_name"][()]]
                self.assertEqual(names[-1], "unknown")
                self.assertEqual(handle["diagnostics/escape_boundary_count"].shape, (7,))
                self.assertEqual(float(handle["diagnostics/escape_boundary_count"][0]), 3.0)
                self.assertEqual(float(handle["diagnostics/escape_boundary_count"][6]), 0.0)

    def test_convert_fortran_output_aggregates_rank_directories(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            source = tmp_path / "fortran_mpi"
            output = tmp_path / "converted"
            for rank, weight in [(0, 1.0), (1, 2.0)]:
                rank_dir = source / f"rank_{rank:06d}"
                rank_dir.mkdir(parents=True)
                particle_id = rank + 1
                rank_dir.joinpath("dust_trajectories.csv").write_text(
                    "particle_id,step,t,x,y,z,vx,vy,vz,Q,psi,cell_id,weight,radius,mass,source_time,source_face,size_bin,status\n"
                    f"{particle_id},0,0.0,{rank}.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0,{weight},1.0e-6,1.0,{rank}.0,{rank},0,0\n",
                    encoding="utf-8",
                )
                rank_dir.joinpath("dust_flux.csv").write_text(
                    "i,j,k,size_bin,n_d,rho_q,solid_volume_fraction,Gamma_x,Gamma_y,Gamma_z,Jx,Jy,Jz,Vx,Vy,Vz\n"
                    f"1,1,1,0,{weight},0.0,0.0,{weight},0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0\n",
                    encoding="utf-8",
                )
                rank_dir.joinpath("generated_dust.csv").write_text(
                    "source_face,size_bin,generated_count,generated_flux,generated_charge,"
                    "generated_charge_flux,generated_volume,generated_volume_flux\n"
                    f"{rank},0,{weight},{weight},0.0,0.0,0.0,0.0\n",
                    encoding="utf-8",
                )
                rank_dir.joinpath("accumulation_map.csv").write_text(
                    "face_id,size_bin,face_name,impact_count,impact_flux,impact_charge,impact_charge_flux,"
                    "impact_volume,impact_volume_flux,sticking_count,sticking_flux,sticking_charge,"
                    "sticking_charge_flux,sticking_volume,sticking_volume_flux,"
                    "mean_impact_velocity,mean_impact_charge\n"
                    f"{rank},0,surface_{rank},{weight},{weight},0.0,0.0,0.0,0.0,{weight},{weight},0.0,0.0,0.0,0.0,0.0,0.0\n",
                    encoding="utf-8",
                )
                rank_dir.joinpath("source_to_sink_matrix.csv").write_text(
                    "source_face,sink_face,count\n"
                    f"{rank},{rank},{weight}\n",
                    encoding="utf-8",
                )
                rank_dir.joinpath("drift_diagnostics.txt").write_text(
                    f"total_emission_rate={weight}\n"
                    "total_impact_rate=0.0\n"
                    "total_escape_rate=0.0\n"
                    "active_rate=0.0\n"
                    "particle_conservation_error=0.0\n"
                    f"mean_charge={10.0 + 10.0 * rank}\n"
                    f"mean_velocity={2.0 + rank}\n",
                    encoding="utf-8",
                )

            convert_fortran_output(input_directory=str(source), output_path=str(output), layout="split")
            validate_dust_output_schema(output)
            result = Drift(output)
            self.assertEqual(result.particles()["particle_id"].shape, (2,))
            self.assertEqual(float(result.flux("dust_density", "n_d")[0, 0, 0, 0]), 3.0)
            self.assertEqual(float(result.surface_accumulation("generated_count")[1, 0]), 2.0)
            self.assertAlmostEqual(float(result.diagnostics()["mean_charge"]), 50.0 / 3.0)
            with h5py.File(output / "dust_trajectories.h5", "r") as handle:
                self.assertEqual(handle["particles/particle_id"].shape, (2,))
                self.assertEqual(float(handle["particles/source_time"][1]), 1.0)
            with h5py.File(output / "dust_flux.h5", "r") as handle:
                self.assertEqual(float(handle["dust_density/n_d"][0, 0, 0, 0]), 3.0)
            with h5py.File(output / "accumulation_map.h5", "r") as handle:
                self.assertEqual(float(handle["surface_accumulation/generated_count"][1, 0]), 2.0)
                self.assertEqual(float(handle["surface_accumulation/source_to_sink_matrix"][1, 1]), 2.0)
            with h5py.File(output / "drift_diagnostics.h5", "r") as handle:
                self.assertEqual(float(handle["diagnostics/total_emission_rate"][()]), 3.0)
                self.assertAlmostEqual(float(handle["diagnostics/mean_charge"][()]), 50.0 / 3.0)
                self.assertAlmostEqual(float(handle["diagnostics/mean_velocity"][()]), 8.0 / 3.0)


if __name__ == "__main__":
    unittest.main()
