"""Batch math/planning needs no vdsolverf; real round trips are optional."""
import contextlib
import importlib.util
import io
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from drift.cli.import_mpiemses import _update_drift_config
from drift.io.charging_lut import ChargingLUT
from drift.io.emses_units import EmsesUnitSystem
from drift.io.field_snapshot import FieldSnapshot
from drift.prepare.oml_species import resolve_oml_species
from drift.prepare.plasma_species import MaxwellSpecies, resolve_plasma_species
from drift.prepare.state import read_json, write_json
from drift.prepare.state_workflow import Workflow, render_status
from drift.prepare.vdist.batch_plan import (VelocityBoxProvider, emses_targets, split_batches,
                                            surface_positions, thermal_boxes)
from drift.prepare.vdist.batch_workflow import accumulate_result, backend, collect_batches
from drift.prepare.vdist.dependency import vdist_module
from drift.prepare.vdist.species import resolve_vdist_species
from drift.prepare.workflow_jobs import jobs_for_steps, register_job


class BatchLogicTests(unittest.TestCase):
    def species(self, **kwargs):
        return replace(MaxwellSpecies("electron", 0, -2., 4., 3., np.sqrt(2.) * 5., 2., "domain", 7.), **kwargs)

    def test_shared_species_keeps_oml_resolver(self):
        self.assertIs(resolve_oml_species, resolve_plasma_species)
        from test_level1 import field_fixture
        mapping = {"species_mode": "manual", "species": [dict(name="e", charge=-1., mass=2., density=4., thermal_speed=3.)]}
        self.assertEqual(resolve_oml_species(mapping, None, field_fixture()),
                         resolve_plasma_species(mapping, None, field_fixture()))

    def test_tier_one_energy_and_sigma(self):
        row = self.species()
        phi = np.array([7., 2., 12.])
        actual = thermal_boxes(row, phi, coverage_sigma=5., margin_fraction=.2, margin_speed=1.)
        expected = np.sqrt(np.maximum(0., 27.**2 + 2. * -2. * (7. - phi) / 4.)) * 1.2 + 1.
        np.testing.assert_allclose(actual, np.column_stack([-expected, expected] * 3))
        self.assertAlmostEqual(row.thermal_sigma, 5.)

    def test_energy_cutoff_and_margin(self):
        actual = thermal_boxes(self.species(drift_speed=0.), [-1.e6], coverage_sigma=0., margin_speed=2.)
        np.testing.assert_array_equal(actual, [[-2., 2.] * 3])
        for value in (-1., float("nan")):
            with self.assertRaises(ValueError):
                thermal_boxes(self.species(), [0.], coverage_sigma=value)

    def test_manual_provider_and_range_source(self):
        from test_level1 import field_fixture
        row = self.species(charge=1.)
        mapping = dict(mode="manual", species=[dict(name="electron", species_index=0, charge=1., mass=4.,
                                                    speed_quantile=5., margin_fraction=0., margin_speed=0.)])
        boxes, sources = VelocityBoxProvider(mapping, field_fixture()).boxes(row, [0., 0.])
        self.assertEqual(sources, ["manual", "manual"])
        self.assertEqual(boxes.shape, (2, 6))
        _, sources = VelocityBoxProvider({"mode": "autorange"}, field_fixture()).boxes(row, [0.])
        self.assertEqual(sources, ["autorange_fallback"])

    def test_surface_offset_and_units(self):
        field = SimpleNamespace(surface=SimpleNamespace(face_center=np.array([[1., 2., 3.], [0., 0., 0.]]),
                    face_normal=np.array([[0., 0., 1.], [1., 0., 0.]])))
        positions = surface_positions(field, [0, 1], .5, 4.)
        np.testing.assert_array_equal(positions, [[1., 2., 5.], [2., 0., 0.]])
        targets = emses_targets(positions, np.array([[-10., 10.] * 3] * 2), SimpleNamespace(length=4., velocity=5.))
        np.testing.assert_array_equal(targets[:, :3], positions / 4.)
        np.testing.assert_array_equal(targets[:, 3:], [[-2., 2.] * 3] * 2)

    def test_split_batches(self):
        self.assertEqual([(s.start, s.stop) for s in split_batches(9, 4)], [(0, 4), (4, 8), (8, 9)])
        self.assertEqual(split_batches(0, 4), [])
        for value in (0, -1, 1.5, True):
            with self.assertRaises(ValueError):
                split_batches(9, value)

    def test_qn_flux_scaling_sign_status_error(self):
        je, ji, errors = (np.zeros((3, 2)) for _ in range(3))
        status = np.zeros((3, 2), dtype=np.int32)
        result = SimpleNamespace(flux=np.array([[1., 2.], [3., 4.]]), flux_error=np.ones((2, 2)) * .5,
                                 status=np.array([2, 1]))
        accumulate_result(je, ji, errors, status, [0, 2], result, charge=-2., density=3., velocity_scale=5.)
        accumulate_result(je, ji, errors, status, [0, 2], result, charge=4., density=2., velocity_scale=5.)
        np.testing.assert_array_equal(je[[0, 2]], -30. * result.flux)
        np.testing.assert_array_equal(ji[[0, 2]], 40. * result.flux)
        np.testing.assert_array_equal(np.sqrt(errors[[0, 2]]), 25.)
        np.testing.assert_array_equal(status[:, 0], [2, 0, 1])
        np.testing.assert_array_equal(je[1], 0.)

    def test_result_validation(self):
        arrays = [np.zeros((1, 2)) for _ in range(3)] + [np.zeros((1, 2), dtype=np.int32)]
        bad = SimpleNamespace(flux=np.array([[np.nan, 0.]]), flux_error=np.zeros((1, 2)), status=np.array([0]))
        with self.assertRaisesRegex(ValueError, "finite"):
            accumulate_result(*arrays, [0], bad, charge=-1., density=1., velocity_scale=1.)

    def test_collect_fake_results_into_dense_lut_with_photoemission(self):
        from test_level1 import field_fixture
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            field = root / "field.h5"
            field_fixture().write(field)
            output = root / "charging.h5"
            ids, psi = [0, 1], [-1., 0., 1.]
            records = [dict(job_dir=str(root / str(s)), target_ids=ids, species=dict(charge=q, density=n))
                       for s, q, n in [(0, -2., 3.), (1, 4., 2.)]]
            write_json(root / "prepare/vdist/grid/batches.json", dict(target_ids=ids, psi_grid_si=psi,
                       potential_scale=2., velocity_scale=5., batches=records))
            result = SimpleNamespace(flux=np.ones((2, 3)), flux_error=np.ones((2, 3)) * .5,
                                     status=np.array([2, 1]), psi_grid=np.array(psi) / 2.)
            api = SimpleNamespace(read_batch_results=lambda path: result)
            workflow = SimpleNamespace(root=root, field=field, plasma=None, lut=lambda kind: output,
                config={"oml": {"dust_photoemission": "uniform"}, "photoemission": {"current_density": 2.}})
            with patch("drift.prepare.vdist.batch_workflow.vdist_module", return_value=api):
                collect_batches(workflow, SimpleNamespace(target="grid"))
            lut = ChargingLUT.read(output)
            self.assertEqual(lut.node_count, 12)
            np.testing.assert_allclose(lut.electron_current_density, -30.)
            np.testing.assert_allclose(lut.ion_current_density, 40.)
            np.testing.assert_allclose(lut.statistical_error, 25.)
            np.testing.assert_allclose(lut.photoelectron_current_density[:, :2], 2.)
            self.assertTrue(np.all(lut.photoelectron_current_density[:, 2] < 2.))
            np.testing.assert_allclose(lut.total_current_density, 10. + lut.photoelectron_current_density)

    def test_lazy_extra_error_and_backend(self):
        with patch("drift.prepare.vdist.dependency.import_module", side_effect=ModuleNotFoundError):
            with self.assertRaisesRegex(ImportError, r"vdist-solver-fortran>=1\.8"):
                vdist_module("io.batch")
        self.assertEqual(backend({}), "batch")
        self.assertEqual(backend({"vdist": {"backend": "command"}}), "command")
        with self.assertRaises(ValueError):
            backend({"vdist": {"backend": "typo"}})
        for raw in ({}, True, "manual"):
            # Invalid types fail before reading any plasma input.
            with self.assertRaises(ValueError):
                resolve_vdist_species({"species": raw}, None, None)

    def test_status_chunk_markers(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            directory = root / "prepare/jobs/vdist_grid_0_0000"
            directory.mkdir(parents=True)
            register_job(directory, kind="vdist", step="vdist_grid", expected=[directory / "out/summary.json"])
            write_json(directory / "input.json", {"target_count": 5, "chunk_size": 2})
            write_json(directory / "status.json", {"submitted_at": "now"})
            (directory / "out").mkdir()
            (directory / "out/chunk_000000000.done").touch()
            (directory / "out/chunk_000000002_flux.npy.tmp").touch()
            jobs = jobs_for_steps(root, {"vdist_grid"})
            self.assertEqual(jobs[0]["chunks_done"], 1)
            self.assertEqual(jobs[0]["chunks_total"], 3)
            text = render_status(dict(pipeline=dict(fields="mpiemses", charging="vdist", release="model", level=2),
                                      jobs=jobs, products=[], steps=[], next_command="drift status", pending=1))
            self.assertIn("batches: done=0, submitted=1, pending=0", text)
            self.assertIn("chunks 1/3", text)

    def test_patch_density_is_already_in_pdf(self):
        from test_level1 import field_fixture
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "plasma.toml"
            path.write_text('''[meta.unit_conversion]
dx=1.0
to_c=1000.0
[[species]]
label="emitter"
qm=-1.0
path=0.1
peth=0.2
nflag_emit=2
nepl=1
curf=0.001
''')
            units = EmsesUnitSystem.from_toml_file(path)
            rows, labels = resolve_vdist_species({}, path, field_fixture())
            self.assertAlmostEqual(rows[0].density / (units.charge_density / abs(rows[0].charge)), 1.)
            self.assertEqual(labels, ["emission_patch_density_in_pdf"])
            self.assertAlmostEqual(rows[0].thermal_sigma / units.velocity, .2)
            overrides = {"species": [{"species_index": 0, "density": 17.}]}
            self.assertEqual(resolve_vdist_species(overrides, path, field_fixture())[0][0].density, 17.)
            path.write_text(path.read_text() + '\n[emissn]\nuse_raycast=true\n')
            with self.assertRaisesRegex(ValueError, "incompatible density"):
                resolve_vdist_species({}, path, field_fixture())

    def test_raycast_uses_oml_half_density(self):
        from test_level1 import field_fixture
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "plasma.toml"
            path.write_text('''[meta.unit_conversion]
dx=1.0
to_c=1000.0
[emissn]
use_raycast=true
[[species]]
label="photoelectron"
qm=-1.0
path=0.1
peth=0.1
nflag_emit=2
curf=0.001
''')
            oml = resolve_oml_species({}, path, field_fixture())[0]
            rows, labels = resolve_vdist_species({}, path, field_fixture())
            self.assertEqual(rows[0].density, oml.density)
            self.assertIn("provisional", labels[0])

    def test_corrected_patch_moment_preserves_physical_current_units(self):
        from test_level1 import field_fixture
        # For an isotropic zero-drift source the emitted half-space speed
        # moment is twice its one-sided planar flux, independent of sigma.
        # curfs is already inside the upstream moment; DRIFT must not apply
        # curf, a boundary density, or another sqrt(2) factor to it.
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "plasma.toml"
            for flag, qm, sigma in ((1, -1., .1), (2, 1., .3)):
                with self.subTest(flag=flag):
                    path.write_text(f'''[meta.unit_conversion]
dx=1.0
to_c=1000.0
[emissn]
curfs=[0.002]
[[species]]
qm={qm}
path={sigma}
peth={sigma}
nflag_emit={flag}
nepl=1
curf=0.001
''')
                    units = EmsesUnitSystem.from_toml_file(path)
                    row = resolve_vdist_species({}, path, field_fixture())[0][0]
                    je, ji, error = (np.zeros((1, 1)) for _ in range(3))
                    status = np.zeros((1, 1), dtype=np.int32)
                    result = SimpleNamespace(flux=np.array([[2. * .002]]),
                        flux_error=np.zeros((1, 1)), status=np.zeros(1, dtype=np.int32))
                    accumulate_result(je, ji, error, status, [0], result, charge=row.charge,
                                      density=row.density, velocity_scale=units.velocity)
                    np.testing.assert_allclose(je + ji, np.sign(qm) * 2. * .002 * units.current_density)


class VdistNamelistTests(unittest.TestCase):
    def test_canonical_names_are_translated_in_the_private_view(self):
        from drift.prepare.vdist.batch_workflow import stage_plasma_for_vdist
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            plasma = root / "plasma.toml"
            plasma.write_text("[digcon]\nfield_output_interval=5\n")
            view = root / "private view"
            view.mkdir()

            def convert(command, **kwargs):
                Path(command[-1]).write_text(
                    "!!key dx=[0.5],to_c=[1000]\n&digcon\n field_output_interval=5\n/\n"
                    "&system\n particle_boundary_mode(1:3,2)=2,0,2\n/\n")
                return SimpleNamespace(returncode=0)

            with patch("shutil.which", return_value="toml2inp"), patch("subprocess.run", side_effect=convert):
                stage_plasma_for_vdist(plasma, view)
            text = (view / "plasma.inp").read_text()
            self.assertTrue(text.startswith("!!key dx=[0.5]"))
            self.assertIn(" ifdiag=5", text)
            self.assertIn(" npbnd(1:3,2)=2,0,2", text)
            self.assertFalse(plasma.with_suffix(".inp").exists())


@unittest.skipUnless(importlib.util.find_spec("vdsolverf") is not None, "optional vdsolverf is not importable")
class VdistIntegrationTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="drift-vdist-batch-")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name) / "case with spaces"

    def test_bundle_batches_units_offsets_and_reuse(self):
        from drift.cli.validation.vdist_batch import prepare_batch_case
        from drift.io.field_snapshot import FieldSnapshot
        config = prepare_batch_case(self.root)
        with contextlib.redirect_stdout(io.StringIO()):
            report = Workflow(config).run()
        self.assertEqual(len(report["jobs"]), 6)
        self.assertTrue(all(j["status"] == "not submitted" for j in report["jobs"]))
        bundle = self.root / "prepare/vdist/field_bundle/ebvalues_ispec0.npy"
        previous = bundle.stat().st_mtime_ns
        units = EmsesUnitSystem.from_toml_file(self.root / "inputs/plasma.toml")
        field = FieldSnapshot.read(self.root / "inputs/field_snapshot.h5")
        import f90nml
        for job in report["jobs"]:
            directory = Path(job["job_dir"])
            metadata = read_json(directory / "input.json")
            positions = np.load(directory / "targets.npy")[:, :3] * units.length
            np.testing.assert_allclose(positions, metadata["positions_si"])
            self.assertTrue(all(s == "thermal" for s in metadata["range_source"]))
            np.testing.assert_allclose(np.load(directory / "psi.npy") * units.potential, [-10., 0., 10.])
            self.assertEqual(f90nml.read(directory / "batch.nml")["vdsolverf_batch"]["dt"], 2.)
            if "surface" in job["name"]:
                ids = metadata["target_ids"]
                np.testing.assert_allclose(positions, field.surface.face_center[ids] + .5 * units.length * field.surface.face_normal[ids])
        self.assertEqual(Workflow(config).run()["changed_steps"], [])
        _update_drift_config(config, {"vdist": {"batch_size": 1}, "jobs.vdist": {"run_prefix": "srun"}})
        with contextlib.redirect_stdout(io.StringIO()):
            report = Workflow(config).run()
        self.assertEqual(bundle.stat().st_mtime_ns, previous)
        self.assertEqual(len(report["jobs"]), 10)
        self.assertTrue(all("srun vdsolverf-batch batch.nml" in (Path(j["job_dir"]) / "job.sh").read_text() for j in report["jobs"]))
        source = self.root.parent / (self.root.name + "_emses") / "output/rbx00_0000.h5"
        import os
        stat = source.stat()
        os.utime(source, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1000000))
        with contextlib.redirect_stdout(io.StringIO()):
            Workflow(config).run()
        self.assertNotEqual(bundle.stat().st_mtime_ns, previous)

    def test_real_level_two_api_serial_and_build(self):
        from drift.cli.validation.vdist_batch import batch_executable, workflow_batch
        executable = batch_executable()
        if executable is None:
            self.skipTest("serial vdsolverf-batch executable is not built")
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            report = workflow_batch(self.root, executable=executable)
        self.assertEqual(report["pending"], 0)
