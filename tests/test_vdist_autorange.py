"""Cell conventions, conservative fallbacks, job gates and range provenance."""
import contextlib
import importlib.util
import io
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np

from drift.cli.import_mpiemses import _update_drift_config
from drift.prepare.plasma_species import MaxwellSpecies
from drift.prepare.state import read_json, write_json
from drift.prepare.state_workflow import Workflow, render_status
from drift.prepare.vdist.autorange import RANGE_ARRAYS, lookup_boxes, range_settings, source_coverage
from drift.prepare.vdist.batch_plan import VelocityBoxProvider, surface_positions, thermal_boxes


def fabricated_map(native=False):
    # Distinct per-cell/asymmetric component bounds expose ordering mistakes.
    codes = np.zeros((2, 2, 3), dtype=np.int32)
    base = np.arange(codes.size).reshape(codes.shape).astype(float)
    values = dict(x_edges=np.arange(4.), y_edges=np.arange(3.), z_edges=np.arange(3.),
                  count=np.full(codes.shape, 4, dtype=np.int32), status=codes)
    for axis, shift in zip("xyz", [0., 20., 40.]):
        values[f"v{axis}_min"] = base + shift
        values[f"v{axis}_max"] = base + shift + 2.
    if native:
        from vdsolverf.core import VelocityRangeMap
        return VelocityRangeMap(**values)
    return SimpleNamespace(**values)


class BoxTests(unittest.TestCase):
    def test_grid_nodes_cells_upper_edge_and_outside(self):
        m = fabricated_map()
        boxes, valid = lookup_boxes(m, [[0, 0, 0], [1, 1, 1], [3, 2, 2], [1-.001, 0, 0], [-.01, 0, 0]],
                                    kind="grid", radius=2)
        np.testing.assert_array_equal(valid, [True, True, True, True, False])
        np.testing.assert_array_equal(boxes[:4, 0], [0, 10, 11, 0])
        boxes, valid = lookup_boxes(m, [[np.nextafter(1., 0.), 1, 1],
                                       [np.nextafter(3., 4.), 2, 2]], kind="grid", radius=2)
        np.testing.assert_array_equal(valid, [True, True])
        np.testing.assert_array_equal(boxes[:, 0], [10, 11])
        m.status[1, 1, 1] = 1
        self.assertFalse(lookup_boxes(m, [[1, 1, 1]], kind="grid", radius=2)[1][0])

    def test_surface_offset_nearest_and_union(self):
        m = fabricated_map()
        surface = SimpleNamespace(face_center=np.array([[.5, .5, 0.]]), face_normal=np.array([[0., 0., 1.]]))
        positions = surface_positions(SimpleNamespace(surface=surface), [0], 1.5, 1.)
        boxes, valid = lookup_boxes(m, positions, kind="surface", radius=0)
        self.assertTrue(valid[0])
        self.assertEqual(boxes[0, 0], 6.)
        m.status[:] = 2
        m.status[1, 0, 0] = 1  # finite LOW_COUNT must not count as OK
        m.status[1, 0, 1] = 0
        m.status[0, 1, 0] = 0
        m.vx_min[1, 0, 1] = -8.
        boxes, valid = lookup_boxes(m, positions, kind="surface", radius=1)
        self.assertTrue(valid[0])
        np.testing.assert_array_equal(boxes[0], [-8., 9., 23., 29., 43., 49.])
        self.assertFalse(lookup_boxes(m, positions, kind="surface", radius=0)[1][0])
        # Outside surface points use the nearest edge cell; grid points do not.
        m.status[1, 0, 0] = 0
        self.assertTrue(lookup_boxes(m, [[-10, .5, 1.5]], kind="surface", radius=0)[1][0])
        m.vx_max[1, 0, 0] = np.nan
        self.assertFalse(lookup_boxes(m, positions, kind="surface", radius=0)[1][0])

    def test_si_margin_and_thermal_fallback_labels(self):
        row = MaxwellSpecies("e", 0, -1., 1., 2., np.sqrt(2.), 0., "domain", 0.)
        m = fabricated_map()
        m.status[0, 0, 1] = 2
        mapping = dict(mode="autorange", margin_fraction=.5, margin_speed=3.)
        provider = VelocityBoxProvider(mapping, None, {0: m}, SimpleNamespace(length=2., velocity=10.))
        boxes, labels = provider.boxes(row, [0., 0.], positions=[[1., 1., 1.], [3., 1., 1.]])
        self.assertEqual(labels, ["autorange", "autorange_fallback"])
        np.testing.assert_allclose(boxes[0], [-8., 28., 192., 228., 392., 428.])
        np.testing.assert_allclose(boxes[1:], thermal_boxes(row, [0.], margin_fraction=.5, margin_speed=3.))
        provider.covered = {0: False}
        _, labels = provider.boxes(row, [0.], positions=[[1., 1., 1.]])
        self.assertEqual(labels, ["autorange_fallback"])

    def test_unsupported_sources(self):
        with tempfile.TemporaryDirectory() as temporary:
            plasma = Path(temporary) / "plasma.toml"
            plasma.write_text('''[emissn]
use_raycast=true
[[species]]
nflag_emit=0
[[species]]
nflag_emit=2
[[species]]
nflag_emit=3
[[species]]
nflag_emit=1
nepl=1
''')
            rows = [SimpleNamespace(species_index=i) for i in range(4)]
            self.assertEqual(source_coverage(plasma, rows), {0: True, 1: False, 2: False, 3: True})

    def test_settings_reject_validation_and_bad_input(self):
        for bad in ({"validate": True}, {"validate": 1}, {"fallback_radius": -1}, {"fallback_radius": True},
                    {"dt": 0}, {"max_step": True}, {"eps_rel": .01}, {"safety_factor": .5},
                    {"coverage_mode": "relative_density", "coverage_sigma": 4}, {"typo": 1}):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                range_settings({"autorange": bad})
        settings, radius = range_settings({"autorange": {"coverage_mode": "relative_density", "eps_rel": 1e-6}})
        self.assertNotIn("coverage_sigma", settings)
        self.assertEqual(radius, 2)


@unittest.skipUnless(importlib.util.find_spec("vdsolverf"), "optional vdsolverf is not importable")
class RangeWorkflowTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="drift-autorange-")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name) / "case with spaces"
        self.output = contextlib.redirect_stdout(io.StringIO())
        self.output.__enter__()
        self.addCleanup(self.output.__exit__, None, None, None)
        from drift.cli.validation.vdist_batch import prepare_batch_case
        self.config = prepare_batch_case(self.root, autorange=True)

    def write_range(self, index):
        # Construct a real VelocityRangeMap; persist the native range layout
        # because upstream intentionally only supplies a reader for these files.
        from vdsolverf.core import VelocityRangeMap
        directory = self.root / f"prepare/jobs/vdist_range_{index}/out/velocity_range"
        directory.mkdir(parents=True)
        shape = (2, 2, 2)
        values = dict(x_edges=np.arange(3.), y_edges=np.arange(3.), z_edges=np.arange(3.),
            count=np.full(shape, 4, dtype=np.int32), status=np.zeros(shape, dtype=np.int32))
        values.update({key: np.full(shape, -2. if key.endswith("min") else 2.) for key in RANGE_ARRAYS[:6]})
        m = VelocityRangeMap(**values)
        for key in RANGE_ARRAYS:
            np.save(directory / f"{key}.npy", getattr(m, key))
        write_json(directory / "summary.json", dict(schema="vdsolverf.velocity_range_summary", version="0.1.0",
            directory=str(self.root / "prepare/vdist/source"), istep=0, shape=list(shape),
            settings={"ispec": index}, status_counts={"0": 8, "1": 0, "2": 0, "3": 0}))

    def test_native_map_lookup(self):
        m = fabricated_map(native=True)
        self.assertEqual(lookup_boxes(m, [[1, 1, 1]], kind="grid", radius=2)[0][0, 0], 10.)

    def test_dependency_gating_reuse_fingerprints_status_and_lut(self):
        report = Workflow(self.config).run()
        self.assertEqual([j["name"] for j in report["jobs"]], ["vdist_range_0", "vdist_range_1"])
        self.assertIn("waiting for complete range results", render_status(report))
        self.assertIn("vdist range 0", render_status(report))
        for job in report["jobs"]:
            self.assertNotIn("python", (Path(job["job_dir"]) / "job.sh").read_text())
        self.write_range(0)
        report = Workflow(self.config).run()
        current = [j for j in report["jobs"] if "vdist_grid_0" in j["name"]]
        self.assertEqual(len(current), 2)
        first = Path(current[0]["job_dir"]) / "targets.npy"
        before = first.stat().st_mtime_ns
        self.write_range(1)
        report = Workflow(self.config).run()
        self.assertEqual(first.stat().st_mtime_ns, before)
        self.assertEqual(Workflow(self.config).run()["changed_steps"], [])
        text = render_status(report)
        self.assertIn("autorange=100.0%, fallback=0.0%", text)
        self.assertIn("status codes={'0': 8", text)
        # Public upstream writer provides current products with distinct species
        # status-3 fractions; aggregation must not erase those diagnostics.
        from vdsolverf.core import DustCurrentResult
        from vdsolverf.io.batch import write_batch_results
        for job in report["jobs"]:
            if "vdist_range_" in job["name"]:
                continue
            directory = Path(job["job_dir"])
            targets = np.load(directory / "targets.npy")
            psi = np.load(directory / "psi.npy")
            count = len(targets)
            result = DustCurrentResult(positions=targets[:, :3], psi_grid=psi,
                flux=np.ones((count, len(psi))), flux_error=np.zeros((count, len(psi))),
                status=np.full(count, 3 if "_0_" in job["name"] else 0),
                sample_count=np.ones(count, dtype=int), terminal_box_count=np.ones(count, dtype=int))
            write_batch_results(directory, result)
        report = Workflow(self.config).run(collection_only=True)
        self.assertEqual(report["pending"], 0)
        self.assertIn("octree status 3=100.0%", render_status(report))
        self.assertIn("octree status 3=0.0%", render_status(report))
        with h5py.File(self.root / "products/charging_lut.h5") as handle:
            stats = json.loads(handle.attrs["vdist_root_expansion"])
            self.assertEqual([r["root_expanded_fraction"] for r in stats], [1., 0.])
        path = self.root / "prepare/jobs/vdist_range_0/out/velocity_range/vx_min.npy"
        np.save(path, np.full((2, 2, 2), -3.))
        report = Workflow(self.config).report()
        self.assertTrue(any(j.get("stale") for j in report["jobs"] if "vdist_grid" in j["name"]))
        report = Workflow(self.config).run()
        self.assertNotEqual(first.stat().st_mtime_ns, before)
        # Range-only settings invalidate ranges and gate current batches again.
        _update_drift_config(self.config, {"vdist_velocity_range.autorange": {"dt": .5}})
        report = Workflow(self.config).run()
        self.assertEqual(len(report["jobs"]), 2)
        self.assertTrue(all("vdist_range_" in j["name"] for j in report["jobs"]))

    def test_real_autorange_workflow(self):
        from drift.cli.validation.vdist_batch import batch_executable, workflow_batch
        executable = batch_executable()
        if executable is None:
            self.skipTest("serial vdsolverf-batch executable is not built")
        report = workflow_batch(self.root.parent / "native", executable=executable, autorange=True)
        self.assertEqual(report["pending"], 0)
