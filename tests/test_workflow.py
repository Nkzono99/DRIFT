from __future__ import annotations

import contextlib
import io
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from drift.cli import build_parser, main
from drift.cli.import_mpiemses import _update_drift_config
from drift.cli.init import init_workspace
from drift.cli.validation.workflow import fake_solver_settings, synthetic_mpiemses, workflow_level
from drift.config import load_toml, validate_prepare_config
from drift.prepare.pipeline import PipelineDeclaration
from drift.prepare.state import file_fingerprint, read_json
from drift.prepare.state_workflow import Workflow, render_status
from drift.prepare.workflow_dag import derive_steps
from drift.prepare.workflow_jobs import launcher_command, submit_jobs


class WorkflowTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="drift-workflow-test-")
        self.addCleanup(self.temporary.cleanup)
        self.base = Path(self.temporary.name)
        self.root = self.base / "case with spaces"
        self.config = self.root / "drift.toml"
        self.stdout = io.StringIO()
        self.stderr = io.StringIO()
        self.out = contextlib.redirect_stdout(self.stdout)
        self.err = contextlib.redirect_stderr(self.stderr)
        self.out.__enter__()
        self.err.__enter__()
        self.addCleanup(self.out.__exit__, None, None, None)
        self.addCleanup(self.err.__exit__, None, None, None)

    def init(self, level=0):
        init_workspace(root=self.root, level=level)
        if level:
            source = synthetic_mpiemses(self.base / "emses")
            _update_drift_config(self.config, {"fields": {"emses_output_directory": str(source)}})
        if level >= 2:
            _update_drift_config(self.config, fake_solver_settings(self.root, level))

    def test_derivation_and_surface_dependency(self):
        for level, sources in enumerate((("uniform", "fixed", "model"), ("mpiemses", "oml_maxwell", "model"),
                                          ("mpiemses", "vdist", "model"), ("mpiemses", "vdist", "beach"))):
            steps = derive_steps(PipelineDeclaration(*sources, level), {"launch": {"charge_model": "surface_equilibrium"}})
            by_name = {s.name: s for s in steps}
            self.assertIn("release", by_name)
            if level == 1:
                self.assertEqual(by_name["charging"].target, "both")
                self.assertIn("charging", by_name["release"].dependencies)
            if level >= 2:
                self.assertEqual([s.name for s in steps if s.action == "vdist_jobs"], ["vdist_grid", "vdist_surface"])
            if level == 3:
                self.assertIn("beach", by_name["release"].dependencies)
        grid_only = derive_steps(PipelineDeclaration("file", "oml_maxwell", "model"), {})
        self.assertEqual(next(s.target for s in grid_only if s.name == "charging"), "grid")

    def test_synthetic_levels_zero_through_three(self):
        for level in range(4):
            with self.subTest(level=level):
                report = workflow_level(level, self.base / f"level{level}")
                self.assertEqual(report["pending"], 0)
                state = read_json(self.base / f"level{level}/prepare/state.json")
                self.assertTrue(all(s["status"] == "done" for s in state["steps"].values()))

    def test_status_is_read_only_and_renders_missing(self):
        init_workspace(root=self.root, level=1)
        report = Workflow(self.config).report()
        self.assertGreater(report["pending"], 0)
        text = render_status(report)
        self.assertIn("exists=false", text)
        self.assertIn("emses_output_directory", text)
        self.assertIn("next: drift prepare", text)
        self.assertFalse((self.root / "prepare/state.json").exists())
        self.assertEqual(main(["status", "--config", str(self.config), "--json"]), 0)
        self.assertIn('"pipeline"', self.stdout.getvalue())

    def test_import_paths_are_config_relative_when_invoked_from_parent(self):
        self.init(1)
        original = Path.cwd()
        try:
            os.chdir(self.base)
            report = Workflow(self.config).run()
        finally:
            os.chdir(original)
        fields = load_toml(str(self.config))["fields"]
        self.assertEqual(fields["field_snapshot"], "inputs/field_snapshot.h5")
        self.assertEqual(fields["plasma_toml"], "inputs/plasma.toml")
        self.assertEqual(report["pending"], 0)
        self.assertEqual(Workflow(self.config).run()["changed_steps"], [])

    def test_import_ignores_logs_but_tracks_original_plasma(self):
        self.init(1)
        Workflow(self.config).run()
        (self.base / "emses/output/solver.log").write_text("new progress")
        self.assertEqual(Workflow(self.config).run()["changed_steps"], [])
        plasma = self.base / "emses/plasma.toml"
        stat = plasma.stat()
        os.utime(plasma, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1000000))
        self.assertIn("fields", Workflow(self.config).run()["changed_steps"])

    def test_uniform_snapshot_does_not_double_runtime_fields(self):
        import numpy as np
        from drift.io.field_snapshot import FieldSnapshot
        self.init()
        _update_drift_config(self.config, {"fields": {"electric": [0., 0., 1.], "magnetic": [0., 1., 0.]}})
        Workflow(self.config).run()
        field = FieldSnapshot.read(self.root / "inputs/field_snapshot.h5")
        np.testing.assert_array_equal(field.electric_z, 0.)
        np.testing.assert_array_equal(field.magnetic_y, 0.)
        np.testing.assert_allclose(field.phi[:, :, 1] - field.phi[:, :, 0], -2.)

    def test_resolved_uniform_grid_covers_domain_and_refreshes_release(self):
        import numpy as np
        from drift.io.field_snapshot import FieldSnapshot
        from drift.io.release_kernel import ReleaseKernels
        self.init()
        Workflow(self.config).run()
        _update_drift_config(self.config, {"pipeline": {"uniform_grid_shape": [4, 5, 2]}})
        self.assertEqual(Workflow(self.config).run()["changed_steps"], ["uniform_surface", "release"])
        field = FieldSnapshot.read(self.root / "inputs/field_snapshot.h5")
        self.assertEqual(field.phi.shape, (4, 5, 2))
        for axis, lower, upper in zip((field.x, field.y, field.z), [-1, -1, 0], [1, 1, 2]):
            np.testing.assert_allclose(axis, np.linspace(lower, upper, axis.size, endpoint=False), atol=1e-12)
        kernel = ReleaseKernels.read(self.root / "products/release_kernels.h5")
        self.assertEqual(len(kernel.face_id), 40)
        np.testing.assert_allclose(kernel.source_normal[:, 2], 1.)
        self.assertAlmostEqual(kernel.total_source_rate(), 4.)
        self.assertEqual(Workflow(self.config).run()["changed_steps"], [])
        for shape in ([1, 2, 2], [4.5, 5, 2], [2, 3]):
            with self.subTest(shape=shape), self.assertRaisesRegex(ValueError, "uniform_grid_shape"):
                PipelineDeclaration.from_config({"pipeline": {"uniform_grid_shape": shape}})
        pipeline = PipelineDeclaration("uniform", "fixed", "file", uniform_grid_shape=(4, 5, 2))
        self.assertIn("uniform_surface", [step.name for step in derive_steps(pipeline, {})])

    def test_cli_init_with_emses_directory(self):
        source = synthetic_mpiemses(self.base / 'case "input"')
        relative = os.path.relpath(source)
        self.assertEqual(main(["init", str(self.root), "--level", "1", "--emses-dir", relative]), 0)
        self.assertEqual(load_toml(str(self.config))["fields"]["emses_output_directory"], str(source))
        self.assertEqual(Workflow(self.config).run()["pending"], 0)
        with self.assertRaisesRegex(ValueError, "level"):
            init_workspace(root=self.root, level=0, emses_directory=source)

    def test_runops_archived_field_source(self):
        run = synthetic_mpiemses(self.base / "archived run")
        (run / "manifest.toml").touch()
        (run / "input").mkdir()
        (run / "work").mkdir()
        plasma = run / "input/plasma.toml"
        (run / "plasma.toml").rename(plasma)
        (run / "output").rename(run / "work/latest")
        init_workspace(root=self.root, level=1, emses_directory=run)
        Workflow(self.config).run()
        self.assertEqual(Workflow(self.config).run()["changed_steps"], [])
        plasma.write_text(plasma.read_text() + "\n# revised source\n")
        self.assertIn("fields", Workflow(self.config).run()["changed_steps"])

    def test_level_three_cli_flow_and_job_filters(self):
        self.init(3)
        self.assertEqual(main(["prepare", "--config", str(self.config)]), 0)
        jobs = Workflow(self.config).report()["jobs"]
        self.assertEqual({j["kind"] for j in jobs}, {"vdist", "beach"})
        self.assertEqual(main(["submit", "--config", str(self.config), "--only", "vdist", "--local"]), 0)
        report = Workflow(self.config).report()
        self.assertTrue(all(j["status"] == "not submitted" for j in report["jobs"] if j["kind"] == "beach"))
        self.assertEqual(main(["submit", "--config", str(self.config), "--only", "beach", "--local"]), 0)
        self.assertEqual(main(["build", "--config", str(self.config)]), 0)
        self.assertEqual(Workflow(self.config).report()["pending"], 0)

    def test_touch_input_and_unrelated_config(self):
        self.init()
        Workflow(self.config).run()
        _update_drift_config(self.config, {"output": {"directory": "different"}})
        self.assertEqual(Workflow(self.config).run()["changed_steps"], [])
        field = self.root / "inputs/field_snapshot.h5"
        stat = field.stat()
        os.utime(field, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1000000))
        report = Workflow(self.config).report()
        self.assertTrue(all(p["freshness"] == "stale" for p in report["products"]))
        self.assertIn("release", Workflow(self.config).run()["changed_steps"])

    def test_semantic_release_config_fingerprint(self):
        self.init()
        Workflow(self.config).run()
        release_config = self.root / "release_kernel.toml"
        release_config.write_text(release_config.read_text() + "\n# only a comment\n")
        self.assertEqual(Workflow(self.config).run()["changed_steps"], [])
        _update_drift_config(release_config, {"launch": {"speed": 0.2}})
        self.assertEqual(Workflow(self.config).run()["changed_steps"], ["release"])

    def test_product_path_mismatch_is_actionable(self):
        self.init()
        _update_drift_config(self.config, {"source": {"release_kernels": "wrong.h5"}})
        self.assertEqual(main(["prepare", "--config", str(self.config)]), 1)
        self.assertIn('release_kernels = "products/release_kernels.h5"', self.stderr.getvalue())

    def test_only_and_collection_do_not_scaffold(self):
        self.init(2)
        report = Workflow(self.config).run(only="fields")
        self.assertTrue((self.root / "inputs/field_snapshot.h5").exists())
        self.assertFalse((self.root / "prepare/jobs/vdist_grid/job.sh").exists())
        with self.assertRaisesRegex(ValueError, "missing inputs/external outputs"):
            Workflow(self.config).run(collection_only=True)
        report = Workflow(self.config).run(collection_only=True, allow_missing=True)
        self.assertGreater(report["pending"], 0)
        self.assertFalse((self.root / "prepare/jobs/vdist_grid/job.sh").exists())

    def test_fake_launcher_dry_run_and_submission_record(self):
        self.init(2)
        report = Workflow(self.config).run()
        job = report["jobs"][0]
        directory = Path(job["job_dir"])
        settings = {"vdist": {"launcher_template": "bash {job_sh_q}"}}
        messages = submit_jobs([job], settings=settings, local=False, dry_run=True)
        self.assertIn("dry-run", messages[0])
        self.assertFalse((directory / "status.json").exists())
        self.assertTrue(all(not Path(p).exists() for p in job["expected_outputs"]))
        submit_jobs([job], settings=settings, local=False, dry_run=False)
        record = read_json(directory / "status.json")
        self.assertIn("submitted_at", record)
        self.assertIn("scheduler_output", record)
        self.assertEqual(record["returncode"], 0)
        report = Workflow(self.config).report()
        self.assertEqual(report["jobs"][0]["status"], "done")
        with self.assertRaises(ValueError) as caught:
            Workflow(self.config).run(collection_only=True)
        for path in report["jobs"][1]["expected_outputs"]:
            self.assertIn(path, str(caught.exception))
        self.assertEqual(main(["submit", "--config", str(self.config), "--local"]), 0)
        self.assertEqual(main(["build", "--config", str(self.config)]), 0)

    def test_missing_launcher_hint_and_unknown_placeholder(self):
        self.init(2)
        jobs = Workflow(self.config).run()["jobs"]
        with self.assertRaisesRegex(ValueError, "tssrun.*partition"):
            submit_jobs(jobs, settings={}, local=False, dry_run=True)
        with self.assertRaisesRegex(ValueError, "launcher_template"):
            launcher_command(jobs[0], "bash {bogus}", False)
        command = launcher_command(jobs[0], "cd {job_dir_q} && bash {job_sh_q} # {name}", False)
        self.assertIn("'", command)

    def test_scheduler_job_id_submitted_and_failed_missing_output(self):
        self.init(2)
        job = Workflow(self.config).run()["jobs"][0]
        submit_jobs([job], settings={"vdist": {"launcher_template": "echo Submitted batch job 12345"}}, local=False, dry_run=False)
        record = read_json(Path(job["job_dir"]) / "status.json")
        self.assertEqual(record["job_id"], "12345")
        self.assertEqual(Workflow(self.config).report()["jobs"][0]["status"], "submitted")
        record["finished_at"] = "now"
        (Path(job["job_dir"]) / "status.json").write_text(json.dumps(record))
        self.assertEqual(Workflow(self.config).report()["jobs"][0]["status"], "missing output")
        record["returncode"] = 2
        (Path(job["job_dir"]) / "status.json").write_text(json.dumps(record))
        self.assertEqual(Workflow(self.config).report()["jobs"][0]["status"], "failed")

    def test_script_records_execution_without_local_submit(self):
        import subprocess
        from drift.prepare.workflow_jobs import register_job, write_job_script
        directory = self.root / "prepare/jobs/vdist_grid"
        write_job_script(directory, "exit 3")
        register_job(directory, kind="vdist", step="vdist_grid", expected=[directory / "absent.csv"])
        result = subprocess.run(["bash", str(directory / "job.sh")], capture_output=True)
        self.assertEqual(result.returncode, 3)
        record = read_json(directory / "status.json")
        self.assertEqual(record["status"], "failed")
        self.assertIn("finished_at", record)

    def test_python_free_completion_and_retry(self):
        import subprocess
        from drift.prepare.workflow_jobs import job_record, register_job, write_job_script
        directory = self.root / "prepare/jobs/vdist_range_0"
        write_job_script(directory, "exit 3", python_free=True)
        register_job(directory, kind="vdist", step="vdist_ranges", expected=[directory / "out/summary.json"])
        self.assertNotIn("python", (directory / "job.sh").read_text())
        result = subprocess.run(["bash", str(directory / "job.sh")], capture_output=True)
        self.assertEqual(result.returncode, 3)
        self.assertEqual(job_record(directory)["status"], "failed")
        settings = {"vdist": {"launcher_template": "echo Submitted batch job 12345"}}
        submit_jobs([job_record(directory)], settings=settings, local=False, dry_run=False)
        self.assertFalse((directory / "exit_code").exists())
        self.assertEqual(job_record(directory)["status"], "submitted")

    def test_stale_external_results_are_archived(self):
        self.init(2)
        report = Workflow(self.config).run()
        submit_jobs(report["jobs"], settings={}, local=True, dry_run=False)
        Workflow(self.config).run()
        _update_drift_config(self.config, {"vdist": {"psi_grid": [-20., 0., 20.]}})
        report = Workflow(self.config).report()
        self.assertTrue(all(j["stale"] for j in report["jobs"]))
        self.assertEqual(main(["submit", "--config", str(self.config), "--local"]), 1)
        report = Workflow(self.config).run()
        self.assertTrue(all(j["status"] == "not submitted" for j in report["jobs"]))
        self.assertTrue(list((self.root / "prepare/archive").iterdir()))
        self.assertTrue(all(not Path(p).exists() for j in report["jobs"] for p in j["expected_outputs"]))
        submit_jobs(report["jobs"], settings={}, local=True, dry_run=False)
        self.assertEqual(Workflow(self.config).run()["pending"], 0)

    def test_file_products_are_validated(self):
        self.init(1)
        Workflow(self.config).run()
        _update_drift_config(self.config, {"pipeline": {"fields": "file", "charging": "file", "release": "file"}})
        self.assertEqual(Workflow(self.config).run()["pending"], 0)
        (self.root / "products/charging_lut.h5").write_text("broken")
        with self.assertRaises((OSError, ValueError)):
            Workflow(self.config).run()
        self.assertEqual(read_json(self.root / "prepare/state.json")["steps"]["charging"]["status"], "failed")

    def test_config_validation(self):
        for config in ({"pipeline": {"release_config": 1}}, {"jobs": {"vdist": {"launcher_template": 7}}},
                       {"jobs": {"unknown": {}}}, {"jobs": {"beach": {"typo": "x"}}}):
            with self.subTest(config=config), self.assertRaises(ValueError):
                validate_prepare_config(config)

    def test_hidden_alias_and_tool_dispatch(self):
        parser = build_parser()
        help_text = parser.format_help()
        self.assertNotIn("inspect-field", help_text)
        self.assertNotIn("scaffold", help_text)
        for argv in (["inspect-field"], ["tool", "inspect-field"]):
            with patch("drift.cli.inspect.field.main", return_value=0) as command:
                self.assertEqual(main(argv), 0)
                command.assert_called_once()
        self.assertIn("use drift tool inspect-field", self.stderr.getvalue())
        with self.assertRaises(SystemExit) as help_exit:
            main(["inspect-charging-lut", "--help"])
        self.assertEqual(help_exit.exception.code, 0)
        self.assertIn("use drift tool inspect-charging-lut", self.stderr.getvalue())
        with patch("drift.prepare.workflow.main", return_value=0):
            self.assertEqual(main(["prepare", "--execute"]), 0)
        self.assertIn("use drift tool prepare", self.stderr.getvalue())
        with self.assertRaises(SystemExit):
            parser.parse_args(["prepare", "--field", "x"])

    def test_presets_schema_and_fortran_prepare_section_skip(self):
        schema = json.loads((Path(__file__).resolve().parents[1] / "schemas/drift_config.schema.json").read_text())
        for level in range(4):
            init_workspace(root=self.base / str(level), level=level)
            config = load_toml(str(self.base / str(level) / "drift.toml"))
            validate_prepare_config(config)
            self.assertEqual(config["charging"]["mode"], "fixed" if level == 0 else "current_balance")
            for section, values in config.items():
                self.assertFalse(values.keys() - schema["properties"][section]["properties"].keys())
        repo = Path(__file__).resolve().parents[1]
        source = (repo / "src/main/config/drift_config.f90").read_text()
        skip = source.split("logical function is_prepare_only_section", 1)[1].split("end function", 1)[0]
        self.assertIn('index(root, ".")', skip)
        self.assertIn('"pipeline"', skip)
        self.assertIn('"jobs"', skip)
        example = load_toml(str(repo / "configs/example_drift.toml"))
        validate_prepare_config(example)
        # Fortran test_config writes its own fixture; it never reads this example.
        self.assertNotIn("example_drift.toml", (repo / "test/test_config.f90").read_text())

    def test_large_file_fingerprint_does_not_hash(self):
        path = self.base / "large"
        with path.open("wb") as stream:
            stream.truncate(64 * 1024**2)
        fingerprint = file_fingerprint(path)
        self.assertEqual(fingerprint["size"], 64 * 1024**2)
        self.assertNotIn("sha256", fingerprint)
