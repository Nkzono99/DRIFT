from __future__ import annotations

import contextlib
import csv
import io
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import h5py

from drift.cli import build_parser, main
from drift.cli.init import init_workspace
from drift.cli.validation.fixtures import write_synthetic_dust_output
from drift.cli.validation.workflow import synthetic_mpiemses
from drift.cli.import_mpiemses import _update_drift_config
from drift.config import load_toml, validate_prepare_config, write_toml
from drift.prepare.simulation import output_path, run_simulation
from drift.prepare.state import file_fingerprint, read_json
from drift.prepare.state_workflow import Workflow
from drift.prepare.sweep import Sweep
from drift.prepare.sweep_config import expand_parameters, validate_key
from drift.prepare.workflow_jobs import finish_job, job_record, update_status


class SweepTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="drift-sweep-")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name) / "case with spaces"
        self.config = self.root / "drift.toml"
        self.stdout, self.stderr = io.StringIO(), io.StringIO()
        self.stack = contextlib.ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(contextlib.redirect_stdout(self.stdout))
        self.stack.enter_context(contextlib.redirect_stderr(self.stderr))
        init_workspace(root=self.root, level=0)
        self.parameters = {"release.launch.speed": [0.05, 0.1], "drift.source.scale": [1.]}
        self.configure_sweep()

    def configure_sweep(self, parameters=None, mode="grid"):
        config = load_toml(str(self.config))
        config["sweep"] = {"name": "launch_speed", "mode": mode, "parameters": parameters or self.parameters}
        write_toml(self.config, config)

    def prepare(self):
        Workflow(self.config).run()
        sweep = Sweep(self.config)
        sweep.prepare()
        return Sweep(self.config)

    def fake_executable(self, code=0, output=True, require_pmi=False):
        script = self.root / "fake simulation.py"
        script.write_text("#!" + __import__('sys').executable + "\n"
                          "from pathlib import Path\nfrom drift.config import load_toml\nimport sys\n"
                          "from drift.cli.validation.fixtures import write_synthetic_dust_output\n"
                          + ("import os\nassert os.read(int(os.environ['PMI_FD']), 1) == b'X'\n" if require_pmi else "") +
                          "config = load_toml(sys.argv[1])\n"
                          "path = Path(config['output'].get('hdf5') or str(Path(config['output']['directory']) / 'dust_output.h5'))\n"
                          "path.parent.mkdir(parents=True, exist_ok=True)\n" +
                          ("write_synthetic_dust_output(path)\n" if output else "") + f"sys.exit({code})\n")
        script.chmod(0o755)
        _update_drift_config(self.config, {"jobs.sim": {"executable": "./fake simulation.py", "launcher_template": "bash {job_sh_q}"}})

    def finish_case(self, case, value=2.):
        output = case["directory"] / "output/dust_output.h5"
        output.parent.mkdir(exist_ok=True)
        write_synthetic_dust_output(output)
        with h5py.File(output, "r+") as handle:
            handle["diagnostics/total_emission_rate"][...] = value
            handle["diagnostics/mean_flight_time"][...] = value / 2
            handle["grid_accumulation/impact_count"][...] = value
            handle["grid_accumulation/impact_speed_moment"][...] = value * 3
        finish_job(case["directory"], 0)

    def test_expansion(self):
        grid = expand_parameters({"a": [1, 2], "b": [3, 4]})
        self.assertEqual(grid, [{"a": 1, "b": 3}, {"a": 1, "b": 4}, {"a": 2, "b": 3}, {"a": 2, "b": 4}])
        self.assertEqual(expand_parameters({"a": [1, 2], "b": [3, 4]}, "zip"), [grid[0], grid[-1]])
        self.assertEqual(len(expand_parameters({"a": [1, 1]})), 1)
        for parameters, mode in (({"a": [1], "b": [2, 3]}, "zip"), ({"a": []}, "grid"), ({}, "grid"),
                                 ({"a": [float("nan")]}, "grid"), ({"a": [1]}, "bad")):
            with self.subTest(parameters=parameters), self.assertRaises(ValueError):
                expand_parameters(parameters, mode)

    def test_forbidden_and_unknown_keys(self):
        config = load_toml(str(self.config))
        release = load_toml(str(self.root / "release_kernel.toml"))
        for key in ("drift.fields.electric", "drift.charging.mode", "drift.pipeline.level", "drift.oml.reference",
                    "drift.vdist.foo", "drift.vdist_future.foo", "drift.jobs.sim.run_prefix", "drift.sweep.name",
                    "drift.photoemission.current_density", "drift.domain.lower", "drift.source.release_kernels",
                    "drift.output.directory", "drift.output.hdf5", "drift.source.typo", "release.launch.typo",
                    "release.launch.default.speed.typo", "release.not_a_section.value", "other.source.scale",
                    "release.launch", "release.launch.speed.value", "drift.source"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key.replace(".", r"\.")):
                validate_key(key, [1.], config, release)
        for key, value in (("drift.forces.ion_drag", False), ("release.launch.default.speed.mean_speed", 0.1),
                           ("release.launch.default.angle.power", 1.), ("release.source.flux", 2.)):
            validate_key(key, [value], config, release)
        for key, value in (("drift.time.dt", -1), ("drift.time.max_steps", 1.5), ("drift.source.scale", True)):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                validate_key(key, [value], config, release)

    def test_invalid_keys_fail_before_writing_cases(self):
        self.configure_sweep({"release.launch.speeed": [0.1]})
        self.assertEqual(main(["sweep", "prepare", "--config", str(self.config)]), 1)
        self.assertIn("release.launch.speeed", self.stderr.getvalue())
        self.assertFalse((self.root / "sweeps").exists())

    def test_base_must_have_fresh_shared_products(self):
        with self.assertRaisesRegex(ValueError, "fresh shared products"):
            Sweep(self.config).prepare()
        sweep = self.prepare()
        _update_drift_config(self.config, {"fields": {"electric": [0., 0., 1.]}})
        sweep = Sweep(self.config)
        self.assertFalse(sweep.report()["prepared"])
        with self.assertRaisesRegex(ValueError, "fresh shared products"):
            sweep.prepare()
        with self.assertRaisesRegex(ValueError, "stale"):
            sweep.submit(local=True, dry_run=True)

    def test_case_config_paths_and_idempotence(self):
        sweep = self.prepare()
        cases, _, problems = sweep.plan()
        self.assertEqual(problems, [])
        snapshots = {}
        for case in cases:
            directory = case["directory"]
            config = load_toml(str(directory / "drift.toml"))
            self.assertEqual(config["fields"]["field_snapshot"], str(self.root / "inputs/field_snapshot.h5"))
            self.assertEqual(config["source"]["release_kernels"], "products/release_kernels.h5")
            self.assertEqual(Path(config["output"]["directory"]), directory / "output")
            self.assertNotIn("sweep", config)
            self.assertEqual(config["pipeline"]["release"], "file")
            self.assertTrue((directory / "products/release_kernels.h5").is_file())
            snapshots[case["id"]] = file_fingerprint(directory / "case.json")
        csv_stamp = file_fingerprint(sweep.root / "cases.csv")
        self.assertEqual(sweep.prepare(), [])
        self.assertEqual(csv_stamp, file_fingerprint(sweep.root / "cases.csv"))
        self.assertEqual(snapshots, {case["id"]: file_fingerprint(case["directory"] / "case.json") for case in cases})

    def test_shared_charging_paths_level_one(self):
        init_workspace(root=self.root, level=1, force=True)
        source = synthetic_mpiemses(self.root.parent / "emses")
        _update_drift_config(self.config, {"fields": {"emses_output_directory": str(source)}})
        self.configure_sweep()
        sweep = self.prepare()
        config = load_toml(str(sweep.plan()[0][0]["directory"] / "drift.toml"))
        for key in ("charging_lut", "surface_charging_lut"):
            self.assertEqual(config["charging"][key], str(self.root / "products" / (key + ".h5")))
        self.assertTrue(Path(config["fields"]["plasma_toml"]).is_absolute())
        _update_drift_config(self.config, {"oml": {"reference": "z_lower"}})
        with self.assertRaisesRegex(ValueError, "fresh shared products"):
            Sweep(self.config).prepare()

    def test_adding_reordering_and_removing_values_reuses_cases(self):
        sweep = self.prepare()
        cases = sweep.plan()[0]
        stamps = {c["id"]: file_fingerprint(c["directory"] / "case.json") for c in cases}
        self.finish_case(cases[0])
        self.configure_sweep({"release.launch.speed": [0.2, 0.1, 0.05], "drift.source.scale": [1.]})
        sweep = Sweep(self.config)
        self.assertEqual(sweep.prepare(), ["case_0002"])
        for case_id, stamp in stamps.items():
            self.assertEqual(stamp, file_fingerprint(sweep.root / case_id / "case.json"))
        self.assertEqual(sweep.report()["counts"]["done"], 1)
        self.configure_sweep({"release.launch.speed": [0.2], "drift.source.scale": [1.]})
        sweep = Sweep(self.config)
        self.assertEqual(sweep.prepare(), [])
        self.assertEqual(len(sweep.plan()[0]), 1)
        self.assertTrue((sweep.root / "case_0000/output/dust_output.h5").is_file())

    def test_artifact_tampering_invalidates_case_only(self):
        sweep = self.prepare()
        case = sweep.plan()[0][0]
        (case["directory"] / "drift.toml").write_text("broken")
        self.assertEqual(sweep.prepare(), [case["id"]])
        self.assertTrue(list((sweep.root / "archive").glob(case["id"] + "_*")))

    def test_submit_fake_launcher_and_dry_run(self):
        self.fake_executable()
        sweep = self.prepare()
        self.assertEqual(len(sweep.submit(local=False, dry_run=True)), 2)
        self.assertFalse(any(c["directory"].joinpath("status.json").exists() for c in sweep.plan()[0]))
        self.assertEqual(len(sweep.submit(local=False, dry_run=False)), 2)
        self.assertEqual(sweep.report()["counts"]["done"], 2)
        self.assertEqual(sweep.submit(local=True, dry_run=False), [])
        self.assertIn("sweep analyze", sweep.report()["next_command"])

    def test_failure_with_output_and_missing_output_are_failed(self):
        self.fake_executable(code=3)
        sweep = self.prepare()
        with self.assertRaisesRegex(ValueError, "failed"):
            sweep.submit(local=True, dry_run=False)
        case = sweep.plan()[0][0]
        self.assertEqual(job_record(case["directory"])["status"], "failed")
        self.assertEqual(sweep.report()["counts"]["failed"], 1)
        finish_job(case["directory"], 0)
        (case["directory"] / "output/dust_output.h5").unlink()
        self.assertEqual(sweep.report()["counts"]["failed"], 1)

    def test_submitted_status_and_no_regeneration_while_running(self):
        _update_drift_config(self.config, {"jobs.sim": {"launcher_template": "echo Submitted batch job 456"}})
        sweep = self.prepare()
        sweep.submit(local=False, dry_run=False)
        self.assertEqual(sweep.report()["counts"]["submitted"], 2)
        self.assertEqual(read_json(sweep.plan()[0][0]["directory"] / "status.json")["job_id"], "456")
        _update_drift_config(self.root / "release_kernel.toml", {"launch": {"charge": 1.e-17}})
        with self.assertRaisesRegex(ValueError, "while submitted"):
            Sweep(self.config).prepare()

    def test_analyze_finished_only_and_diagnostics(self):
        sweep = self.prepare()
        cases = sweep.plan()[0]
        self.finish_case(cases[0], 4.)
        report = sweep.analyze()
        self.assertEqual((report["finished"], report["skipped"]), (1, 1))
        with (sweep.root / "summary.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 1)
        self.assertEqual(float(rows[0]["total_emission_rate"]), 4.)
        self.assertEqual(float(rows[0]["mean_flight_time"]), 2.)
        self.assertEqual(float(rows[0]["grid_accumulation/impact_count"]), 4.)
        self.assertEqual(float(rows[0]["mean_impact_speed"]), 3.)
        self.assertEqual(len(list((sweep.root / "figures").glob("*.png"))), 2)

    def test_no_finished_analysis_and_surface_lut_requirement(self):
        sweep = self.prepare()
        with self.assertRaisesRegex(ValueError, "no finished"):
            sweep.analyze()
        self.configure_sweep({"release.launch.charge_model": ["surface_equilibrium"]})
        with self.assertRaisesRegex(ValueError, "release.launch.charge_model.*surface charging LUT"):
            Sweep(self.config).prepare()

    def test_model_only_and_directory_name_validation(self):
        for name in ("../escape", "/absolute", "", "a/b"):
            config = load_toml(str(self.config))
            config["sweep"]["name"] = name
            with self.subTest(name=name), self.assertRaises(ValueError):
                validate_prepare_config(config)
        _update_drift_config(self.config, {"pipeline": {"release": "beach"}})
        with self.assertRaisesRegex(ValueError, "model"):
            Sweep(self.config)

    def test_run_and_status_base_simulation(self):
        self.fake_executable()
        Workflow(self.config).run()
        self.assertIn("drift run", Workflow(self.config).report()["next_command"])
        self.assertEqual(main(["run", "--config", str(self.config), "--dry-run"]), 0)
        self.assertFalse((self.root / "prepare/jobs/sim").exists())
        self.assertEqual(main(["run", "--config", str(self.config), "--local"]), 0)
        self.assertIn("drift analyze", Workflow(self.config).report()["next_command"])
        self.assertEqual(run_simulation(Workflow(self.config), local=True, dry_run=False), [])
        _update_drift_config(self.config, {"time": {"max_steps": 2}})
        self.assertIn("drift run", Workflow(self.config).report()["next_command"])
        run_simulation(Workflow(self.config), local=True, dry_run=False)
        self.assertTrue(list((self.root / "prepare/archive").glob("dust_output.h5_*")))

    def test_run_requires_base_prepared_and_help_is_short(self):
        self.assertEqual(main(["run", "--config", str(self.config), "--local"]), 1)
        parser = build_parser()
        help_text = parser.format_help()
        self.assertIn("sweep", help_text)
        self.assertNotIn("sweep prepare", help_text)
        for command in ("prepare", "status", "submit", "analyze"):
            self.assertEqual(parser.parse_args(["sweep", command]).sweep_command, command)

    def test_run_with_empty_output_hdf5_uses_directory_default(self):
        self.assertEqual(output_path({}, self.root), self.root / "drift_output/dust_output.h5")
        self.fake_executable()
        _update_drift_config(self.config, {"output": {"hdf5": ""}})
        Workflow(self.config).run()
        run_simulation(Workflow(self.config), local=True, dry_run=False)
        self.assertTrue((self.root / "output/dust_output.h5").is_file())
        self.assertIn("drift analyze", Workflow(self.config).report()["next_command"])

    def test_local_run_preserves_inherited_pmi_channel(self):
        self.fake_executable(require_pmi=True)
        Workflow(self.config).run()
        with tempfile.TemporaryFile() as channel:
            channel.write(b"X")
            channel.seek(0)
            with patch.dict(os.environ, {"PMI_FD": str(channel.fileno())}):
                run_simulation(Workflow(self.config), local=True, dry_run=False)
        self.assertIn("drift analyze", Workflow(self.config).report()["next_command"])

    def test_toml_roundtrip_tables_lists_and_strings(self):
        path = self.root / "roundtrip.toml"
        config = {"launch": {"local_selector": {"angle_bins": [{"max_angle_deg": 60., "model": "illuminated"}]}},
                  "sweep": {"parameters": {"release.launch.speed": [0.1, 0.2]}},
                  "value": 'line1\nline2 " \\'}
        write_toml(path, config)
        self.assertEqual(load_toml(str(path)), config)


if __name__ == "__main__":
    unittest.main()
