"""The runops adapter (drift/runops_adapter.py).

``render_inputs`` needs runops (``runops.adapters.toml_override``) and is skipped without
it; the other hooks run with the standard library only.
"""
from __future__ import annotations

import importlib.util
import subprocess
import sys
import tempfile
import tomllib
import unittest
from pathlib import Path
from types import SimpleNamespace

from drift.prepare.presets import workspace_templates
from drift.runops_adapter import INPUT, TEMPLATE, Adapter, agent_context_path

HAS_RUNOPS = importlib.util.find_spec("runops") is not None


def write_diagnostics(directory: Path, rank: int = 0, world_size: int = 1) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "drift_diagnostics.txt").write_text(
        f"particle_count=10\nmpi_rank={rank}\nmpi_world_size={world_size}\nmax_steps=100\n",
        encoding="utf-8",
    )


class RunDirTestCase(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.root = Path(self._tmp.name)
        self.run_dir = self.root / "R1"
        (self.run_dir / "input").mkdir(parents=True)
        (self.run_dir / "work").mkdir()
        self.adapter = Adapter()

    def tearDown(self):
        self._tmp.cleanup()

    def write_input(self, text: str) -> Path:
        path = self.run_dir / INPUT
        path.write_text(text, encoding="utf-8")
        return path


class StatusTests(RunDirTestCase):
    def test_single_rank_completed_from_diagnostics(self):
        self.write_input("[parallel]\nnodes = [1, 1, 1]\n")
        write_diagnostics(self.run_dir / "work" / "latest")
        self.assertEqual(self.adapter.detect_status(self.run_dir), "completed")

    def test_every_rank_needs_diagnostics(self):
        self.write_input("[parallel]\nnodes = [2, 1, 1]\n")
        latest = self.run_dir / "work" / "latest"
        write_diagnostics(latest / "rank_000000", 0, 2)
        self.assertEqual(self.adapter.detect_status(self.run_dir), "failed")
        write_diagnostics(latest / "rank_000001", 1, 2)
        self.assertEqual(self.adapter.detect_status(self.run_dir), "completed")

    def test_truncated_diagnostics_is_not_complete(self):
        self.write_input("[parallel]\nnodes = [1, 1, 1]\n")
        latest = self.run_dir / "work" / "latest"
        latest.mkdir(parents=True)
        (latest / "drift_diagnostics.txt").write_text("particle_count=10\n", encoding="utf-8")
        self.assertEqual(self.adapter.detect_status(self.run_dir), "failed")

    def test_unreadable_input_uses_recorded_world_size(self):
        self.write_input("not toml [")
        latest = self.run_dir / "work" / "latest"
        write_diagnostics(latest / "rank_000000", 0, 2)
        self.assertEqual(self.adapter.detect_status(self.run_dir), "failed")
        write_diagnostics(latest / "rank_000001", 1, 2)
        self.assertEqual(self.adapter.detect_status(self.run_dir), "completed")

    def test_logs_without_diagnostics_failed_and_empty_work_unknown(self):
        self.write_input("[parallel]\nnodes = [1, 1, 1]\n")
        self.assertEqual(self.adapter.detect_status(self.run_dir), "unknown")
        (self.run_dir / "work" / "stderr.1.log").write_text("ERROR STOP\n", encoding="utf-8")
        self.assertEqual(self.adapter.detect_status(self.run_dir), "failed")

    def test_missing_work_is_unknown(self):
        (self.run_dir / "work").rmdir()
        self.assertEqual(self.adapter.detect_status(self.run_dir), "unknown")


class HookTests(RunDirTestCase):
    def test_build_command(self):
        runtime = SimpleNamespace(executable=Path("/opt/drift/bin/drift-sim"))
        self.assertEqual(
            self.adapter.build_command(runtime, self.run_dir),
            ["/opt/drift/bin/drift-sim", "input/drift.toml"],
        )
        self.assertEqual(
            self.adapter.build_command(SimpleNamespace(executable=""), self.run_dir),
            ["drift-sim", "input/drift.toml"],
        )

    def test_keep_patterns_cover_diagnostics(self):
        patterns = self.adapter.keep_patterns()
        self.assertIn("latest/drift_diagnostics.txt", patterns)
        self.assertIn("latest/rank_*/drift_diagnostics.txt", patterns)

    def test_case_template_matches_level0_runtime_preset(self):
        template = tomllib.loads(self.adapter.case_template()["drift.toml"])
        preset = tomllib.loads(workspace_templates(0)[0])
        for name in ("pipeline", "jobs"):
            preset.pop(name)
        for section, key in (("fields", "field_snapshot"), ("source", "release_kernels")):
            self.assertTrue(Path(template[section].pop(key)).is_absolute())
            preset[section].pop(key)
        self.assertEqual(template, preset)

    def test_agent_context_ships_a_skill(self):
        context = agent_context_path()
        self.assertIsNotNone(context)
        self.assertEqual(self.adapter.agent_context_dir(), context)
        skill = context / "skills" / "drift-runops" / "SKILL.md"
        self.assertTrue(skill.read_text(encoding="utf-8").startswith("---\nname: drift-runops\n"))

    def test_validate_params(self):
        warnings = self.adapter.validate_params(
            {
                "time.max_steps": 10,
                "parallel.nodes": [2, 1, 1],
                "charging.mode": "stochastic",
                "fields.field_snapshot": "/abs/field_snapshot.h5",
                "time.max_step": 10,
                "domain.upper": [1.0, 1.0, 3.0],
                "output.directory": "x",
                "vdist.batch_size": 8,
            }
        )
        text = "\n".join(warnings)
        self.assertEqual(len(warnings), 4, text)
        for key in ("time.max_step", "domain.upper", "output.directory", "vdist.batch_size"):
            self.assertIn(repr(key), text)

    def test_adapter_module_imports_without_heavy_dependencies(self):
        code = (
            "import sys; import drift.runops_adapter; "
            "heavy = {'numpy', 'h5py', 'scipy', 'matplotlib', 'emout', 'beach'}; "
            "print(sorted(heavy & {m.split('.')[0] for m in sys.modules}))"
        )
        result = subprocess.run(
            [sys.executable, "-c", code], capture_output=True, text=True, check=True,
            cwd=Path(__file__).resolve().parents[1],
        )
        self.assertEqual(result.stdout.strip(), "[]")


class CheckInputsTests(RunDirTestCase):
    def write_manifest(self, executable: str, job: str) -> None:
        (self.run_dir / "manifest.toml").write_text(
            f'[simulator]\nname = "drift"\nexecutable = "{executable}"\n\n[job]\n{job}\n',
            encoding="utf-8",
        )

    def test_consistent_run_has_no_problems(self):
        self.write_input("[parallel]\nnodes = [2, 2, 1]\n")
        self.write_manifest("/opt/drift/bin/drift-sim", "ntasks = 4")
        self.assertEqual(self.adapter.check_inputs(self.run_dir), [])

    def test_python_cli_executable_is_a_problem(self):
        self.write_input("[parallel]\nnodes = [1, 1, 1]\n")
        self.write_manifest("/proj/.venv/bin/drift", "processes = 1")
        problems = self.adapter.check_inputs(self.run_dir)
        self.assertEqual(len(problems), 1)
        self.assertIn("Python CLI", problems[0])

    def test_rank_mismatch_is_a_problem(self):
        self.write_input("[parallel]\nnodes = [2, 1, 1]\n")
        self.write_manifest("/opt/drift/bin/drift-sim", "processes = 4")
        problems = self.adapter.check_inputs(self.run_dir)
        self.assertEqual(len(problems), 1)
        self.assertIn("multiply to 2 but the job starts 4", problems[0])

    def test_unknown_rank_count_is_not_checked(self):
        self.write_input("[parallel]\nnodes = [2, 1, 1]\n")
        self.write_manifest("/opt/drift/bin/drift-sim", 'walltime = "1:00:00"')
        self.assertEqual(self.adapter.check_inputs(self.run_dir), [])


@unittest.skipUnless(HAS_RUNOPS, "runops is not installed")
class RenderTests(RunDirTestCase):
    def setUp(self):
        super().setUp()
        self.snapshot = self.run_dir / "input" / "inputs" / "field_snapshot.h5"
        self.snapshot.parent.mkdir()
        self.snapshot.write_bytes(b"")
        self.kernels = self.root / "workspace" / "products" / "release_kernels.h5"
        self.kernels.parent.mkdir(parents=True)
        self.kernels.write_bytes(b"")
        self.write_input(
            "[fields]\n"
            'field_snapshot = "inputs/field_snapshot.h5"\n'
            "electric = [0.0, 0.0, 0.0]\n"
            "\n[source]\n"
            f'release_kernels = "{self.kernels}"\n'
            "\n[output]\n"
            'directory = "output"\n'
            'hdf5 = "results/custom.h5"\n'
            "\n[parallel]\n"
            "nodes = [1, 1, 1]\n"
            "\n[jobs.sim]\n"
            'executable = "drift-sim"\n'
        )

    def test_params_and_output_in_one_line_per_key(self):
        written = self.adapter.render_inputs(
            {"time.max_steps": 50, "fields.electric": [0.0, 0.0, -1.0]}, self.run_dir
        )
        self.assertEqual(written, [INPUT])
        text = (self.run_dir / INPUT).read_text(encoding="utf-8")
        config = tomllib.loads(text)
        self.assertEqual(config["time"]["max_steps"], 50)
        self.assertEqual(config["output"]["directory"], "../work/latest")
        self.assertEqual(config["output"]["hdf5"], "../work/latest/custom.h5")
        self.assertEqual(config["jobs"]["sim"]["executable"], "drift-sim")
        # drift-sim reads drift.toml line by line: an array must stay on its key's line.
        self.assertIn("electric = [0.0, 0.0, -1.0]", text.splitlines())
        self.assertIn("nodes = [1, 1, 1]", text.splitlines())

    def test_empty_hdf5_stays_empty(self):
        self.adapter.render_inputs({"output.hdf5": ""}, self.run_dir)
        config = tomllib.loads((self.run_dir / INPUT).read_text(encoding="utf-8"))
        self.assertEqual(config["output"]["hdf5"], "")

    def test_missing_relative_product_is_refused(self):
        self.snapshot.unlink()
        with self.assertRaisesRegex(ValueError, "fields.field_snapshot.*input/"):
            self.adapter.render_inputs({}, self.run_dir)

    def test_missing_absolute_product_is_refused(self):
        with self.assertRaisesRegex(ValueError, "charging.charging_lut.*does not exist"):
            self.adapter.render_inputs(
                {"charging.charging_lut": str(self.root / "missing.h5")}, self.run_dir
            )

    def test_field_snapshot_is_required(self):
        with self.assertRaisesRegex(ValueError, "fields.field_snapshot must name"):
            self.adapter.render_inputs({"fields.field_snapshot": ""}, self.run_dir)

    def test_long_product_path_is_refused(self):
        long_dir = self.root / ("d" * 120) / ("e" * 120)
        long_dir.mkdir(parents=True)
        product = long_dir / "release_kernels.h5"
        product.write_bytes(b"")
        with self.assertRaisesRegex(ValueError, "at most 256 characters"):
            self.adapter.render_inputs({"source.release_kernels": str(product)}, self.run_dir)

    def test_template_renders_once_products_exist(self):
        self.write_input(TEMPLATE.replace("/path/to/workspace", str(self.root / "workspace")))
        (self.root / "workspace" / "inputs").mkdir()
        (self.root / "workspace" / "inputs" / "field_snapshot.h5").write_bytes(b"")
        self.adapter.render_inputs({}, self.run_dir)
        config = tomllib.loads((self.run_dir / INPUT).read_text(encoding="utf-8"))
        self.assertEqual(config["output"]["directory"], "../work/latest")

    def test_template_placeholders_are_refused(self):
        self.write_input(TEMPLATE)
        with self.assertRaisesRegex(ValueError, "/path/to/workspace"):
            self.adapter.render_inputs({}, self.run_dir)


if __name__ == "__main__":
    unittest.main()
