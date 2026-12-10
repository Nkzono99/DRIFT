"""Model-only parameter sweeps sharing the base workspace's prepared products."""
from __future__ import annotations

import csv
import json
import shlex
from collections import Counter
from copy import deepcopy
from pathlib import Path

from drift.config import write_toml
from drift.io.hdf5_schema import validate_charging_lut_schema, validate_field_snapshot_schema
from .simulation import sim_command
from .state import config_fingerprint, file_fingerprint, read_json, timestamp, write_json
from .state_workflow import Workflow
from .sweep_config import expand_parameters, set_path, sweep_settings, validate_key
from .workflow_dag import needs_surface_lut
from .workflow_jobs import job_record, register_job, submit_jobs, write_job_script


class Sweep:
    def __init__(self, config_path: str | Path = "drift.toml"):
        self.base = Workflow(config_path)
        if self.base.pipeline.release != "model":
            raise ValueError('drift sweep requires [pipeline] release = "model" (levels 0–2)')
        self.settings = sweep_settings(self.base.config)
        self.root = self.base.root / "sweeps" / self.settings["name"]
        self.manifest = read_json(self.root / "sweep.json")
        self.parameters = self.settings["parameters"]
        for key, values in self.parameters.items():
            validate_key(key, values, self.base.config, self.base.release_config)
        self.combinations = expand_parameters(self.parameters, self.settings["mode"])

    def shared_products(self) -> tuple[dict, list[str]]:
        report = self.base.report()
        required = [step for step in report["steps"] if step["category"] in {"fields", "charging"}]
        problems = [f"{step['name']}: {step['status']} ({step['message']})" for step in required if step["status"] != "done"]
        if not self.base.state_path.is_file():
            problems.append("base workspace has not been prepared")
        products = {str(self.base.field): file_fingerprint(self.base.field)}
        for product in report["products"]:
            if any(step["name"] == product["step"] for step in required):
                products[product["path"]] = file_fingerprint(Path(product["path"]))
        if not self.base.field.is_file():
            problems.append(f"missing field snapshot: {self.base.field}")
        return products, problems

    def case_configs(self, directory: Path, parameters: dict) -> tuple[dict, dict]:
        config, release = deepcopy(self.base.config), deepcopy(self.base.release_config)
        for key, value in parameters.items():
            prefix, *parts = key.split(".")
            set_path(config if prefix == "drift" else release, parts, value)
        for section, keys in (("fields", ("field_snapshot", "plasma_toml", "emses_output_directory")),
                              ("charging", ("charging_lut", "surface_charging_lut")),
                              ("photoemission", ("plasma_toml",))):
            for key in keys:
                value = config.get(section, {}).get(key)
                if value:
                    config[section][key] = str(self.base.path(value))
        config.setdefault("fields", {})["field_snapshot"] = str(self.base.field)
        config.setdefault("source", {})["release_kernels"] = "products/release_kernels.h5"
        config.setdefault("output", {}).update(directory=str(directory / "output"),
                                                hdf5=str(directory / "output/dust_output.h5"))
        for key in ("sweep", "oml", "vdist", "vdist_velocity_range", "beach_cases", "jobs"):
            config.pop(key, None)
        config["pipeline"] = {"fields": "file", "charging": "fixed" if self.base.pipeline.charging == "fixed" else "file",
                              "release": "file", "release_config": "release_kernel.toml"}
        return config, release

    def plan(self) -> tuple[list[dict], dict, list[str]]:
        products, problems = self.shared_products()
        registry = dict(self.manifest.get("registry", {}))
        next_id = max((int(name.split("_")[1]) for name in registry.values()), default=-1) + 1
        cases = []
        for parameters in self.combinations:
            identity = config_fingerprint(parameters)
            if identity not in registry:
                registry[identity] = f"case_{next_id:04d}"
                next_id += 1
            name = registry[identity]
            directory = self.root / name
            config, release = self.case_configs(directory, parameters)
            if needs_surface_lut(release):
                surface = str(self.base.lut("surface"))
                if surface not in products or products[surface].get("missing"):
                    problems.append("release.launch.charge_model / release.source.use_charging_lut_release_gate: "
                                    "a fresh shared surface charging LUT is required; enable it in the base release config "
                                    "and run drift prepare / build first")
            command = sim_command(self.base.config, directory, directory / "drift.toml", executable_root=self.base.root)
            inputs = {"version": 1, "config": config, "release_config": release, "products": products, "command": command}
            fingerprint = config_fingerprint(inputs)
            previous = read_json(directory / "case.json")
            outputs = [directory / name for name in ("drift.toml", "release_kernel.toml", "products/release_kernels.h5", "job.sh", "job.json")]
            fresh = (previous.get("fingerprint") == fingerprint and
                     previous.get("outputs") == {str(p): file_fingerprint(p) for p in outputs})
            job = job_record(directory) if (directory / "job.json").is_file() else {}
            status = job.get("status", "not submitted")
            if not fresh or problems:
                status = "pending"
            elif status == "not submitted":
                status = "pending"
            elif status == "missing output":
                status = "failed"
            cases.append(dict(id=name, parameters=parameters, directory=directory, config=config, release=release,
                              command=command, fingerprint=fingerprint, inputs=inputs, outputs=outputs,
                              fresh=fresh, status=status, job=job))
        manifest = {"schema": "drift.sweep", "version": 1, "registry": registry,
                    "cases": [{"id": case["id"], "parameters": case["parameters"]} for case in cases]}
        return cases, manifest, list(dict.fromkeys(problems))

    def archive_case(self, case: dict) -> None:
        directory = case["directory"]
        if directory.exists():
            archive = self.root / "archive"
            archive.mkdir(exist_ok=True)
            directory.rename(archive / (case["id"] + "_" + timestamp().replace(":", "-")))

    def prepare(self) -> list[str]:
        from .release import build_simple_release_kernel

        cases, manifest, problems = self.plan()
        if problems:
            raise ValueError("sweep requires fresh shared products; run drift prepare / build first:\n" + "\n".join(problems))
        if not self.base.release_path.is_file():
            raise ValueError(f"missing base release config: {self.base.release_path}")
        for case in cases:
            if not case["fresh"] and case["job"].get("status") == "submitted":
                raise ValueError(f"{case['id']} has changed while submitted; wait for it to finish before preparing")
        validate_field_snapshot_schema(self.base.field)
        for path in cases[0]["inputs"]["products"]:
            if path != str(self.base.field) and path.endswith(".h5"):
                validate_charging_lut_schema(path)
        self.root.mkdir(parents=True, exist_ok=True)
        changed = []
        for case in cases:
            if case["fresh"]:
                continue
            self.archive_case(case)
            directory = case["directory"]
            (directory / "products").mkdir(parents=True)
            write_toml(directory / "drift.toml", case["config"])
            write_toml(directory / "release_kernel.toml", case["release"])
            try:
                build_simple_release_kernel(field_path=str(self.base.field), config_path=str(directory / "release_kernel.toml"),
                    output_path=str(directory / "products/release_kernels.h5"),
                    charging_lut_path=str(self.base.lut("surface")) if needs_surface_lut(case["release"]) else None)
            except (ValueError, TypeError, KeyError) as exc:
                raise ValueError(f"{case['id']} sweep parameters {case['parameters']}: {exc}") from exc
            write_job_script(directory, case["command"])
            register_job(directory, kind="sim", step="sim", expected=[directory / "output/dust_output.h5"], require_completion=True)
            write_json(directory / "case.json", {"id": case["id"], "parameters": case["parameters"],
                       "fingerprint": case["fingerprint"], "inputs": case["inputs"], "prepared_at": timestamp(),
                       "outputs": {str(p): file_fingerprint(p) for p in case["outputs"]}})
            changed.append(case["id"])
        if manifest != self.manifest:
            write_json(self.root / "sweep.json", manifest)
        self.manifest = manifest
        _write_csv(self.root / "cases.csv", manifest["cases"], sorted(self.parameters))
        # Cross-case products must never describe an older active case set.
        if changed or manifest != read_json(self.root / "analysis.json").get("sweep"):
            (self.root / "summary.csv").unlink(missing_ok=True)
            for filename in read_json(self.root / "analysis.json").get("figures", []):
                if Path(filename).name == filename:
                    (self.root / "figures" / filename).unlink(missing_ok=True)
            (self.root / "analysis.json").unlink(missing_ok=True)
        return changed

    def report(self) -> dict:
        cases, manifest, problems = self.plan()
        counts = Counter(case["status"] for case in cases)
        prepared = manifest == self.manifest and all(case["fresh"] for case in cases) and not problems
        suffix = f" --config {shlex.quote(str(self.base.config_path))}" if self.base.config_path != Path.cwd() / "drift.toml" else ""
        if not prepared:
            next_command = "drift sweep prepare" + suffix
        elif counts["pending"] or counts["failed"]:
            next_command = "drift sweep submit" + suffix
        elif counts["submitted"]:
            next_command = "drift sweep status" + suffix
        else:
            next_command = "drift sweep analyze" + suffix
        return {"name": self.settings["name"], "counts": {key: counts[key] for key in ("pending", "submitted", "done", "failed")},
                "next_command": next_command, "prepared": prepared, "problems": problems}

    def submit(self, *, local: bool, dry_run: bool) -> list[str]:
        report = self.report()
        if not report["prepared"]:
            raise ValueError("sweep cases or shared products are missing/stale; run drift sweep prepare first")
        cases, _, _ = self.plan()
        return submit_jobs([case["job"] for case in cases], settings=self.base.config.get("jobs", {}),
                           local=local, dry_run=dry_run)

    def analyze(self) -> dict:
        from .sweep_analysis import analyze_sweep
        return analyze_sweep(self)


def _write_csv(path: Path, records: list[dict], parameters: list[str], diagnostics: list[str] = ()) -> None:
    import io
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=["case_id", *parameters, *diagnostics], lineterminator="\n")
    writer.writeheader()
    for record in records:
        values = {key: json.dumps(value) if isinstance(value, (list, dict)) else value for key, value in record["parameters"].items()}
        writer.writerow({"case_id": record["id"], **values, **record.get("diagnostics", {})})
    text = stream.getvalue()
    if not path.is_file() or path.read_text(encoding="utf-8") != text:
        path.write_text(text, encoding="utf-8", newline="")


def main(args) -> int:
    sweep = Sweep(args.config)
    if args.sweep_command == "prepare":
        changed = sweep.prepare()
        print("prepared: " + (", ".join(changed) if changed else "up to date"))
    elif args.sweep_command == "submit":
        for message in sweep.submit(local=args.local, dry_run=args.dry_run):
            print(message)
    elif args.sweep_command == "analyze":
        print(json.dumps(sweep.analyze()))
    report = sweep.report()
    print(f"sweep {report['name']}: " + ", ".join(f"{name}={count}" for name, count in report["counts"].items()))
    for problem in report["problems"]:
        print(problem)
    print("next: " + report["next_command"])
    return 0
