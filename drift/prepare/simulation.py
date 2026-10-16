"""Base drift-sim jobs using the same launcher and completion records as prepare."""
from __future__ import annotations

import shlex
from pathlib import Path

from .state import config_fingerprint, file_fingerprint, read_json, write_json
from .workflow_jobs import job_record, register_job, submit_jobs, write_job_script


def sim_command(config: dict, root: Path, config_path: Path, *, executable_root: Path | None = None) -> str:
    settings = config.get("jobs", {}).get("sim", {})
    executable = settings.get("executable", "drift-sim")
    if "/" in executable:
        executable = str(((executable_root or root) / Path(executable).expanduser()).resolve())
    prefix = settings.get("run_prefix", "").strip()
    command = " ".join(part for part in (prefix, shlex.quote(executable), shlex.quote(str(config_path))) if part)
    return f"cd {shlex.quote(str(root))}\n{command}"


def output_path(config: dict, root: Path) -> Path:
    output = config.get("output", {})
    # The runtime treats an explicitly empty hdf5 path as the directory default.
    path = output.get("hdf5") or str(Path(output.get("directory", "drift_output")) / "dust_output.h5")
    return (root / path).resolve()


def sim_specification(workflow, report: dict) -> dict:
    config = {k: v for k, v in workflow.config.items() if k not in
              {"sweep", "pipeline", "oml", "vdist", "vdist_velocity_range", "beach_cases", "jobs"}}
    return {"config": config, "command": sim_command(workflow.config, workflow.root, workflow.config_path),
            "products": {p["path"]: file_fingerprint(Path(p["path"])) for p in report["products"]}}


def simulation_status(workflow, report: dict) -> dict | None:
    directory = workflow.root / "prepare/jobs/sim"
    if not (directory / "job.json").is_file():
        return None
    job = job_record(directory)
    fingerprint = config_fingerprint(sim_specification(workflow, report))
    job["stale"] = read_json(directory / "input.json").get("fingerprint") != fingerprint
    return job


def run_simulation(workflow, *, local: bool, dry_run: bool) -> list[str]:
    report = workflow.report()
    if report["pending"]:
        raise ValueError("base products are missing or stale; run drift prepare / submit / build first")
    directory = workflow.root / "prepare/jobs/sim"
    specification = sim_specification(workflow, report)
    fingerprint = config_fingerprint(specification)
    job = simulation_status(workflow, report)
    fresh = job is not None and not job["stale"]
    if not fresh:
        if job and job["status"] == "submitted":
            raise ValueError("base simulation has changed while submitted; wait for it to finish before drift run")
        # Dry-run validates the launcher without changing scripts, outputs or state.
        if not dry_run:
            workflow.archive(directory)
            workflow.archive(output_path(workflow.config, workflow.root))
            command = sim_command(workflow.config, workflow.root, workflow.config_path)
            write_job_script(directory, command)
            register_job(directory, kind="sim", step="sim", expected=[output_path(workflow.config, workflow.root)],
                         require_completion=True)
            write_json(directory / "input.json", {"fingerprint": fingerprint, "inputs": specification})
        job = {"name": "sim", "kind": "sim", "job_dir": str(directory), "status": "not submitted"}
    return submit_jobs([job], settings=workflow.config.get("jobs", {}), local=local, dry_run=dry_run)
