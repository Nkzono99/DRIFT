"""Uniform external job metadata, status, and launcher handling."""
from __future__ import annotations

import re
import os
import shlex
import subprocess
import sys
from pathlib import Path

from .state import read_json, timestamp, write_json


def write_job_script(directory: Path, command: str, *, python_free: bool = False) -> None:
    """Record execution completion even for asynchronously launched jobs."""
    directory.mkdir(parents=True, exist_ok=True)
    finish = (f'code=$?; {shlex.quote(sys.executable)} -m drift.prepare.workflow_jobs finish '
              f'{shlex.quote(str(directory))} "$code"; exit "$code"')
    if python_free:
        marker = shlex.quote(str(directory / "exit_code"))
        finish = f'code=$?; printf "%s\\n" "$code" > {marker}.tmp; mv {marker}.tmp {marker}; exit "$code"'
    script = directory / "job.sh"
    script.write_text("#!/usr/bin/env bash\nset -euo pipefail\ntrap " + shlex.quote(finish) +
                      " EXIT\n" + command + "\n", encoding="utf-8")
    script.chmod(0o755)


def finish_job(directory: Path, code: int) -> None:
    update_status(directory, {"returncode": code, "finished_at": timestamp(), "status": "failed" if code else "done"})


def update_status(directory: Path, values: dict, *, reset: bool = False) -> dict:
    # A short scheduler job may finish before the submitting process records its
    # launcher output. Merge under a lock so neither writer loses the other's data.
    with (directory / "status.lock").open("a") as lock:
        if os.name == "posix":
            import fcntl
            fcntl.flock(lock, fcntl.LOCK_EX)
        record = {} if reset else read_json(directory / "status.json")
        record.update(values)
        write_json(directory / "status.json", record)
    return record


def register_job(directory: Path, *, kind: str, step: str, expected: list[Path], require_completion: bool = False) -> None:
    (directory / "log").mkdir(parents=True, exist_ok=True)
    write_json(directory / "job.json", {
        "name": directory.name, "kind": kind, "step": step,
        "job_dir": str(directory), "expected_outputs": [str(p) for p in expected],
        "require_completion": require_completion,
    })


def jobs_for_steps(root: Path, steps: set[str]) -> list[dict]:
    jobs = []
    for path in sorted((root / "prepare/jobs").glob("*/job.json")):
        job = read_json(path)
        if job["step"] not in steps:
            continue
        jobs.append(job_record(Path(job["job_dir"])))
    return jobs


def job_record(directory: Path) -> dict:
    """Read one common job, including jobs outside prepare/jobs/."""
    job = read_json(directory / "job.json")
    submission = read_json(directory / "status.json")
    if (directory / "exit_code").is_file():
        submission.update(returncode=int((directory / "exit_code").read_text().strip()), status="done")
    missing = [p for p in job["expected_outputs"] if not Path(p).is_file()]
    progress = {}
    batch = read_json(directory / "input.json")
    if "target_count" in batch and "chunk_size" in batch:
        from .vdist.batch_workflow import result_files
        missing = [str(p) for p in result_files({**batch, "job_dir": str(directory)}) if not p.is_file()]
        starts = range(0, batch["target_count"], batch["chunk_size"])
        progress = {"chunks_total": len(starts), "chunks_done": sum(
            (directory / f"out/chunk_{start:09d}.done").is_file() for start in starts)}
    completed = bool(submission.get("finished_at") or submission.get("status") == "done")
    if job.get("require_completion") and submission.get("returncode", 0) != 0:
        status = "failed"
    elif not missing and (not job.get("require_completion") or completed):
        status = "done"
    elif submission.get("returncode", 0) != 0:
        status = "failed"
    elif submission.get("finished_at") or submission.get("status") == "done":
        status = "missing output"
    elif submission.get("submitted_at"):
        status = "submitted"
    else:
        status = "not submitted"
    return {**job, "status": status, "missing_outputs": missing, "submission": submission, **progress}


def launcher_command(job: dict, template: str | None, local: bool) -> str:
    directory = Path(job["job_dir"])
    script = directory / "job.sh"
    if local:
        return "bash " + shlex.quote(str(script))
    if not template or not template.strip():
        raise ValueError(
            f"[jobs.{job['kind']}] launcher_template is required; set it or use --local.\n"
            'KUDPC: launcher_template = "tssrun -p <partition> -t 1:00:00 --rsc p=1:t=8:c=8 bash {job_sh_q}"\n'
            'Slurm: launcher_template = "sbatch {job_sh_q}"')
    try:
        return template.format(job_sh=str(script), job_sh_q=shlex.quote(str(script)),
                               job_dir=str(directory), job_dir_q=shlex.quote(str(directory)), name=job["name"])
    except (KeyError, ValueError) as exc:
        raise ValueError(f"invalid [jobs.{job['kind']}] launcher_template: {exc}") from exc


def inherited_pmi_fds() -> tuple[int, ...]:
    """Keep Slurm's PMI channel open when a local job inherits its MPI step."""
    if os.name == "posix" and "PMI_FD" in os.environ:
        try:
            descriptor = int(os.environ["PMI_FD"])
            os.fstat(descriptor)
            return (descriptor,)
        except (ValueError, OSError):
            pass
    return ()


def submit_jobs(jobs: list[dict], *, settings: dict, local: bool, dry_run: bool) -> list[str]:
    pending = [job for job in jobs if job["status"] in {"not submitted", "failed", "missing output"}]
    # Validate every launcher before starting any job.
    commands = [(job, launcher_command(job, settings.get(job["kind"], {}).get("launcher_template"), local))
                for job in pending]
    messages = []
    for job, command in commands:
        directory = Path(job["job_dir"])
        if dry_run:
            messages.append(f"dry-run {job['name']}: {command}")
            continue
        # A previous Python-free attempt must not mask an asynchronous retry
        # as failed/missing-output while the new scheduler job is running.
        (directory / "exit_code").unlink(missing_ok=True)
        (directory / "exit_code.tmp").unlink(missing_ok=True)
        record = {"status": "submitted", "submitted_at": timestamp(), "command": command, "local": local}
        update_status(directory, record, reset=True)
        result = subprocess.run(command, shell=True, executable="/bin/bash", cwd=directory,
                                text=True, capture_output=True, pass_fds=inherited_pmi_fds())
        record = dict(launcher_returncode=result.returncode, stdout=result.stdout, stderr=result.stderr,
                      scheduler_output=result.stdout + result.stderr)
        if local or result.returncode:
            record["returncode"] = result.returncode
        match = re.search(r"(?:Submitted batch job\s+|\bjob(?:_id| id)?\s*[:=]\s*)(\d+)",
                          result.stdout, re.IGNORECASE)
        if match:
            record["job_id"] = match.group(1)
        if local or result.returncode:
            record["finished_at"] = timestamp()
            record["status"] = "failed" if result.returncode else "done"
        update_status(directory, record)
        (directory / "log/launcher.stdout").write_text(result.stdout, encoding="utf-8")
        (directory / "log/launcher.stderr").write_text(result.stderr, encoding="utf-8")
        messages.append(f"submitted {job['name']}: {command}")
        if result.returncode:
            raise ValueError(f"job {job['name']} failed ({result.returncode}): {result.stderr.strip()}; see {directory / 'log'}")
    return messages


if __name__ == "__main__":
    if len(sys.argv) != 4 or sys.argv[1] != "finish":
        raise SystemExit("usage: python -m drift.prepare.workflow_jobs finish JOB_DIR EXIT_CODE")
    finish_job(Path(sys.argv[2]), int(sys.argv[3]))
