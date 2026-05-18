from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Optional

from drift.cli.build_charging_table import build_charging_table
from drift.cli.build_field_table import build_field_table
from drift.cli.build_launch_table import build_launch_table
from drift.cli.build_release_kernel import build_simple_release_kernel
from drift.cli.build_surface_table import build_surface_table
from drift.cli.build_vdist_jobs import build_vdist_jobs
from drift.cli.build_vdist_runlist import build_vdist_runlist
from drift.cli.collect_vdist_currents import collect_vdist_currents
from drift.cli.import_vdist_currents import import_vdist_currents
from drift.cli.run import _load_toml, _section
from drift.cli.run_vdist_runlist import run_vdist_runlist
from drift.io.mpiemses import load_mpiemses_field_snapshot


def prepare_phase(
    *,
    config_path: str,
    output_directory: str,
    mpiemses_output: Optional[str] = None,
    plasma_toml: Optional[str] = None,
    field_path: Optional[str] = None,
    charging_lut_path: Optional[str] = None,
    release_kernel_path: Optional[str] = None,
    beach_path: Optional[str] = None,
    release_config_path: Optional[str] = None,
    vdist_targets: str = "surface",
    vdist_command_template: Optional[str] = None,
    vdist_workdir: Optional[str] = None,
    vdist_psi_grid: Optional[list[float]] = None,
    execute: bool = False,
    run_vdist: bool = False,
    n_particles: Optional[int] = None,
) -> dict[str, Any]:
    config_file = Path(config_path).resolve()
    config = _load_toml(str(config_file))
    base_dir = config_file.parent
    output = Path(output_directory).resolve()
    output.mkdir(parents=True, exist_ok=True)

    mpiemses = _section(config, "mpiemses")
    fields = _section(config, "fields")
    charging = _section(config, "charging")
    source = _section(config, "source")
    release = _section(config, "release")
    beach = _section(config, "beach_postprocess")
    prepare = _section(config, "prepare")
    vdist = _section(config, "vdist")

    emses_dir = _resolve_optional(mpiemses_output, base_dir) or _resolve_optional(
        mpiemses.get("output_directory"),
        base_dir,
    )
    plasma = _resolve_optional(plasma_toml, base_dir) or _resolve_optional(mpiemses.get("plasma_toml"), base_dir)
    field = _resolve_optional(field_path, base_dir) or _resolve_optional(fields.get("field_snapshot"), base_dir)
    charging_lut = (
        _resolve_optional(charging_lut_path, base_dir)
        or _resolve_optional(charging.get("charging_lut"), base_dir)
        or _resolve_optional(charging.get("lut"), base_dir)
    )
    release_kernel = (
        _resolve_optional(release_kernel_path, base_dir)
        or _resolve_optional(source.get("release_kernel"), base_dir)
        or _resolve_optional(release.get("kernel"), base_dir)
    )
    beach_history = (
        _resolve_optional(beach_path, base_dir)
        or _resolve_optional(prepare.get("beach"), base_dir)
        or _resolve_optional(beach.get("charge_history"), base_dir)
    )
    release_config = (
        _resolve_optional(release_config_path, base_dir)
        or _resolve_optional(prepare.get("release_config"), base_dir)
        or _resolve_optional(release.get("config"), base_dir)
    )
    if vdist_command_template is None and vdist.get("command_template") is not None:
        vdist_command_template = str(vdist.get("command_template"))
    if vdist_workdir is None and vdist.get("workdir") is not None:
        vdist_workdir = str(vdist.get("workdir"))
    if vdist_psi_grid is None:
        vdist_psi_grid = _float_list(vdist.get("psi_grid", vdist.get("psi")))

    generated_field = output / "field_snapshot.h5"
    generated_release = output / "release_kernel.h5"
    field_for_tables = field
    manifest: dict[str, Any] = {
        "schema": "drift.prepare_manifest",
        "version": "0.1.0-dev",
        "config": str(config_file),
        "execute": bool(execute),
        "run_vdist": bool(run_vdist),
        "inputs": {
            "mpiemses_output": _string_or_none(emses_dir),
            "plasma_toml": _string_or_none(plasma),
            "field_snapshot": _string_or_none(field),
            "charging_lut": _string_or_none(charging_lut),
            "release_kernel": _string_or_none(release_kernel),
            "beach": _string_or_none(beach_history),
            "release_config": _string_or_none(release_config),
        },
        "outputs": {
            "field_snapshot": str(generated_field if emses_dir is not None else field) if field or emses_dir else None,
            "release_kernel": str(generated_release if release_kernel is None else release_kernel),
            "field_table": str(output / "field_table.csv"),
            "surface_table": str(output / "surface_table.csv"),
            "vdist_jobs": str(output / "vdist_jobs.csv"),
            "vdist_runlist": str(output / "vdist_runlist.csv"),
            "vdist_workdir": str(_vdist_workdir_for_manifest(output, vdist_workdir)),
            "vdist_execution": str(output / "vdist_execution.csv"),
            "vdist_currents": str(output / "vdist_currents.csv"),
            "charging_lut": str(output / "charging_lut.h5") if charging_lut is None else str(charging_lut),
            "charging_table": str(output / "charging_table.csv"),
            "launch_table": str(output / "launch_table.csv"),
            "manifest": str(output / "prepare_manifest.json"),
        },
        "steps": [],
    }

    if emses_dir is not None:
        _record_step(
            manifest,
            name="import_mpiemses_field_snapshot",
            status=_run_if(execute),
            inputs={"output_directory": emses_dir, "plasma_toml": plasma},
            outputs={"field_snapshot": generated_field},
        )
        if execute:
            snapshot = load_mpiemses_field_snapshot(output_directory=emses_dir, plasma_toml=plasma)
            snapshot.write(generated_field)
            field_for_tables = generated_field
            _last_step(manifest)["status"] = "done"

    if field_for_tables is not None:
        _record_step(
            manifest,
            name="build_field_table",
            status=_run_if(execute),
            inputs={"field_snapshot": field_for_tables},
            outputs={"field_table": output / "field_table.csv"},
        )
        _record_step(
            manifest,
            name="build_surface_table",
            status=_run_if(execute),
            inputs={"field_snapshot": field_for_tables},
            outputs={"surface_table": output / "surface_table.csv"},
        )
        if execute:
            build_field_table(field_path=str(field_for_tables), output_path=str(output / "field_table.csv"))
            manifest["steps"][-2]["status"] = "done"
            build_surface_table(field_path=str(field_for_tables), output_path=str(output / "surface_table.csv"))
            manifest["steps"][-1]["status"] = "done"
    else:
        _record_step(
            manifest,
            name="provide_field_snapshot",
            status="missing_input",
            inputs={"field_snapshot": None, "mpiemses_output": emses_dir},
            outputs={"field_snapshot": generated_field},
        )

    if charging_lut is None:
        if field_for_tables is not None:
            _record_step(
                manifest,
                name="build_vdist_jobs",
                status=_run_if(execute),
                inputs={"field_snapshot": field_for_tables, "targets": vdist_targets},
                outputs={"vdist_jobs": output / "vdist_jobs.csv"},
                notes="Use this table to drive vdist-solver-fortran current-phi jobs.",
            )
            if execute:
                build_vdist_jobs(
                    field_path=str(field_for_tables),
                    output_path=str(output / "vdist_jobs.csv"),
                    targets=vdist_targets,
                )
                _last_step(manifest)["status"] = "done"
            _record_step(
                manifest,
                name="build_vdist_runlist",
                status=_run_if(execute),
                inputs={
                    "vdist_jobs": output / "vdist_jobs.csv",
                    "command_template": vdist_command_template,
                    "psi_grid": vdist_psi_grid,
                },
                outputs={
                    "vdist_runlist": output / "vdist_runlist.csv",
                    "vdist_workdir": _vdist_workdir_for_manifest(output, vdist_workdir),
                },
                notes="Each row points to a per-target JSON input and optional command-template expansion.",
            )
            if execute:
                build_vdist_runlist(
                    jobs_path=str(output / "vdist_jobs.csv"),
                    output_path=str(output / "vdist_runlist.csv"),
                    workdir=vdist_workdir,
                    command_template=None if vdist_command_template is None else str(vdist_command_template),
                    psi_grid=vdist_psi_grid,
                )
                _last_step(manifest)["status"] = "done"
            if execute and run_vdist:
                if vdist_command_template is None or str(vdist_command_template).strip() == "":
                    raise ValueError("prepare --run-vdist requires [vdist] command_template or --vdist-command-template")
                _record_step(
                    manifest,
                    name="run_vdist_runlist",
                    status="running",
                    inputs={"vdist_runlist": output / "vdist_runlist.csv"},
                    outputs={"vdist_execution": output / "vdist_execution.csv"},
                    notes="Runs the command column for each vdist target in its workdir.",
                )
                run_vdist_runlist(
                    runlist_path=str(output / "vdist_runlist.csv"),
                    log_path=str(output / "vdist_execution.csv"),
                )
                _last_step(manifest)["status"] = "done"
                _record_step(
                    manifest,
                    name="collect_vdist_currents",
                    status="running",
                    inputs={"vdist_runlist": output / "vdist_runlist.csv"},
                    outputs={"vdist_currents": output / "vdist_currents.csv"},
                    notes="Collects per-target vdist current CSV files into a dense node/psi table.",
                )
                collect_vdist_currents(
                    runlist_path=str(output / "vdist_runlist.csv"),
                    output_path=str(output / "vdist_currents.csv"),
                )
                _last_step(manifest)["status"] = "done"
                _record_step(
                    manifest,
                    name="import_vdist_currents",
                    status="running",
                    inputs={"vdist_currents": output / "vdist_currents.csv"},
                    outputs={"charging_lut": output / "charging_lut.h5"},
                    notes="Converts collected vdist current-density sweeps into canonical charging_lut.h5.",
                )
                import_vdist_currents(
                    input_path=str(output / "vdist_currents.csv"),
                    output_path=str(output / "charging_lut.h5"),
                )
                charging_lut = output / "charging_lut.h5"
                manifest["inputs"]["charging_lut"] = str(charging_lut)
                manifest["outputs"]["charging_lut"] = str(charging_lut)
                _last_step(manifest)["status"] = "done"
            else:
                _record_step(
                    manifest,
                    name="build_charging_lut_with_vdist_solver",
                    status="pending_external",
                    inputs={"field_snapshot": field_for_tables, "plasma_toml": plasma},
                    outputs={"charging_lut": output / "charging_lut.h5"},
                    notes=(
                        "Run vdist-solver-fortran/current-phi workflow per grid or surface cell, "
                        "or use prepare --execute --run-vdist with a command_template."
                    ),
                )
        else:
            _record_step(
                manifest,
                name="build_charging_lut_with_vdist_solver",
                status="pending_external",
                inputs={"field_snapshot": field_for_tables, "plasma_toml": plasma},
                outputs={"charging_lut": output / "charging_lut.h5"},
                notes="Provide a field snapshot before running vdist-solver-fortran/current-phi workflow.",
            )

    can_build_release_from_beach = (
        release_kernel is None
        and field_for_tables is not None
        and beach_history is not None
        and release_config is not None
    )
    if can_build_release_from_beach:
        _record_step(
            manifest,
            name="build_release_kernel_from_beach",
            status=_run_if(execute),
            inputs={"field_snapshot": field_for_tables, "beach": beach_history, "release_config": release_config},
            outputs={"release_kernel": generated_release},
        )
        if execute:
            build_simple_release_kernel(
                field_path=str(field_for_tables),
                config_path=str(release_config),
                output_path=str(generated_release),
                beach_path=str(beach_history),
                charging_lut_path=None if charging_lut is None else str(charging_lut),
            )
            release_kernel = generated_release
            manifest["inputs"]["release_kernel"] = str(release_kernel)
            _last_step(manifest)["status"] = "done"
    elif release_kernel is None:
        _record_step(
            manifest,
            name="build_release_kernel_from_beach",
            status="pending_external",
            inputs={
                "field_snapshot": field_for_tables,
                "charging_lut": charging_lut,
                "beach": beach_history,
                "release_config": release_config,
            },
            outputs={"release_kernel": "release_kernel.h5"},
            notes="Provide BEACH charge history and release_kernel.toml, then use drift build-release-kernel.",
        )

    if field_for_tables is not None and release_kernel is not None:
        _record_step(
            manifest,
            name="build_launch_table",
            status=_run_if(execute),
            inputs={"field_snapshot": field_for_tables, "release_kernel": release_kernel, "config": config_file},
            outputs={"launch_table": output / "launch_table.csv"},
        )
        if execute:
            build_launch_table(
                field_path=str(field_for_tables),
                release_kernel_path=str(release_kernel),
                config_path=str(config_file),
                output_path=str(output / "launch_table.csv"),
                n_particles=n_particles,
            )
            _last_step(manifest)["status"] = "done"

    if field_for_tables is not None and charging_lut is not None and release_kernel is not None:
        _record_step(
            manifest,
            name="build_charging_table",
            status=_run_if(execute),
            inputs={"field_snapshot": field_for_tables, "charging_lut": charging_lut, "release_kernel": release_kernel},
            outputs={"charging_table": output / "charging_table.csv"},
        )
        if execute:
            build_charging_table(
                field_path=str(field_for_tables),
                charging_lut_path=str(charging_lut),
                release_kernel_path=str(release_kernel),
                output_path=str(output / "charging_table.csv"),
            )
            _last_step(manifest)["status"] = "done"

    _write_manifest(output / "prepare_manifest.json", manifest)
    return manifest


def _resolve_optional(value: object, base_dir: Path) -> Path | None:
    if value is None or str(value).strip() == "":
        return None
    path = Path(str(value))
    if not path.is_absolute():
        path = base_dir / path
    return path.resolve()


def _string_or_none(path: Path | None) -> str | None:
    return None if path is None else str(path)


def _float_list(value: object) -> list[float] | None:
    if value is None:
        return None
    if isinstance(value, (int, float)):
        return [float(value)]
    if isinstance(value, str):
        return [float(item) for item in value.split(",") if item.strip()]
    return [float(item) for item in value]


def _vdist_workdir_for_manifest(output: Path, workdir: str | None) -> Path:
    if workdir is None or str(workdir).strip() == "":
        return output / "vdist_work"
    path = Path(workdir)
    if path.is_absolute():
        return path
    return output / path


def _run_if(execute: bool) -> str:
    return "pending" if not execute else "running"


def _record_step(
    manifest: dict[str, Any],
    *,
    name: str,
    status: str,
    inputs: dict[str, object],
    outputs: dict[str, object],
    notes: str | None = None,
) -> None:
    step = {
        "name": name,
        "status": status,
        "inputs": {key: _manifest_value(value) for key, value in inputs.items()},
        "outputs": {key: _manifest_value(value) for key, value in outputs.items()},
    }
    if notes is not None:
        step["notes"] = notes
    manifest["steps"].append(step)


def _last_step(manifest: dict[str, Any]) -> dict[str, Any]:
    return manifest["steps"][-1]


def _manifest_value(value: object) -> object:
    if isinstance(value, Path):
        return str(value)
    return value


def _write_manifest(path: Path, manifest: dict[str, Any]) -> None:
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def main(args: Any) -> int:
    manifest = prepare_phase(
        config_path=args.config,
        output_directory=args.output,
        mpiemses_output=args.mpiemses_output,
        plasma_toml=args.plasma_toml,
        field_path=args.field,
        charging_lut_path=args.charging_lut,
        release_kernel_path=args.release_kernel,
        beach_path=args.beach,
        release_config_path=args.release_config,
        vdist_targets=args.vdist_targets,
        vdist_command_template=args.vdist_command_template,
        vdist_workdir=args.vdist_workdir,
        vdist_psi_grid=args.vdist_psi,
        execute=args.execute,
        run_vdist=args.run_vdist,
        n_particles=args.n_particles,
    )
    print(f"wrote {manifest['outputs']['manifest']}")
    return 0


__all__ = ["main", "prepare_phase"]
