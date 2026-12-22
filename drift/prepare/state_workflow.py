"""Idempotent prepare/build orchestration; drift.toml is the only CLI input."""
from __future__ import annotations

import csv
import json
import shlex
import sys
from dataclasses import asdict
from pathlib import Path
from types import SimpleNamespace

from drift.config import load_toml, validate_prepare_config
from drift.io.hdf5_schema import (
    validate_charging_lut_schema, validate_field_snapshot_schema, validate_release_kernels_schema,
)
from .pipeline import PipelineDeclaration
from .state import config_fingerprint, file_fingerprint, read_json, timestamp, write_json
from .workflow_dag import Step, derive_steps, needs_surface_lut
from .workflow_jobs import jobs_for_steps, register_job, submit_jobs, write_job_script


class Workflow:
    def __init__(self, config_path: str | Path = "drift.toml"):
        self.config_path = Path(config_path).expanduser().resolve()
        self.root = self.config_path.parent
        self.state_path = self.root / "prepare/state.json"
        self.saved = read_json(self.state_path).get("steps", {})
        self.records: dict[str, dict] = {}
        self.reload()
        self.steps = derive_steps(self.pipeline, self.release_config, self.config)
        self._check_product_paths()

    def reload(self) -> None:
        self.config = load_toml(str(self.config_path))
        validate_prepare_config(self.config)
        self.pipeline = PipelineDeclaration.from_config(self.config, base_dir=self.root)
        self.release_path = self.path(self.pipeline.release_config)
        self.release_config = (load_toml(str(self.release_path)) if
                               self.pipeline.release != "file" and self.release_path.is_file() else {})

    def path(self, value: str | Path) -> Path:
        return (self.root / Path(value).expanduser()).resolve()

    @property
    def field(self) -> Path:
        return self.path(self.config.get("fields", {}).get("field_snapshot", "inputs/field_snapshot.h5"))

    @property
    def plasma(self) -> Path:
        return self.path(self.config.get("fields", {}).get("plasma_toml", "inputs/plasma.toml"))

    def lut(self, target: str) -> Path:
        key = "charging_lut" if target == "grid" else "surface_charging_lut"
        return self.path(self.config.get("charging", {}).get(key, f"products/{key}.h5"))

    @property
    def release(self) -> Path:
        return self.path(self.config.get("source", {}).get("release_kernels", "products/release_kernels.h5"))

    def _check_product_paths(self) -> None:
        required = []
        if self.pipeline.charging in {"vdist", "oml_maxwell"}:
            required.append(("charging", "charging_lut", "products/charging_lut.h5"))
            if self.pipeline.charging == "vdist" or (self.pipeline.release != "file" and needs_surface_lut(self.release_config)):
                required.append(("charging", "surface_charging_lut", "products/surface_charging_lut.h5"))
        if self.pipeline.release != "file":
            required.append(("source", "release_kernels", "products/release_kernels.h5"))
        else:
            if not self.config.get("source", {}).get("release_kernels"):
                raise ValueError('release = "file" requires [source] release_kernels')
        if self.pipeline.fields == "file" and not self.config.get("fields", {}).get("field_snapshot"):
            raise ValueError('fields = "file" requires [fields] field_snapshot')
        if self.pipeline.charging == "file":
            keys = ["charging_lut"] + (["surface_charging_lut"] if self.pipeline.release != "file" and needs_surface_lut(self.release_config) else [])
            for key in keys:
                if not self.config.get("charging", {}).get(key):
                    raise ValueError(f'charging = "file" requires [charging] {key}')
        for section, key, expected in required:
            value = self.config.get(section, {}).get(key)
            if not value or self.path(value) != self.path(expected):
                raise ValueError(f'[{section}] product path mismatch; change this line in {self.config_path}:\n'
                                 f'{key} = "{expected}"')

    def vdist_paths(self, target: str) -> tuple[Path, Path, Path]:
        base = self.root / f"prepare/vdist/{target}"
        return base / "jobs.csv", base / "runlist.csv", base / "currents.csv"

    def batch_backend(self) -> bool:
        from .vdist.batch_workflow import backend
        return backend(self.config) == "batch"

    def rows(self, path: Path) -> list[dict]:
        if not path.is_file():
            return []
        with path.open(newline="", encoding="utf-8") as stream:
            return list(csv.DictReader(stream))

    def external_outputs(self, step: Step) -> list[Path]:
        if step.action == "collect_vdist":
            if self.batch_backend():
                from .vdist.batch_workflow import batch_records, result_files
                return [path for record in batch_records(self, step.target) for path in result_files(record)]
            return [Path(row["output_csv"]) for row in self.rows(self.vdist_paths(step.target)[1])]
        if step.action == "release_beach":
            return [Path(job["expected_outputs"][0]) for job in jobs_for_steps(self.root, {"beach"})]
        return []

    def specification(self, step: Step) -> tuple[dict, list[Path], list[Path], list[Path]]:
        """Return relevant config values, input files, outputs, external inputs."""
        cfg: dict = {"action": step.action}
        files: list[Path] = []
        outputs: list[Path] = []
        external = self.external_outputs(step)
        action = step.action
        fields = self.config.get("fields", {})
        if action == "import_fields":
            source = fields.get("emses_output_directory", "")
            cfg["fields"] = {key: fields.get(key) for key in
                             ("emses_output_directory", "emses_timestep", "field_snapshot", "plasma_toml")}
            directory = self.path(source) if source else self.root / "__set_emses_output_directory__"
            if directory.is_dir():
                from drift.io.mpiemses_grid import discover_mpiemses_output_directory, discover_mpiemses_plasma_toml
                try:
                    output_directory = discover_mpiemses_output_directory(directory)
                except FileNotFoundError:
                    output_directory = directory
                for name in ("ex", "ey", "ez"):
                    matches = sorted(output_directory.glob(f"{name}00_*.h5"))
                    files.append(matches[0] if matches else output_directory / f"{name}00_*.h5")
                # Only fingerprint grids read by the importer, not solver logs,
                # particle dumps, executables, or other unrelated large files.
                for names in (("phisp", "phi"), ("rho", "rho_total"),
                              ("rho_accumulated", "accumulated_charge_density", "rhobkac")):
                    for name in names:
                        matches = sorted(output_directory.glob(f"{name}00_*.h5"))
                        if matches:
                            files.append(matches[0])
                            break
                files += sorted(output_directory.glob("rhobkac*00_*.h5"))
                plasma = discover_mpiemses_plasma_toml(directory)
                if plasma is not None:
                    files.append(plasma)
                else:
                    files.append(directory / "plasma.toml")
            else:
                files.append(directory)
            outputs = [self.root / "inputs/field_snapshot.h5", self.root / "inputs/plasma.toml"]
        elif action == "uniform_surface":
            cfg.update(fields={k: fields.get(k) for k in ("electric", "magnetic", "field_snapshot")},
                       domain=self.config.get("domain", {}))
            if self.pipeline.uniform_grid_shape is not None:
                cfg["uniform_grid_shape"] = self.pipeline.uniform_grid_shape
            outputs = [self.field]
        elif action == "validate_field":
            if not fields.get("field_snapshot"):
                files.append(self.root / "__set_fields_field_snapshot__")
            cfg["fields"] = {"field_snapshot": fields.get("field_snapshot")}
            files.append(self.field)
            outputs = [self.field]
        elif action == "vdist_range_jobs":
            from .vdist.autorange import range_manifest, range_settings
            from .vdist.batch_workflow import bundle_outputs, source_files
            cfg["autorange"] = range_settings(self.config.get("vdist_velocity_range", {}))[0]
            cfg["species"] = self.config.get("vdist", {}).get("species", "auto")
            cfg["solver"] = {k: v for k, v in self.config.get("vdist", {}).get("solver", {}).items()
                             if k in {"executable", "use_electric_field", "use_magnetic_field"}}
            cfg["source"] = {k: fields.get(k) for k in ("emses_output_directory", "emses_timestep")}
            cfg["run_prefix"] = self.config.get("jobs", {}).get("vdist", {}).get("run_prefix", "")
            files = [self.field, self.plasma, *source_files(self.root, self.config)]
            outputs = [range_manifest(self), *bundle_outputs(self.root)]
            for job in read_json(range_manifest(self)).get("jobs", []):
                outputs += [Path(job["job_dir"]) / name for name in
                            ("batch.nml", "input.json", "job.sh", "job.json")]
        elif action in {"oml", "vdist_jobs", "collect_vdist", "validate_charging"}:
            cfg["target"] = step.target
            cfg["paths"] = self.config.get("charging", {}) | {"mode": None}
            if action == "validate_charging":
                targets = ("grid", "surface") if step.target == "both" else ("grid",)
                outputs = [self.lut(t) for t in targets]
                files += outputs
            else:
                files.append(self.field)
                if fields.get("plasma_toml"):
                    files.append(self.plasma)
                if action == "oml":
                    cfg.update(oml=self.config.get("oml", {}), photoemission=self.config.get("photoemission", {}))
                    outputs = [self.lut(t) for t in (("grid", "surface") if step.target == "both" else ("grid",))]
                else:
                    cfg.update(vdist=self.config.get("vdist", {}), velocity_range=self.config.get("vdist_velocity_range", {}))
                    if self.batch_backend():
                        from .vdist.batch_workflow import batch_records, bundle_outputs, manifest_path, source_files
                        if self.plasma not in files:
                            files.append(self.plasma)
                        manifest = manifest_path(self, step.target)
                        if action == "vdist_jobs":
                            from .vdist.autorange import enabled, result_fingerprints
                            if enabled(self.config):
                                cfg["range_results"] = result_fingerprints(self)
                            cfg["source"] = {key: fields.get(key) for key in ("emses_output_directory", "emses_timestep")}
                            cfg["run_prefix"] = self.config.get("jobs", {}).get("vdist", {}).get("run_prefix", "")
                            files += source_files(self.root, self.config)
                            outputs = [manifest, *bundle_outputs(self.root)]
                            for record in batch_records(self, step.target):
                                directory = Path(record["job_dir"])
                                outputs += [directory / name for name in
                                            ("batch.nml", "targets.npy", "psi.npy", "input.json", "job.sh", "job.json")]
                        else:
                            cfg.update(photoemission=self.config.get("photoemission", {}),
                                       dust_photoemission=self.config.get("oml", {}).get("dust_photoemission"))
                            files.append(manifest)
                            outputs = [self.lut(step.target)]
                        return cfg, files, outputs, external
                    jobs, runlist, currents = self.vdist_paths(step.target)
                    if action == "vdist_jobs":
                        directory = self.root / f"prepare/jobs/vdist_{step.target}"
                        outputs = [jobs, runlist, directory / "input.json", directory / "job.sh", directory / "job.json"]
                        for row in self.rows(runlist):
                            outputs += [Path(row["input_json"])]
                            if row.get("command"):
                                outputs.append(Path(row["workdir"]) / "job.sh")
                    else:
                        files.append(runlist)
                        outputs = [currents, self.lut(step.target)]
        elif action in {"beach_jobs", "release_model", "release_beach", "validate_release"}:
            if action == "validate_release":
                cfg["release_kernels"] = self.config.get("source", {}).get("release_kernels")
                files = [self.release]
                outputs = [self.release]
            else:
                cfg["release_config"] = self.release_config
                cfg["release_config_path"] = str(self.release_path)
                if not self.release_path.is_file():
                    files.append(self.release_path)
                files.append(self.field)
                if action == "beach_jobs":
                    settings = self.config.get("beach_cases", {})
                    cfg["beach_cases"] = settings
                    if settings.get("velocity_distribution"):
                        files.append(self.path(settings["velocity_distribution"]))
                    outputs = [self.root / "prepare/release_kernels/beach_case_plan.csv",
                               self.root / "prepare/release_kernels/release_kernel_assignment.csv"]
                    for job in jobs_for_steps(self.root, {"beach"}):
                        directory = Path(job["job_dir"])
                        outputs += [directory / "input.json", directory / "job.sh", directory / "job.json"]
                else:
                    if needs_surface_lut(self.release_config):
                        files.append(self.lut("surface"))
                    if action == "release_beach":
                        files.append(self.root / "prepare/release_kernels/release_kernel_assignment.csv")
                    outputs = [self.release]
        return cfg, files, outputs, external

    def evaluate(self, step: Step) -> dict:
        cfg, files, outputs, external = self.specification(step)
        fingerprints = {"config": config_fingerprint(cfg), "files": {
            str(path): file_fingerprint(path) for path in dict.fromkeys(files + external)}}
        previous = self.saved.get(step.name, {})
        blocked = [name for name in step.dependencies if self.records.get(name, {}).get("status") != "done"]
        missing_inputs = [str(p) for p in files if not p.is_file()]
        missing_external = [str(p) for p in external if not p.is_file()]
        if step.action == "collect_vdist" and not external:
            if self.batch_backend():
                from .vdist.batch_workflow import manifest_path
                missing_external.append(str(manifest_path(self, step.target)) + " (batch outputs not prepared)")
            else:
                missing_external.append(str(self.vdist_paths(step.target)[1]) + " (runlist outputs not prepared)")
        if step.action == "collect_vdist" and self.batch_backend():
            from .vdist.batch_workflow import manifest_path
            pending = read_json(manifest_path(self, step.target)).get("pending_species", [])
            missing_external += [f"vdist_range_{row['species_index']} ({row['name']}): waiting for complete range results"
                                 for row in pending]
        if step.action == "release_beach" and not external:
            missing_external.append("BEACH jobs not prepared; run drift prepare")
        complete = bool(outputs) and all(path.is_file() for path in outputs)
        changed = previous.get("input_fingerprints") != fingerprints
        output_changed = previous.get("output_fingerprints") != {str(p): file_fingerprint(p) for p in outputs}
        if missing_inputs or blocked:
            status = "stale" if complete else "missing_input"
            message = "waiting for " + ", ".join(blocked + missing_inputs)
        elif missing_external:
            status = "pending_external"
            message = "missing external outputs: " + ", ".join(missing_external)
        elif previous.get("status") == "failed" and not changed:
            status, message = "failed", previous.get("message", "previous attempt failed")
        elif complete and previous.get("status") == "done" and not changed and not output_changed:
            status, message = "done", previous.get("message", "up to date")
        else:
            status = "stale" if complete else "missing_input"
            message = "inputs or outputs changed" if complete else "outputs missing"
        return {"name": step.name, "category": step.category, "status": status,
                "input_fingerprints": fingerprints, "outputs": [str(p) for p in outputs],
                "output_fingerprints": {str(p): file_fingerprint(p) for p in outputs},
                "dependencies": list(step.dependencies), "message": message,
                "missing_inputs": missing_inputs, "missing_external_outputs": missing_external,
                "blocked_by": blocked, "created_at": previous.get("created_at", timestamp()),
                "updated_at": timestamp() if changed or previous.get("status") != status else previous.get("updated_at"),
                "completed_at": previous.get("completed_at")}

    def archive(self, path: Path) -> None:
        if path.exists() or path.is_symlink():
            archive = self.root / "prepare/archive"
            archive.mkdir(parents=True, exist_ok=True)
            destination = archive / (path.name + "_" + timestamp().replace(":", "-") + "_" + str(len(list(archive.iterdir()))))
            path.rename(destination)

    def execute(self, step: Step) -> str:
        action = step.action
        if action == "import_fields":
            from drift.cli.import_mpiemses import main as import_main
            before = load_toml(str(self.config_path))
            import_main(SimpleNamespace(
                emses_directory=str(self.path(self.config["fields"]["emses_output_directory"])),
                plasma_toml=None, timestep=self.config["fields"].get("emses_timestep", -1),
                surface_mesh_target_length=1.0, skip_charge_components=False,
                output=str(self.root / "inputs/field_snapshot.h5"), plasma_output=str(self.root / "inputs/plasma.toml"),
                config=str(self.config_path), no_update_config=False))
            self.reload()
            updated = [f"{section}.{key}" for section, values in self.config.items() if isinstance(values, dict)
                       for key, value in values.items() if before.get(section, {}).get(key) != value]
            return "updated config keys: " + ", ".join(updated)
        if action == "uniform_surface":
            self._uniform_surface()
        elif action == "validate_field":
            validate_field_snapshot_schema(self.field)
        elif action == "validate_charging":
            for target in (("grid", "surface") if step.target == "both" else ("grid",)):
                validate_charging_lut_schema(self.lut(target))
        elif action == "validate_release":
            validate_release_kernels_schema(self.release)
        elif action == "oml":
            from .oml_maxwell import build_oml_maxwell_luts
            build_oml_maxwell_luts(self.config_path, targets=step.target, output_dir="products")
        elif action == "vdist_range_jobs":
            from .vdist.autorange import prepare_ranges
            prepare_ranges(self, step)
        elif action == "vdist_jobs":
            return self._vdist_jobs(step) or "completed"
        elif action == "collect_vdist":
            if self.batch_backend():
                from .vdist.batch_workflow import collect_batches
                collect_batches(self, step)
                return "completed"
            from .vdist import collect_vdist_currents, import_vdist_currents
            _, runlist, currents = self.vdist_paths(step.target)
            settings = self.config.get("vdist", {})
            collect_vdist_currents(runlist_path=str(runlist), output_path=str(currents))
            self.lut(step.target).parent.mkdir(parents=True, exist_ok=True)
            import_vdist_currents(input_path=str(currents), output_path=str(self.lut(step.target)),
                                 input_unit_system=settings.get("output_unit_system", "emses" if self.plasma.is_file() else "si"),
                                 plasma_toml=str(self.plasma) if self.plasma.is_file() else None,
                                 field_path=str(self.field), interpolation_neighbors=settings.get("interpolation_neighbors", 4))
        elif action == "beach_jobs":
            self._beach_jobs(step)
        elif action in {"release_model", "release_beach"}:
            from .release import build_simple_release_kernel
            self.release.parent.mkdir(parents=True, exist_ok=True)
            histories = [str(p) for p in self.external_outputs(step)] if action == "release_beach" else None
            build_simple_release_kernel(field_path=str(self.field), config_path=str(self.release_path),
                output_path=str(self.release), beach_path=histories,
                charging_lut_path=str(self.lut("surface")) if needs_surface_lut(self.release_config) else None,
                assignment_path=str(self.root / "prepare/release_kernels/release_kernel_assignment.csv") if histories else None,
                require_beach=bool(histories))
        return "completed"

    def _uniform_surface(self) -> None:
        import numpy as np
        from drift.io.field_snapshot import FieldSnapshot
        from drift.surface.geometry import SurfaceMesh
        from drift.surface.mesh_primitives import axis_rectangle_grid
        domain = self.config.get("domain", {})
        lower = np.asarray(domain.get("lower", [-1., -1., 0.]), dtype=float)
        upper = np.asarray(domain.get("upper", [1., 1., 2.]), dtype=float)
        if lower.shape != (3,) or upper.shape != (3,) or not np.all(np.isfinite([lower, upper])) or np.any(upper <= lower):
            raise ValueError("uniform surface requires finite domain lower < upper")
        shape = self.pipeline.uniform_grid_shape
        if shape is None:
            axes = [np.linspace(a, b, 2) for a, b in zip(lower, upper)]
            vertices = [[lower[0], lower[1], lower[2]], [upper[0], lower[1], lower[2]],
                        [upper[0], upper[1], lower[2]], [lower[0], upper[1], lower[2]]]
            surface = SurfaceMesh.from_arrays(vertices=vertices, faces=[[0, 1, 2], [0, 2, 3]])
        else:
            # The accumulator spans [first node, first node + n * spacing).
            axes = [np.linspace(a, b, n, endpoint=False) for a, b, n in zip(lower, upper, shape)]
            width, depth, _ = upper - lower
            surface = axis_rectangle_grid("z", lower, width, depth, None, segments=shape[:2])
        fields = self.config.get("fields", {})
        electric = fields.get("electric", [0., 0., 0.])
        x, y, z = np.meshgrid(*axes, indexing="ij", sparse=True)
        phi = -(electric[0] * x + electric[1] * y + electric[2] * z)
        # Runtime adds [fields] uniform E/B to the snapshot; store zero grid E/B.
        zeros = np.zeros_like(phi)
        values = {f"{name}_{axis}": zeros for name in ("electric", "magnetic") for axis in "xyz"}
        field = FieldSnapshot.from_arrays(x=axes[0], y=axes[1], z=axes[2], phi=phi, surface=surface,
                                          periodic_axes=domain.get("periodic_axes", [False]*3), **values)
        self.field.parent.mkdir(parents=True, exist_ok=True)
        field.write(self.field)

    def _vdist_jobs(self, step: Step) -> str | None:
        if self.batch_backend():
            from .vdist.batch_workflow import prepare_batches
            return prepare_batches(self, step)
        from .vdist import build_vdist_jobs, build_vdist_runlist
        from .vdist.settings import resolve_vdist_settings
        settings = resolve_vdist_settings(vdist=self.config.get("vdist", {}),
            vdist_velocity_range=self.config.get("vdist_velocity_range", {}), plasma=self.plasma if self.plasma.is_file() else None,
            targets=step.target, command_template=None, workdir=None, psi_grid=None, input_units=None,
            species_mode=None, max_grid_targets=None, max_surface_targets=None)
        jobs, runlist, _ = self.vdist_paths(step.target)
        directory = self.root / f"prepare/jobs/vdist_{step.target}"
        for job in jobs_for_steps(self.root, {step.name}):
            self.archive(Path(job["job_dir"]))
        self.archive(jobs.parent)
        self.archive(directory)
        # Per-target work stays in its established location. Aggregate jobs have one directory per kind.
        build_vdist_jobs(field_path=str(self.field), output_path=str(jobs), targets=step.target,
            velocity_range_config=settings.velocity_range_config, input_unit_system=settings.input_units,
            plasma_toml=str(self.plasma) if self.plasma.is_file() else None,
            max_grid_targets=settings.max_grid_targets, max_surface_targets=settings.max_surface_targets,
            grid_selection=settings.grid_selection, surface_selection=settings.surface_selection)
        build_vdist_runlist(jobs_path=str(jobs), output_path=str(runlist), workdir=str(jobs.parent / "work"),
            command_template=settings.command_template, psi_grid=settings.psi_grid, input_unit_system=settings.input_units,
            plasma_toml=str(self.plasma) if self.plasma.is_file() else None, species_mode=settings.species_mode)
        if not self.rows(runlist):
            raise ValueError(f"vdist {step.target} has no targets; check the field grid/surface mesh")
        directory.mkdir(parents=True, exist_ok=True)
        # Resolve the current interpreter so --local also works without an activated environment.
        command = (f"{shlex.quote(sys.executable)} -m drift.cli tool run-vdist-runlist "
                   f"--runlist {shlex.quote(str(runlist))} --log {shlex.quote(str(jobs.parent / 'execution.csv'))}")
        if not settings.command_template or not settings.command_template.strip():
            command = "echo 'Set [vdist] command_template in drift.toml and run drift prepare' >&2\nexit 2"
        write_job_script(directory, command)
        write_json(directory / "input.json", {"runlist": str(runlist)})
        register_job(directory, kind="vdist", step=step.name,
                     expected=[Path(row["output_csv"]) for row in self.rows(runlist)])

    def _beach_jobs(self, step: Step) -> None:
        from .beach.case_plan import build_beach_case_plan
        from .beach.case_work import build_beach_case_work
        settings = self.config.get("beach_cases", {})
        root = self.root / "prepare/release_kernels"
        for job in jobs_for_steps(self.root, {"beach"}):
            self.archive(Path(job["job_dir"]))
        self.archive(root / "work")
        velocity = settings.get("velocity_distribution")
        summary = build_beach_case_plan(field_path=str(self.field), output_path=str(root / "beach_case_plan.csv"),
            representative_count=settings.get("representative_count", 16),
            velocity_distribution_path=str(self.path(velocity)) if velocity else None,
            velocity_distance_metric=settings.get("velocity_distance_metric", "hellinger"),
            velocity_weight=settings.get("velocity_weight"), feature_weight=settings.get("feature_weight"),
            velocity_radial_bins=settings.get("velocity_radial_bins"), neighbors=settings.get("assignment_neighbors", 3),
            sigma=settings.get("assignment_sigma"))
        directories = build_beach_case_work(plan_path=summary.plan_path, workdir=root / "work",
            command_template=settings.get("command_template"), release_config_path=self.release_path,
            assignment_path=summary.assignment_path)
        for index, case in enumerate(directories):
            directory = self.root / f"prepare/jobs/beach_{index:04d}"
            directory.parent.mkdir(parents=True, exist_ok=True)
            directory.symlink_to(case, target_is_directory=True)
            if not (directory / "job.sh").is_file():
                command = "echo 'Set [beach_cases] command_template and run drift prepare' >&2\nexit 2"
            else:
                command = (directory / "job.sh").read_text(encoding="utf-8")
            write_job_script(directory, command)
            register_job(directory, kind="beach", step=step.name, expected=[case / "beach_charge_history.h5"])

    def run(self, *, only: str | None = None, collection_only: bool = False, allow_missing: bool = False) -> dict:
        changed = []
        for step in self.steps:
            record = self.evaluate(step)
            selected = (only is None or step.category == only) and (not collection_only or step.collection)
            ready = not record["missing_inputs"] and not record["missing_external_outputs"] and not record["blocked_by"]
            if selected and record["status"] != "done" and ready:
                try:
                    message = self.execute(step)
                    record = self.evaluate(step)
                    record.update(status="done", message=message, completed_at=timestamp(), updated_at=timestamp())
                    changed.append(step.name)
                except Exception as exc:
                    record.update(status="failed", message=str(exc), updated_at=timestamp())
                    self.records[step.name] = record
                    self.save()
                    raise
            self.records[step.name] = record
        self.save()
        report = self.report()
        report["changed_steps"] = changed
        if collection_only and not allow_missing:
            incomplete = [r for r in self.records.values() if r["status"] != "done" and
                          (only is None or r["category"] == only)]
            if incomplete:
                details = [p for r in incomplete for p in r["missing_external_outputs"] + r["missing_inputs"]]
                details += [f"{r['name']}: {r['message']}" for r in incomplete if not r["missing_external_outputs"] and not r["missing_inputs"]]
                raise ValueError("build has missing inputs/external outputs:\n" + "\n".join(dict.fromkeys(details)))
        return report

    def save(self) -> None:
        write_json(self.state_path, {"schema": "drift.prepare_state", "version": 1,
            "config": str(self.config_path), "updated_at": timestamp(), "pipeline": asdict(self.pipeline),
            "steps": self.records})

    def _equilibrium_report(self, path: str) -> dict:
        from drift.charging.current_balance import equilibrium_warning
        from drift.io.charging_lut import read_equilibrium_summary

        try:
            summary = read_equilibrium_summary(path)
        except (OSError, KeyError, ValueError):
            return {}
        if summary is None:
            return {}
        mode = str(self.config.get("charging", {}).get("mode", "fixed"))
        warning = equilibrium_warning(summary, label=Path(path).name, charging_mode=mode)
        return {"equilibrium": summary, **({"equilibrium_warning": warning} if warning else {})}

    def report(self) -> dict:
        if not self.records:
            for step in self.steps:
                self.records[step.name] = self.evaluate(step)
        jobs = jobs_for_steps(self.root, {step.name for step in self.steps})
        for job in jobs:
            if self.records[job["step"]]["status"] != "done":
                job["status"] = "not submitted"
                job["stale"] = True
        products = []
        for step in self.steps:
            if step.action in {"vdist_jobs", "vdist_range_jobs", "beach_jobs"}:
                continue
            for path in self.records[step.name]["outputs"]:
                if path.endswith("currents.csv"):
                    continue
                exists = Path(path).is_file()
                product = {"path": path, "exists": exists, "step": step.name,
                           "freshness": "missing" if not exists else
                           "fresh" if self.records[step.name]["status"] == "done" else "stale"}
                if exists and step.category == "charging" and path.endswith(".h5"):
                    product.update(self._equilibrium_report(path))
                products.append(product)
        incomplete = [r for r in self.records.values() if r["status"] != "done"]
        command = f" --config {shlex.quote(str(self.config_path))}" if self.config_path != Path.cwd() / "drift.toml" else ""
        if not incomplete:
            from .simulation import output_path, simulation_status
            sim = simulation_status(self, {"products": products})
            if sim:
                jobs.append(sim)
            if sim and not sim["stale"] and sim["status"] == "done":
                next_command = ("drift analyze --input " + shlex.quote(str(output_path(self.config, self.root))) +
                                " --output " + shlex.quote(str(self.root / "analysis")))
            elif sim and sim["status"] == "submitted":
                next_command = "drift status" + command
            else:
                next_command = "drift run" + command
        elif any(j.get("stale") for j in jobs):
            next_command = "drift prepare" + command
        elif any(j["status"] in {"not submitted", "failed", "missing output"} for j in jobs):
            next_command = "drift submit" + command
        elif jobs and any(j["status"] == "submitted" for j in jobs):
            next_command = "drift status" + command
        else:
            next_command = "drift prepare" + command
        report = {"pipeline": asdict(self.pipeline), "products": products, "steps": list(self.records.values()),
                  "jobs": jobs, "next_command": next_command, "pending": len(incomplete)}
        if self.pipeline.charging == "vdist" and self.batch_backend():
            from .vdist.batch_workflow import batch_diagnostics
            report["vdist_diagnostics"] = batch_diagnostics(self)
        return report


def render_status(report: dict) -> str:
    pipeline = report["pipeline"]
    lines = [f"pipeline: fields={pipeline['fields']} charging={pipeline['charging']} release={pipeline['release']} (level {pipeline['level']})"]
    for product in report["products"]:
        lines.append(f"{product['freshness']:7} {product['path']} (exists={str(product['exists']).lower()})")
        if "equilibrium" in product:
            counts = product["equilibrium"]
            lines.append("        equilibrium: " + ", ".join(f"{k}={v}" for k, v in counts.items() if v or k == "root"))
        if "equilibrium_warning" in product:
            lines.append("        warning: " + product["equilibrium_warning"])
    for kind in ("vdist", "beach", "sim"):
        jobs = [job for job in report["jobs"] if job["kind"] == kind]
        if jobs:
            counts = {status: sum(j["status"] == status for j in jobs) for status in
                      ("not submitted", "submitted", "done", "failed", "missing output")}
            lines.append(kind + " jobs: " + ", ".join(f"{name}={count}" for name, count in counts.items()))
            batches = [j for j in jobs if "chunks_total" in j]
            if batches:
                done = sum(j["status"] == "done" for j in batches)
                submitted = sum(j["status"] == "submitted" for j in batches)
                lines.append(f"vdist batches: done={done}, submitted={submitted}, pending={len(batches)-done-submitted}")
                for job in batches:
                    if job["status"] != "done" and (job["status"] == "submitted" or job["chunks_done"]):
                        lines.append(f"  {job['name']}: chunks {job['chunks_done']}/{job['chunks_total']}")
            for job in [j for j in jobs if j["status"] in {"failed", "missing output"} or j.get("stale")][:3]:
                lines.append(f"  {job['name']}: {job['status']}" + (" (stale inputs)" if job.get("stale") else ""))
    for step in report["steps"]:
        if step["status"] != "done":
            message = step["message"]
            if len(message) > 200:
                message = message[:197] + "..."
            lines.append(f"{step['name']}: {step['status']} — {message}")
    for row in report.get("vdist_diagnostics", {}).get("ranges", []):
        lines.append(f"vdist range {row['species_index']} ({row['name']}): {row['status']}" +
                     (f"; status codes={row['status_counts']}" if "status_counts" in row else ""))
    for row in report.get("vdist_diagnostics", {}).get("targets", []):
        line = f"vdist {row['target_kind']} species {row['species_index']} ({row['name']}): "
        line += (f"autorange={row['autorange_fraction']:.1%}, fallback={row['fallback_fraction']:.1%} "
                 f"of {row['target_count']} targets")
        if "root_expanded_fraction" in row:
            line += f"; octree status 3={row['root_expanded_fraction']:.1%}"
        if row.get("stale"):
            line += " (stale)"
        lines.append(line)
    lines.append("up to date" if not report["pending"] else f"pending steps: {report['pending']}")
    lines.append("next: " + report["next_command"])
    return "\n".join(lines)


def main(args) -> int:
    workflow = Workflow(args.config)
    if args.command == "status":
        report = workflow.report()
    elif args.command == "run":
        from .simulation import run_simulation
        for message in run_simulation(workflow, local=args.local, dry_run=args.dry_run):
            print(message)
        report = workflow.report()
    elif args.command == "submit":
        report = workflow.report()
        selected = [job for job in report["jobs"] if job["kind"] != "sim" and (args.only is None or job["kind"] == args.only)]
        if any(job.get("stale") for job in selected):
            raise ValueError("external job inputs are stale; run drift prepare before submitting")
        for message in submit_jobs(selected, settings=workflow.config.get("jobs", {}), local=args.local, dry_run=args.dry_run):
            print(message)
        workflow.records = {}
        report = workflow.report()
    else:
        report = workflow.run(only=args.only, collection_only=args.command == "build",
                              allow_missing=getattr(args, "allow_missing", False))
        for name in report["changed_steps"]:
            message = workflow.records[name]["message"]
            if message.startswith("updated config keys:"):
                print(message)
    print(json.dumps(report, indent=2) if getattr(args, "json", False) else render_status(report))
    return 0
