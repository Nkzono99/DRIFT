"""Prepare reusable fields and external batches, then collect canonical SI LUTs."""
from __future__ import annotations

import shlex
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np

from drift.charging.current_balance import auto_psi_grid, equilibrium_from_current_density
from drift.config import load_toml
from drift.io.charging_lut import ChargingLUT
from drift.io.emses_units import EmsesUnitSystem
from drift.io.field_snapshot import FieldSnapshot
from drift.io.mpiemses_grid import discover_mpiemses_output_directory
from drift.prepare.dust_photoemission import dust_photoemission
from drift.prepare.state import config_fingerprint, file_fingerprint, read_json, write_json
from drift.prepare.workflow_jobs import jobs_for_steps, register_job, write_job_script
from .batch_plan import VelocityBoxProvider, emses_targets, split_batches, target_positions
from .dependency import vdist_module
from .species import resolve_vdist_species

SOLVER_KEYS = {"dt", "max_step", "use_adaptive_dt", "method", "scout_bins", "max_depth",
               "max_samples_per_cell", "max_leaves_per_cell", "refine_threshold_rel",
               "edge_threshold_rel", "expand_factor", "max_expansions", "chunk_size",
               "surface_offset", "executable", "use_electric_field", "use_magnetic_field"}


def backend(config):
    value = config.get("vdist", {}).get("backend", "batch")
    if value not in {"batch", "command"}:
        raise ValueError('[vdist] backend must be "batch" or "command"')
    return value


def source_files(root: Path, config: dict):
    """Only bundle field arrays and source configuration affect field relocation."""
    fields = config.get("fields", {})
    source = fields.get("emses_output_directory")
    if not source:
        return [root / "__set_fields_emses_output_directory__"]
    try:
        directory = discover_mpiemses_output_directory(root / source)
    except FileNotFoundError:
        return [root / source / "__missing_emses_fields__"]
    files = [p for p in sorted(directory.glob("*.h5")) if
             p.name.split("00_")[0] in {"ex", "ey", "ez", "rex", "rey", "rez", "rbx", "rby", "rbz", "phibk", "phibksp"}
             or p.name.startswith("phibksp")]
    return files


def bundle_outputs(root: Path):
    directory = root / "prepare/vdist/field_bundle"
    metadata = read_json(directory / "bundle.json")
    return [directory / "bundle.json", directory / "plasma-vdsolverf.inp"] + [
        directory / f"ebvalues_ispec{s}.npy" for s in metadata.get("ispecs", [])]


def stage_plasma_for_vdist(plasma: Path, view: Path):
    """Prepare the single-directory input expected by emout and vdsolverf."""
    converter = shutil.which("toml2inp")
    if converter is None:
        sibling = Path(sys.executable).with_name("toml2inp")
        if sibling.is_file():
            converter = str(sibling)
    if converter is None:
        (view / "plasma.toml").symlink_to(plasma.resolve())
        return
    inp = view / "plasma.inp"
    converted = subprocess.run([converter, str(plasma), "-o", str(inp)], capture_output=True, text=True)
    if converted.returncode or not inp.is_file():
        detail = converted.stderr.strip() or converted.stdout.strip()
        raise ValueError(f"toml2inp could not convert {plasma} for vdist: {detail}")
    # emout reads ifdiag when opening any grid. vdsolverf copies npbnd
    # into its native solver namelist. Keep Fortran subscripts and unit header.
    aliases = {"field_output_interval": "ifdiag", "particle_boundary_mode": "npbnd",
               "potential_boundary_mode": "mtd_vbnd", "field_boundary_mode": "nfbnd"}
    contents = re.sub(r"^(\s*)(\w+)(?=\s*[(=])",
                      lambda m: m[1] + aliases.get(m[2].lower(), m[2]),
                      inp.read_text(), flags=re.MULTILINE)
    inp.write_text(contents)


def ensure_bundle(workflow, species):
    api = vdist_module("io.field_bundle")
    fields = workflow.config.get("fields", {})
    directory = discover_mpiemses_output_directory(workflow.path(fields["emses_output_directory"]))
    solver = workflow.config.get("vdist", {}).get("solver", {})
    flags = {key: solver.get(key, True) for key in ("use_electric_field", "use_magnetic_field")}
    timestep = fields.get("emses_timestep", -1)
    indices = [s.species_index for s in species]
    inputs = source_files(workflow.root, workflow.config) + [workflow.plasma]
    signature = config_fingerprint(dict(files={str(p): file_fingerprint(p) for p in inputs},
        timestep=timestep, species=indices, input_view_version=2, **flags))
    directory_out = workflow.root / "prepare/vdist/field_bundle"
    state_path = workflow.root / "prepare/vdist/field_bundle_state.json"
    state = read_json(state_path)
    outputs = bundle_outputs(workflow.root)
    fingerprints = {str(p): file_fingerprint(p) for p in outputs}
    if state.get("signature") == signature and state.get("outputs") == fingerprints and all(p.is_file() for p in outputs):
        return api.read_field_bundle(directory_out)
    # vdsolverf's API accepts one directory (no separate input/output paths).
    # A local symlink view supports EMSES runs with HDF5 in a subdirectory and
    # avoids writing or regenerating namelists in the original simulation.
    view = workflow.root / "prepare/vdist/source"
    workflow.archive(view)
    view.mkdir(parents=True)
    stage_plasma_for_vdist(workflow.plasma, view)
    for path in inputs[:-1]:
        (view / path.name).symlink_to(path)
    data = load_toml(str(workflow.plasma))
    grid = data.get("tmgrid", {})
    size = 8 * 9 * np.prod([int(grid[k]) + 1 for k in ("nx", "ny", "nz")]) * len(indices)
    print(f"vdist field bundle: expected array size {int(size)} bytes ({size / 1024**3:.3f} GiB), "
          f"{len(indices)} species; reading EMSES fields", flush=True)
    workflow.archive(directory_out)
    try:
        bundle = api.write_field_bundle(view, timestep, indices, directory_out, **flags)
    except AttributeError as exc:
        raise ValueError(
            f"vdist could not read the EMSES field bundle inputs: {exc}. "
            "Check that emout can load plasma.toml as a namelist (older emout needs "
            "a compatible toml2inp command), and that enabled field HDF5 files exist."
        ) from exc
    write_json(state_path, {"signature": signature, "source_directory": str(directory),
                           "timestep": timestep, "outputs": {str(p): file_fingerprint(p) for p in bundle_outputs(workflow.root)}})
    return bundle


def manifest_path(workflow, kind):
    return workflow.root / f"prepare/vdist/{kind}/batches.json"


def batch_records(workflow, kind):
    return read_json(manifest_path(workflow, kind)).get("batches", [])


def result_files(record):
    output = Path(record["job_dir"]) / "out"
    paths = [output / "summary.json"]
    for start in range(0, record["target_count"], record["chunk_size"]):
        prefix = f"chunk_{start:09d}"
        paths.append(output / (prefix + ".done"))
        paths += [output / f"{prefix}_{key}.npy" for key in
                  ("flux", "flux_error", "status", "sample_count", "terminal_box_count")]
    return paths


def batch_command(workflow):
    solver = workflow.config.get("vdist", {}).get("solver", {})
    executable = solver.get("executable", "vdsolverf-batch")
    if not isinstance(executable, str) or not executable.strip():
        raise ValueError("[vdist.solver] executable must name an executable")
    if "/" in executable:
        executable = str(workflow.path(executable))
    prefix = workflow.config.get("jobs", {}).get("vdist", {}).get("run_prefix", "").strip()
    return f"{prefix} {shlex.quote(executable)} batch.nml".strip()


def prepare_batches(workflow, step):
    from .autorange import enabled, load_ranges, range_directory, range_result_files
    api = vdist_module("io.batch")
    settings = workflow.config.get("vdist", {})
    solver = settings.get("solver", {})
    if not isinstance(solver, dict):
        raise ValueError("[vdist.solver] must be a table")
    if solver.keys() - SOLVER_KEYS:
        raise ValueError(f"unsupported [vdist.solver] key(s): {sorted(set(solver) - SOLVER_KEYS)}")
    if solver.get("method", "octree") != "octree":
        raise ValueError('[vdist.solver] method currently supports only "octree"')
    field = FieldSnapshot.read(workflow.field)
    species, normalization = resolve_vdist_species(settings, workflow.plasma, field)
    units = EmsesUnitSystem.from_toml_file(workflow.plasma)
    ids, positions = target_positions(field, step.target, settings, units)
    potential = field.phi_at_many(positions)
    psi = np.asarray(settings["psi_grid"] if "psi_grid" in settings
                     else auto_psi_grid(s.temperature_ev for s in species), dtype=float)
    if psi.ndim != 1 or len(psi) < 2 or not np.isfinite(psi).all() or np.any(np.diff(psi) <= 0):
        raise ValueError("[vdist] psi_grid requires at least two finite, strictly increasing SI voltages")
    slices = split_batches(len(ids), settings.get("batch_size", 4096))
    maps, covered = load_ranges(workflow) if enabled(workflow.config) else ({}, {})
    pending = [row.metadata() for row in species if enabled(workflow.config) and row.species_index not in maps]
    ready = [(row, label) for row, label in zip(species, normalization) if row.metadata() not in pending]
    provider = VelocityBoxProvider(workflow.config.get("vdist_velocity_range", {}), field, maps, units, covered)
    # Validate bounds and configuration before archiving any existing jobs.
    boxes = [provider.boxes(row, potential, positions=positions, kind=step.target) for row, _ in ready]
    kwargs = {key: value for key, value in solver.items() if key not in {"method", "surface_offset", "executable"}}
    command = batch_command(workflow)
    bundle = ensure_bundle(workflow, species)
    old = batch_records(workflow, step.target)
    records = []
    for (row, label), (bounds, sources) in zip(ready, boxes):
        range_inputs = range_result_files(range_directory(workflow, row.species_index)) if enabled(workflow.config) else []
        signature = config_fingerprint(dict(species=row.metadata(), normalization=label,
            ids=ids.tolist(), positions=positions.tolist(), bounds=bounds.tolist(), sources=sources,
            psi=psi.tolist(), solver=kwargs, command=command,
            batch_size=settings.get("batch_size", 4096),
            inputs={str(p): file_fingerprint(p) for p in [*bundle_outputs(workflow.root), *range_inputs]}))
        reusable = [r for r in old if r.get("signature") == signature]
        if len(reusable) == len(slices) and all((Path(r["job_dir"]) / name).is_file()
                for r in reusable for name in ("batch.nml", "targets.npy", "psi.npy", "input.json", "job.sh", "job.json")):
            records.extend(reusable)
            continue
        for number, chunk in enumerate(slices):
            directory = workflow.root / f"prepare/jobs/vdist_{step.target}_{row.species_index}_{number:04d}"
            # Also archive jobs left by a previous backend/plan if not registered.
            workflow.archive(directory)
            targets = emses_targets(positions[chunk], bounds[chunk], units)
            api.write_batch(directory, bundle, row.species_index, targets, psi / units.potential, **kwargs)
            record = dict(job_dir=str(directory), target_ids=ids[chunk].tolist(), species=row.metadata(),
                          density_normalization=label, positions_si=positions[chunk].tolist(),
                          range_source=sources[chunk], chunk_size=kwargs.get("chunk_size", 16),
                          target_count=len(ids[chunk]), signature=signature,
                          range_dependencies=[str(p) for p in range_inputs])
            write_json(directory / "input.json", record)
            write_job_script(directory, f"cd {shlex.quote(str(directory))}\n{command}", python_free=True)
            register_job(directory, kind="vdist", step=step.name, expected=[directory / "out/summary.json"])
            records.append(record)
    keep = {r["job_dir"] for r in records}
    for job in jobs_for_steps(workflow.root, {step.name}):
        if job["job_dir"] not in keep:
            workflow.archive(Path(job["job_dir"]))
    workflow.archive(manifest_path(workflow, step.target))
    write_json(manifest_path(workflow, step.target), dict(schema="drift.vdist_batches", version=1,
        target_kind=step.target, target_ids=ids.tolist(), psi_grid_si=psi.tolist(),
        velocity_scale=units.velocity, potential_scale=units.potential, batches=records, pending_species=pending))
    return ("waiting for range results: " + ", ".join(f"vdist_range_{r['species_index']} ({r['name']})" for r in pending)
            if pending else "completed")


def accumulate_result(je, ji, error_squared, status, slots, result, *, charge, density, velocity_scale):
    """Aggregate SI j=q*n*V_unit*F; error RSS is diagnostic, not a confidence interval."""
    scale = charge * density * velocity_scale
    flux, error = np.asarray(result.flux), np.asarray(result.flux_error)
    expected = (len(slots), je.shape[1])
    codes = np.asarray(result.status)
    if flux.shape != expected or error.shape != expected or codes.shape != (len(slots),):
        raise ValueError("vdist result shape differs from batch plan")
    if not np.isfinite(flux).all() or not np.isfinite(error).all() or np.any(flux < 0) or np.any(error < 0):
        raise ValueError("vdist flux and flux_error must be finite and nonnegative")
    if codes.dtype.kind not in "iu" or np.any((codes < 0) | (codes > 5)):
        raise ValueError("vdist solver status must be an integer in 0..5")
    (je if charge < 0 else ji)[slots] += scale * flux
    error_squared[slots] += (scale * error)**2
    status[slots] = np.maximum(status[slots], codes[:, None])


def collect_batches(workflow, step):
    api = vdist_module("io.batch")
    manifest = read_json(manifest_path(workflow, step.target))
    ids = np.asarray(manifest["target_ids"], dtype=np.int64)
    psi = np.asarray(manifest["psi_grid_si"])
    slots = {int(target): i for i, target in enumerate(ids)}
    shape = (len(ids), len(psi))
    je, ji, errors = (np.zeros(shape) for _ in range(3))
    status = np.zeros(shape, dtype=np.int32)
    diagnostics = {}
    for record in manifest["batches"]:
        result = api.read_batch_results(record["job_dir"])
        if not np.allclose(result.psi_grid, psi / manifest["potential_scale"], rtol=1e-13, atol=0):
            raise ValueError("vdist result psi grid differs from batch plan")
        row = record["species"]
        key = str(row.get("species_index", record["job_dir"]))
        diagnostic = diagnostics.setdefault(key, dict(species_index=row.get("species_index"),
            name=row.get("name", key), target_count=0, root_expanded_count=0))
        diagnostic["target_count"] += len(result.status)
        diagnostic["root_expanded_count"] += int(np.count_nonzero(result.status == 3))
        accumulate_result(je, ji, errors, status, [slots[t] for t in record["target_ids"]], result,
                          charge=row["charge"], density=row["density"], velocity_scale=manifest["velocity_scale"])
    field = FieldSnapshot.read(workflow.field)
    photo, illumination = dust_photoemission(workflow.config, workflow.plasma, field, step.target, ids, psi)
    total = je + ji + photo
    equilibrium, eq_status = equilibrium_from_current_density(psi, total)
    lut = ChargingLUT.from_arrays(psi_grid=psi, j_e=je, j_i=ji, j_photo=photo, j_total=total,
        psi_eq=equilibrium, equilibrium_status=eq_status, solver_status=status, statistical_error=np.sqrt(errors))
    from .lut_interpolation import interpolate_grid_charging_lut, interpolate_surface_charging_lut
    interpolate = interpolate_grid_charging_lut if step.target == "grid" else interpolate_surface_charging_lut
    lut = interpolate(field_path=workflow.field, sparse_lut=lut, target_id=ids,
                      neighbors=workflow.config.get("vdist", {}).get("interpolation_neighbors", 4))
    output = workflow.lut(step.target)
    output.parent.mkdir(parents=True, exist_ok=True)
    lut.write(output)
    with h5py.File(output, "r+") as handle:
        handle.attrs["model"] = "vdist"
        handle.attrs["target_kind"] = step.target
        handle.attrs["node_order"] = "x_fastest" if step.target == "grid" else "face_index"
        handle.attrs["vdist_backend"] = "batch"
        handle.attrs["dust_photoemission"] = illumination
        handle.attrs["error_estimate"] = "RSS of scaled flux_error; not a statistical confidence interval"
        for row in diagnostics.values():
            row["root_expanded_fraction"] = row["root_expanded_count"] / row["target_count"]
        handle.attrs["vdist_root_expansion"] = json.dumps(list(diagnostics.values()), sort_keys=True)


def batch_diagnostics(workflow):
    """Read small manifests/summaries/LUT attributes only; no range arrays on status."""
    from .autorange import range_manifest
    from drift.prepare.workflow_jobs import job_record

    ranges, targets = [], []
    for record in read_json(range_manifest(workflow)).get("jobs", []):
        job = job_record(Path(record["job_dir"]))
        item = dict(species_index=record["species"]["species_index"], name=record["species"]["name"],
                    status=job["status"], source_covered=record["source_covered"])
        if workflow.records.get("vdist_ranges", {}).get("status") != "done":
            item["status"] += " (stale inputs)"
        summary = read_json(Path(record["job_dir"]) / "out/velocity_range/summary.json")
        if summary:
            item["status_counts"] = summary.get("status_counts", {})
        ranges.append(item)
    for kind in ("grid", "surface"):
        rows = {}
        fresh = workflow.records.get(f"vdist_{kind}", {}).get("status") == "done"
        for record in batch_records(workflow, kind):
            species = record["species"]
            i = species["species_index"]
            item = rows.setdefault(i, dict(target_kind=kind, species_index=i, name=species["name"],
                        target_count=0, autorange_count=0, fallback_count=0, stale=not fresh))
            item["target_count"] += record["target_count"]
            item["autorange_count"] += record["range_source"].count("autorange")
            item["fallback_count"] += record["range_source"].count("autorange_fallback")
        for item in rows.values():
            item["autorange_fraction"] = item["autorange_count"] / item["target_count"]
            item["fallback_fraction"] = item["fallback_count"] / item["target_count"]
        lut = workflow.lut(kind)
        if lut.is_file() and workflow.records.get(f"charging_{kind}", {}).get("status") == "done":
            with h5py.File(lut) as handle:
                for item in json.loads(handle.attrs.get("vdist_root_expansion", "[]")):
                    if item["species_index"] in rows:
                        rows[item["species_index"]].update(root_expanded_count=item["root_expanded_count"],
                            root_expanded_fraction=item["root_expanded_fraction"])
        targets.extend(rows.values())
    return dict(ranges=ranges, targets=targets)
