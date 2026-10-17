"""Tier-2 range jobs and conservative cell lookup (no native import at import time)."""
from pathlib import Path
import shlex

import numpy as np

from drift.config import load_toml
from drift.charging.photoemission_config import _resolve_species_groups
from drift.prepare.plasma_species import _value
from drift.prepare.state import file_fingerprint, read_json, write_json
from drift.prepare.workflow_jobs import jobs_for_steps, register_job, write_job_script
from .dependency import vdist_module

RANGE_DEFAULTS = dict(dt=.25, max_step=30000, use_adaptive_dt=True, coverage_sigma=5.,
                      safety_factor=1.25, source_samples_per_cell=1, minimum_count=4,
                      accumulator_cache_size=20000)
RANGE_ARRAYS = ("vx_min", "vx_max", "vy_min", "vy_max", "vz_min", "vz_max",
                "weight_sum", "confidence", "count", "status")


def enabled(config):
    return config.get("vdist_velocity_range", {}).get("mode", "thermal") == "autorange"


def range_settings(mapping):
    raw = mapping.get("autorange", {})
    if not isinstance(raw, dict):
        raise ValueError("[vdist_velocity_range.autorange] must be a table")
    unknown = raw.keys() - RANGE_DEFAULTS.keys() - {"coverage_mode", "eps_rel", "fallback_radius", "validate"}
    if unknown:
        raise ValueError(f"unsupported [vdist_velocity_range.autorange] keys: {sorted(unknown)}")
    validate = raw.get("validate", False)
    if type(validate) is not bool:
        raise ValueError("autorange validate must be boolean")
    if validate:
        raise ValueError("autorange validate=true is not implemented: validate_and_expand_velocity_range_map "
                         "requires a separate Python+vdist compute-node stage; use validate=false")
    radius = raw.get("fallback_radius", 2)
    if type(radius) is not int or radius < 0:
        raise ValueError("autorange fallback_radius must be a nonnegative integer")
    settings = {**RANGE_DEFAULTS, **{k: v for k, v in raw.items() if k not in {"fallback_radius", "validate"}}}
    for key in ("max_step", "source_samples_per_cell", "minimum_count", "accumulator_cache_size"):
        if type(settings[key]) is not int or not 0 < settings[key] < np.iinfo(np.int32).max:
            raise ValueError(f"autorange {key} must be a positive int32 integer")
    for key in ("dt", "coverage_sigma", "safety_factor"):
        value = settings[key]
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not np.isfinite(value) or value <= 0:
            raise ValueError(f"autorange {key} must be finite and positive")
    if settings["safety_factor"] < 1:
        raise ValueError("autorange safety_factor must be at least 1")
    if type(settings["use_adaptive_dt"]) is not bool:
        raise ValueError("autorange use_adaptive_dt must be boolean")
    mode = settings.get("coverage_mode", "sigma")
    if mode not in {"sigma", "relative_density"}:
        raise ValueError("autorange coverage_mode must be sigma or relative_density")
    if "eps_rel" in settings and mode != "relative_density":
        raise ValueError("autorange eps_rel requires coverage_mode=relative_density")
    if mode == "relative_density":
        if "coverage_sigma" in raw:
            raise ValueError("choose autorange coverage_sigma OR coverage_mode=relative_density + eps_rel")
        eps = settings.setdefault("eps_rel", 1e-6)
        if isinstance(eps, bool) or not isinstance(eps, (int, float)) or not np.isfinite(eps) or not 0 < eps < 1:
            raise ValueError("autorange eps_rel must be between 0 and 1")
        settings.pop("coverage_sigma")
    return settings, radius


def source_coverage(plasma, species):
    """Unknown/non-boundary sources cannot borrow a boundary-only envelope."""
    data = load_toml(str(plasma))
    entries = _resolve_species_groups(data)
    result = {}
    for row in species:
        i = row.species_index
        entry = entries[i] if i < len(entries) else {}
        flag = int(_value(data, entry, i, "emissn", "nflag_emit", 0))
        patches = int(_value(data, entry, i, "emissn", "nepl", 0))
        raycast = data.get("emissn", {}).get("use_raycast", False) and flag == 2
        result[i] = not raycast and (flag == 0 or patches > 0)
    return result


def range_directory(workflow, index):
    return workflow.root / f"prepare/jobs/vdist_range_{index}"


def range_manifest(workflow):
    return workflow.root / "prepare/vdist/velocity_range/jobs.json"


def range_result_files(directory):
    output = Path(directory) / "out/velocity_range"
    return [output / "summary.json", *[output / f"{key}.npy" for key in RANGE_ARRAYS]]


def result_fingerprints(workflow):
    return {str(path): file_fingerprint(path) for record in read_json(range_manifest(workflow)).get("jobs", [])
            for path in range_result_files(record["job_dir"])}


def prepare_ranges(workflow, step):
    from drift.io.field_snapshot import FieldSnapshot
    from .species import resolve_vdist_species
    from .batch_workflow import ensure_bundle, batch_command

    settings, _ = range_settings(workflow.config.get("vdist_velocity_range", {}))
    species, _ = resolve_vdist_species(workflow.config.get("vdist", {}), workflow.plasma,
                                      FieldSnapshot.read(workflow.field))
    coverage = source_coverage(workflow.plasma, species)
    bundle = ensure_bundle(workflow, species)
    api = vdist_module("io.batch")
    command = batch_command(workflow)
    for job in jobs_for_steps(workflow.root, {step.name}):
        workflow.archive(Path(job["job_dir"]))
    records = []
    for row in species:
        directory = range_directory(workflow, row.species_index)
        workflow.archive(directory)
        api.write_range_batch(directory, bundle, row.species_index, **settings)
        record = dict(job_dir=str(directory), species=row.metadata(), source_covered=coverage[row.species_index])
        write_json(directory / "input.json", record)
        write_job_script(directory, f"cd {shlex.quote(str(directory))}\n{command}", python_free=True)
        register_job(directory, kind="vdist", step=step.name, expected=range_result_files(directory))
        records.append(record)
    write_json(range_manifest(workflow), dict(jobs=records))


def load_ranges(workflow):
    """Only complete maps pass the gate, including all ten native array products."""
    api = vdist_module("io.batch")
    maps, covered = {}, {}
    for record in read_json(range_manifest(workflow)).get("jobs", []):
        index = record["species"]["species_index"]
        covered[index] = record["source_covered"]
        if all(p.is_file() for p in range_result_files(record["job_dir"])):
            maps[index] = api.read_range_batch_results(record["job_dir"])
    return maps, covered


def lookup_boxes(range_map, positions, *, kind, radius):
    """Grid: [lo,hi) cells (upper domain node belongs to last cell).

    Surface: nearest cell centre after offset; invalid cell uses a Chebyshev
    radius union of status-0 cells. No periodic wrap and no grid extrapolation.
    Status LOW_COUNT/NO_HIT is deliberately rejected even with finite bounds.
    """
    if kind not in {"grid", "surface"}:
        raise ValueError("autorange target kind must be grid or surface")
    positions = np.asarray(positions, dtype=float)
    if positions.ndim != 2 or positions.shape[1] != 3 or not np.isfinite(positions).all():
        raise ValueError("autorange positions must be finite (n,3)")
    bounds = np.stack([getattr(range_map, key) for key in RANGE_ARRAYS[:6]], axis=-1)
    good = ((np.asarray(range_map.status) == 0) & np.isfinite(bounds).all(axis=-1)
            & (bounds[..., 1::2] > bounds[..., 0::2]).all(axis=-1))
    output = np.zeros((len(positions), 6))
    valid = np.zeros(len(positions), dtype=bool)
    edges = [range_map.x_edges, range_map.y_edges, range_map.z_edges]
    for n, position in enumerate(positions):
        indices = []
        outside = False
        for value, axis in zip(position, edges):
            # SI conversion can put an exact EMSES node one ULP below its
            # edge (or just outside the upper domain node). Preserve ties.
            nearest = np.clip(np.searchsorted(axis, value), 0, len(axis) - 1)
            for edge in axis[max(0, nearest-1):nearest+1]:
                if abs(value - edge) <= 8 * np.finfo(float).eps * max(1., abs(edge)):
                    value = edge
                    break
            if kind == "grid":
                outside |= value < axis[0] or value > axis[-1]
            # For a uniform EMSES grid, clamped containing-cell indices are
            # exactly the nearest-centre indices, with ties assigned upwards.
            indices.append(int(np.clip(np.searchsorted(axis, value, side="right") - 1, 0, len(axis) - 2)))
        if outside:
            continue
        ix, iy, iz = indices
        if good[iz, iy, ix]:
            output[n], valid[n] = bounds[iz, iy, ix], True
        elif kind == "surface":
            region = tuple(slice(max(0, i-radius), min(size, i+radius+1))
                           for i, size in zip((iz, iy, ix), good.shape))
            neighbors = bounds[region][good[region]]
            if len(neighbors):
                output[n, 0::2] = neighbors[:, 0::2].min(axis=0)
                output[n, 1::2] = neighbors[:, 1::2].max(axis=0)
                valid[n] = True
    return output, valid
