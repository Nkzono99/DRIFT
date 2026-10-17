"""Optional level-2 validation with real vdist fields, moments, and batch output."""
from __future__ import annotations

import importlib.util
import shutil
from pathlib import Path

import h5py
import numpy as np

from drift.cli.import_mpiemses import _update_drift_config
from drift.cli.init import init_workspace
from drift.io.charging_lut import ChargingLUT
from drift.io.hdf5_schema import validate_charging_lut_schema
from drift.prepare.state import read_json
from drift.prepare.state_workflow import Workflow
from .workflow import synthetic_mpiemses


def batch_executable():
    """Prefer PATH; a source checkout may also contain a built serial binary."""
    found = shutil.which("vdsolverf-batch")
    if found:
        return found
    spec = importlib.util.find_spec("vdsolverf")
    if spec and spec.origin:
        candidate = Path(spec.origin).resolve().parents[1] / "build/batch-serial/bin/vdsolverf-batch"
        if candidate.is_file():
            return str(candidate)
    return None


def prepare_batch_case(root: Path, executable="vdsolverf-batch", *, autorange=False):
    init_workspace(root=root, level=2)
    source = synthetic_mpiemses(root.parent / (root.name + "_emses"))
    plasma = source / "plasma.toml"
    text = plasma.read_text().replace('label = "electron"', 'label = "electron"\nqm = -1.0\nwp = 0.1\npath = 0.2\npeth = 0.2\nvdri = 0.0')
    text = text.replace('label = "ion"', 'label = "ion"\nqm = 0.01\nwp = 0.01\npath = 0.1\npeth = 0.1\nvdri = 0.0')
    # The MPIEMSES converter installed with emout 2.16 rejects descriptive
    # species labels; solver indices remain 0/1 without these optional labels.
    text = text.replace('label = "electron"\n', '').replace('label = "ion"\n', '')
    text = text.replace('[tmgrid]', '[tmgrid]\ndt = 2.0').replace('[system]', '[system]\nnpbnd = [[2, 2, 2], [2, 2, 2]]')
    text += '\n[esorem]\nemflag = 0\n[plasma]\nwc = 0.0\nphiz = 0.0\nphixy = 0.0\n[digcon]\nifdiag = 1\n'
    plasma.write_text(text)
    for name in ("rex", "rey", "rez", "rbx", "rby", "rbz"):
        with h5py.File(source / "output" / f"{name}00_0000.h5", "w") as handle:
            handle.create_group(name).create_dataset("0000", data=np.zeros((3, 3, 3)))
    config = root / "drift.toml"
    _update_drift_config(config, {
        "fields": {"emses_output_directory": str(source), "emses_timestep": 0},
        "vdist": {"backend": "batch", "batch_size": 2, "max_grid_targets": 3, "max_surface_targets": 2,
                  "psi_grid": [-10., 0., 10.]},
        "vdist.solver": {"executable": executable, "max_step": 32, "scout_bins": [3, 3, 3],
                         "max_depth": 1, "max_samples_per_cell": 1024, "max_leaves_per_cell": 64,
                         "max_expansions": 0, "chunk_size": 1},
        "jobs.vdist": {"run_prefix": ""}})
    if autorange:
        _update_drift_config(config, {"vdist_velocity_range": {"mode": "autorange"},
            "vdist_velocity_range.autorange": {"dt": .25, "max_step": 32, "use_adaptive_dt": True,
                "minimum_count": 1, "validate": False}})
    return config


def workflow_batch(root: Path, *, executable=None, autorange=False):
    """Compare the in-process API and serial chunks, then build both dense LUTs.

    Invoke only on a compute node. Autorange adds a Python-free range-job wave
    before preparing/submitting the dependent current batches.
    """
    import f90nml
    from vdsolverf.emses import get_dust_currents
    from vdsolverf.io.batch import read_batch_results
    from vdsolverf.io.field_bundle import read_field_bundle
    from drift.cli import main

    executable = executable or batch_executable()
    if executable is None:
        raise ValueError("optional batch validation needs a built vdsolverf-batch executable")
    config = prepare_batch_case(root, executable, autorange=autorange)
    report = Workflow(config).run()
    if autorange:
        if len(report["jobs"]) != 2 or any("vdist_range_" not in j["name"] for j in report["jobs"]):
            raise AssertionError("current batches escaped the range dependency gate")
        if main(["submit", "--only", "vdist", "--local", "--config", str(config)]) != 0:
            raise AssertionError("drift range submit --local failed")
        report = Workflow(config).run()
        if any(read_json(root / f"prepare/vdist/{kind}/batches.json")["pending_species"] for kind in ("grid", "surface")):
            raise AssertionError("complete range results did not unlock current batches")
    references = {}
    bundle = read_field_bundle(root / "prepare/vdist/field_bundle")
    for job in report["jobs"]:
        if "vdist_range_" in job["name"]:
            continue
        directory = Path(job["job_dir"])
        targets = np.load(directory / "targets.npy")
        options = dict(f90nml.read(directory / "batch.nml")["vdsolverf_batch"])
        for key in ("mode", "bundle_dir", "chunk_size", "output_dir"):
            options.pop(key)
        references[str(directory)] = get_dust_currents(bundle.metadata["directory"],
            istep=bundle.metadata["istep"], positions=targets[:, :3], velocity_bounds=targets[:, 3:],
            psi_grid=np.load(directory / "psi.npy"), field_bundle=bundle, n_threads=1, **options)
    if main(["submit", "--only", "vdist", "--local", "--config", str(config)]) != 0:
        raise AssertionError("drift submit --local failed")
    for directory, reference in references.items():
        result = read_batch_results(directory)
        for name in ("flux", "flux_error", "status", "sample_count", "terminal_box_count"):
            np.testing.assert_allclose(getattr(result, name), getattr(reference, name), rtol=1e-12, atol=0)
    if main(["build", "--config", str(config)]) != 0:
        raise AssertionError("drift build failed")
    for name in ("charging_lut.h5", "surface_charging_lut.h5"):
        path = root / "products" / name
        validate_charging_lut_schema(path)
        lut = ChargingLUT.read(path)
        if not np.isfinite(lut.psi_eq).all():
            raise AssertionError("batch LUT equilibrium is not finite")
    if any(root.glob("prepare/vdist/**/currents.csv")):
        raise AssertionError("batch workflow wrote intermediate currents.csv")
    report = Workflow(config).run()
    if report["pending"] or report["changed_steps"]:
        raise AssertionError("batch workflow is not up to date after build")
    if autorange:
        diagnostics = report["vdist_diagnostics"]
        if len(diagnostics["ranges"]) != 2 or len(diagnostics["targets"]) != 4:
            raise AssertionError("missing per-species range diagnostics")
        if not any(r["autorange_fraction"] > 0 for r in diagnostics["targets"]):
            raise AssertionError("synthetic autorange workflow only exercised thermal fallback")
        if any("root_expanded_fraction" not in r for r in diagnostics["targets"]):
            raise AssertionError("missing per-species octree expansion diagnostics")
    return report
