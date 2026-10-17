"""Small, self-contained end-to-end flows; no real external solver is needed."""
from __future__ import annotations

import contextlib
import io
import json
import shlex
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np

from drift.cli.init import init_workspace
from drift.cli.import_mpiemses import _update_drift_config
from drift.io.beach_history import BeachChargeHistory
from drift.io.hdf5_schema import validate_charging_lut_schema, validate_field_snapshot_schema, validate_release_kernels_schema
from drift.prepare.state_workflow import Workflow
from drift.prepare.workflow_jobs import submit_jobs


def synthetic_mpiemses(root: Path) -> Path:
    directory = root / "output"
    directory.mkdir(parents=True)
    (root / "plasma.toml").write_text('''[meta.unit_conversion]
dx = 1.0
to_c = 1000.0
[meta.physical]
density_m3 = 1.0e6
[[meta.physical.species]]
qm_sign = -1.0
mass_ratio = 1.0
temperature_eV = 2.0
[[meta.physical.species]]
qm_sign = 1.0
mass_ratio = 1836.152673426
temperature_eV = 0.1
[tmgrid]
nx = 2
ny = 2
nz = 2
[system]
nfbnd = [0, 0, 1]
mtd_vbnd = [0, 0, 1]
[[ptcond.boundaries]]
type = "flat-surface"
zssurf = 0.0
[[species]]
label = "electron"
nflag_emit = 0
[[species]]
label = "ion"
nflag_emit = 0
''', encoding="utf-8")
    for name in ("ex", "ey", "ez", "phisp"):
        with h5py.File(directory / f"{name}00_0000.h5", "w") as handle:
            handle.create_group(name).create_dataset("0000", data=np.zeros((3, 3, 3)))
    return root


def fake_solver_settings(root: Path, level: int) -> dict:
    writer = root / "fake_currents.py"
    writer.write_text("import pathlib,sys\npathlib.Path(sys.argv[1]).write_text("
                      "'psi,j_e,j_i\\n-10,-0.1,1\\n0,-1,1\\n10,-2,0.1\\n')\n", encoding="utf-8")
    settings = {"vdist": {"backend": "command", "command_template": f"{shlex.quote(sys.executable)} {shlex.quote(str(writer))} {{output_csv_q}}",
                           "input_unit_system": "si", "output_unit_system": "si", "species_mode": "combined",
                           "max_grid_targets": 2, "max_surface_targets": 2},
                "jobs.vdist": {"launcher_template": "bash {job_sh_q}"}}
    if level == 3:
        fixture = root / "fixture_beach_charge_history.h5"
        BeachChargeHistory.from_arrays(time=[0., 1.],
            node_position=[[0,0,-1], [1,0,-1], [0,1,-1], [0,0,0], [1,0,0], [0,1,0]],
            element_connectivity=[[0,1,2], [3,4,5]], element_area=[1., 1.], object_id=[0,1],
            q_mesh=[[1.e-12,2.e-12], [2.e-12,4.e-12]], phi_mesh=np.zeros((2,2)), target_flag=[0,1]).write(fixture)
        settings["beach_cases"] = {"representative_count": 2,
                                    "command_template": f"cp {shlex.quote(str(fixture))} {{output_h5_q}}"}
        settings["jobs.beach"] = {"launcher_template": "bash {job_sh_q}"}
    return settings


def workflow_level(level: int, root: Path) -> dict:
    init_workspace(root=root, level=level)
    config = root / "drift.toml"
    if level:
        source = synthetic_mpiemses(root.parent / f"emses{level}")
        _update_drift_config(config, {"fields": {"emses_output_directory": str(source)}})
    if level >= 2:
        _update_drift_config(config, fake_solver_settings(root, level))
    report = Workflow(config).run()
    if level >= 2:
        # Tests exercise both launcher-template and --local routes independently.
        submit_jobs(report["jobs"], settings={}, local=True, dry_run=False)
        if level == 3 and not any(j["kind"] == "beach" for j in report["jobs"]):
            raise AssertionError("BEACH jobs were not prepared")
        report = Workflow(config).run(collection_only=True)
    validate_field_snapshot_schema(root / "inputs/field_snapshot.h5")
    validate_release_kernels_schema(root / "products/release_kernels.h5")
    if level:
        validate_charging_lut_schema(root / "products/charging_lut.h5")
    if report["pending"]:
        raise AssertionError(json.dumps(report, indent=2))
    again = Workflow(config).run()
    if again["changed_steps"]:
        raise AssertionError(f"second prepare was not a no-op: {again['changed_steps']}")
    return report


def validate_workflow() -> None:
    with tempfile.TemporaryDirectory(prefix="drift-workflow-") as directory:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            for level in range(4):
                workflow_level(level, Path(directory) / f"level{level}")
            import importlib.util
            if importlib.util.find_spec("vdsolverf") is not None:
                from .vdist_batch import batch_executable, workflow_batch
                if batch_executable():
                    workflow_batch(Path(directory) / "level2_batch")
                    workflow_batch(Path(directory) / "level2_autorange", autorange=True)
