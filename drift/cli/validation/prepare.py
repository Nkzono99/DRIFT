from __future__ import annotations

import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

from .fixtures import surface_field as _surface_field

from drift.io.beach_history import BeachChargeHistory
from drift.io.hdf5_schema import validate_charging_lut_schema
from drift.io.hdf5_schema import validate_release_kernels_schema
from drift.prepare.workflow import prepare_phase


def _script_command(path: Path, *args: str) -> str:
    parts = [sys.executable, str(path), *args]
    if os.name == "nt":
        return subprocess.list2cmdline(parts)
    return " ".join(shlex.quote(part) for part in parts)


def validate_prepare_pipeline() -> None:
    field = _surface_field()
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        field_path = tmp_path / "field_snapshot.h5"
        beach_path = tmp_path / "beach_charge_history.h5"
        release_config_path = tmp_path / "release_kernel.toml"
        run_config_path = tmp_path / "drift.toml"
        writer_path = tmp_path / "write_vdist_currents.py"
        prepare_dir = tmp_path / "prepare"
        field.write(field_path)
        BeachChargeHistory.from_arrays(
            time=[0.0, 1.0],
            node_position=np.array(
                [
                    [0.0, 0.0, -1.0],
                    [1.0, 0.0, -1.0],
                    [0.0, 1.0, -1.0],
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                ],
                dtype=np.float64,
            ),
            element_connectivity=np.array([[0, 1, 2], [3, 4, 5]], dtype=np.int64),
            element_area=[1.0, 1.0],
            object_id=[0, 1],
            q_mesh=np.array([[1.0e-12, 2.0e-12], [2.0e-12, 4.0e-12]], dtype=np.float64),
            phi_mesh=np.zeros((2, 2), dtype=np.float64),
            target_flag=[0, 1],
        ).write(beach_path)
        release_config_path.write_text(
            """
[dust]
size_bins = [1.0e-6]
density = 3000.0

[source]
flux = 1.0
use_beach_charging_time = false
use_charging_lut_release_gate = false

[adhesion]
model = "vdw_work"
hamaker_constant = 1.0e-40
contact_distance = 1.0e-9
cutoff_distance = 11.0e-9
roughness_factor = 0.5
contact_count = 1.0
peel_factor = 0.25
""",
            encoding="utf-8",
        )
        run_config_path.write_text(
            """
[run]
random_seed = 7

[time]
dt = 0.01
max_time = 0.02
max_steps = 2

[dust]
density = 3000.0

[charging]
mode = "equilibrium"

[forces]
gravity = false

[source]
scale = 1.0
""",
            encoding="utf-8",
        )
        writer_path.write_text(
            "from pathlib import Path\n"
            "import sys\n"
            "Path(sys.argv[2]).write_text("
            "'psi,j_e,j_i,tau_Q,psi_eq\\n"
            "-1.0,-2.0,1.0,0.5,0.0\\n"
            "0.0,-1.0,1.0,0.5,0.0\\n', "
            "encoding='utf-8')\n",
            encoding="utf-8",
        )

        manifest = prepare_phase(
            config_path=str(run_config_path),
            output_directory=str(prepare_dir),
            field_path=str(field_path),
            beach_path=str(beach_path),
            release_config_path=str(release_config_path),
            execute=True,
            run_vdist=True,
            vdist_targets="both",
            vdist_command_template=_script_command(writer_path, "{input_json_q}", "{output_csv_q}"),
            vdist_psi_grid=[-1.0, 0.0],
        )
        validate_charging_lut_schema(prepare_dir / "vdist" / "grid" / "charging_lut.h5")
        validate_release_kernels_schema(prepare_dir / "release_kernels" / "release_kernels.h5")
        steps = {step["name"]: step["status"] for step in manifest["steps"]}
        if steps.get("import_grid_vdist_currents") != "done":
            raise AssertionError("prepare pipeline did not import grid vdist currents")
        if steps.get("import_surface_vdist_currents") != "done":
            raise AssertionError("prepare pipeline did not import surface vdist currents")


__all__ = ["validate_prepare_pipeline"]
