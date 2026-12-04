"""Workspace presets: one runtime base with source-specific fragments."""
from __future__ import annotations

import json

BASE = '''#:schema https://raw.githubusercontent.com/Nkzono99/DRIFT/main/schemas/drift_config.schema.json

[pipeline]
level = {level}
fields = "{fields}"
charging = "{charging}"
release = "{release}"
release_config = "release_kernel.toml"

[run]
random_seed = 12345

[time]
dt = 0.001
max_time = 1.0
max_steps = 1000
output_interval = 100

[fields]
field_snapshot = "inputs/field_snapshot.h5"
electric = [0.0, 0.0, 0.0]
magnetic = [0.0, 0.0, 0.0]
{field_options}
[dust]
density = 3000.0

[charging]
mode = "{mode}"
{charging_paths}
[forces]
electrostatic = true
gravity = true

[gravity]
acceleration = [0.0, 0.0, -1.62]

[collision]
mode = "stick"

[domain]
lower = [-1.0, -1.0, 0.0]
upper = [1.0, 1.0, 2.0]
periodic_axes = [false, false, false]

[source]
scale = 1.0
macro_particles_per_step = 10
start_step = 0
end_step = -1
release_kernels = "products/release_kernels.h5"

[output]
directory = "output"

[parallel]
particle_parallel = true
nodes = [1, 1, 1]

[jobs.sim]
# Set a scheduler launcher (e.g. "sbatch {{job_sh_q}}") before drift run.
launcher_template = ""
# MPI launch inside the allocation, e.g. "srun --mpi=pmi2" on KUDPC.
run_prefix = ""
executable = "drift-sim"
'''

OML = '''
[oml]
species = "auto"
reference = "z_upper"
'''
VDIST = '''
[vdist]
backend = "batch"
species = "auto"
batch_size = 4096
# psi_grid omitted: automatic +/-12 kT/e of the hottest species, 257 points.
max_grid_targets = 8192
max_surface_targets = 8192
[vdist_velocity_range]
mode = "thermal"
coverage_sigma = 5.0

[vdist.solver]
executable = "vdsolverf-batch"
method = "octree"
max_step = 30000
surface_offset = 0.5

[jobs.vdist]
# Set a scheduler launcher, e.g. "sbatch {job_sh_q}", or submit --local.
launcher_template = ""
run_prefix = ""
'''
BEACH = '''
[beach_cases]
representative_count = 16
# Set your BEACH wrapper; it must write beach_charge_history.h5.
command_template = ""

[jobs.beach]
# Set a scheduler launcher, e.g. "sbatch {job_sh_q}", or submit --local.
launcher_template = ""
'''
RELEASE_BASE = '''[dust]
size_bins = [1.0e-6]
density = 3000.0

[source]
flux = 1.0
rate_model = "uniform"
use_charging_lut_release_gate = false

[source_geometry]
method = "area_stratified"
max_sources = 8192

[launch]
speed = 0.1
charge = 0.0
charge_model = "{charge_model}"
'''


def workspace_templates(level: int, *, emses_directory: str | None = None) -> tuple[str, str]:
    if type(level) is not int or not 0 <= level <= 3:
        raise ValueError("level must be an integer from 0 to 3")
    if level == 0 and emses_directory is not None:
        raise ValueError("--emses-dir requires a level 1–3 MPIEMSES3D preset")
    fields = "uniform" if level == 0 else "mpiemses"
    charging = ("fixed", "oml_maxwell", "vdist", "vdist")[level]
    release = "beach" if level == 3 else "model"
    runtime = BASE.format(
        level=level, fields=fields, charging=charging, release=release,
        field_options='' if level == 0 else
        '# Set the finished MPIEMSES3D simulation root before drift prepare.\n'
        f'emses_output_directory = {json.dumps(emses_directory or "", ensure_ascii=False)}\n'
        'plasma_toml = "inputs/plasma.toml"\n',
        mode="fixed" if level == 0 else "current_balance",
        charging_paths='' if level == 0 else
        'charging_lut = "products/charging_lut.h5"\n'
        'surface_charging_lut = "products/surface_charging_lut.h5"\n',
    )
    runtime += OML if level == 1 else VDIST if level >= 2 else ''
    if level == 3:
        runtime += BEACH
    release_text = RELEASE_BASE.format(charge_model="fixed" if level == 0 else
                                       "beach_q_crit" if level == 3 else "surface_equilibrium")
    return runtime, release_text
