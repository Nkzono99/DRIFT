from __future__ import annotations

from typing import Any

from drift.prepare.workflow import prepare_phase
from drift.progress import create_progress_reporter


def main(args: Any) -> int:
    progress = create_progress_reporter("scaffold")
    progress(f"reading prepare config {args.config}")
    manifest = prepare_phase(
        config_path=args.config,
        output_directory=args.output,
        mpiemses_output=args.mpiemses_output,
        plasma_toml=args.plasma_toml,
        field_path=args.field,
        charging_lut_path=args.charging_lut,
        surface_charging_lut_path=args.surface_charging_lut,
        release_kernel_path=args.release_kernel,
        beach_path=args.beach,
        release_config_path=args.release_config,
        vdist_targets=args.vdist_targets,
        vdist_command_template=args.vdist_command_template,
        vdist_workdir=args.vdist_workdir,
        vdist_psi_grid=args.vdist_psi,
        vdist_input_units=args.vdist_input_units,
        vdist_max_grid_targets=args.vdist_max_grid_targets,
        beach_representative_count=args.beach_representative_count,
        beach_command_template=args.beach_command_template,
        beach_workdir=args.beach_workdir,
        execute=True,
        run_vdist=False,
        n_particles=args.n_particles,
        progress=progress,
    )
    progress(f"wrote manifest {manifest['outputs']['manifest']}")
    print(f"wrote {manifest['outputs']['manifest']}")
    return 0


__all__ = ["main"]
