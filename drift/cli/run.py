from __future__ import annotations

from pathlib import Path
from typing import Any, Optional

from drift.bridge.fortran.pipeline import run_fortran_pipeline
from drift.config import load_toml as _load_toml
from drift.config import section as _section


def run_simulation(
    *,
    field_path: Optional[str] = None,
    charging_lut_path: Optional[str] = None,
    release_kernel_path: Optional[str] = None,
    config_path: str,
    output_path: str,
    n_particles_override: Optional[int] = None,
    raw_output_directory: Optional[str] = None,
    staging_directory: Optional[str] = None,
    executable: Optional[str] = None,
    layout: Optional[str] = None,
) -> None:
    config = _load_toml(config_path)
    output_config = _section(config, "output")
    resolved_layout = str(layout or output_config.get("layout", "auto")).lower()
    run_fortran_pipeline(
        config_path=config_path,
        output_path=output_path,
        field_path=field_path,
        charging_lut_path=charging_lut_path,
        release_kernel_path=release_kernel_path,
        raw_output_directory=raw_output_directory,
        staging_directory=staging_directory,
        executable=executable,
        layout=resolved_layout,
        n_particles=n_particles_override,
    )


def main(args: Any) -> int:
    run_simulation(
        field_path=args.field,
        charging_lut_path=args.charging_lut,
        release_kernel_path=args.release_kernel,
        config_path=args.config,
        output_path=args.output,
        n_particles_override=args.n_particles,
        raw_output_directory=args.raw_output,
        staging_directory=args.staging,
        executable=args.executable,
        layout=args.layout,
    )
    print(f"wrote {Path(args.output).resolve()}")
    return 0


__all__ = ["main", "run_simulation"]
