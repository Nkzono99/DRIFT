from __future__ import annotations

from pathlib import Path
from typing import Any, Optional

import numpy as np

from drift.io.field_snapshot import FieldSnapshot
from drift.io.launch_table import write_launch_table
from drift.io.release_kernel import ReleaseKernel


def _load_toml(path: str) -> dict[str, Any]:
    try:
        import tomllib
    except ImportError:
        import tomli as tomllib
    with open(path, "rb") as handle:
        return tomllib.load(handle)


def _section(config: dict[str, Any], name: str) -> dict[str, Any]:
    value = config.get(name, {})
    if not isinstance(value, dict):
        raise ValueError(f"[{name}] must be a table")
    return value


def build_launch_table(
    *,
    field_path: str,
    release_kernel_path: str,
    config_path: str,
    output_path: str,
    n_particles: Optional[int] = None,
    source_scale: Optional[float] = None,
) -> None:
    config = _load_toml(config_path)
    run_config = _section(config, "run")
    dust_config = _section(config, "dust")
    source_config = _section(config, "source")
    n_launches = int(n_particles or run_config.get("n_particles", 1))
    seed = int(run_config.get("random_seed", 0))
    density = float(dust_config.get("density", 3000.0))
    scale = float(source_scale if source_scale is not None else source_config.get("J0", 1.0))

    field = FieldSnapshot.read(field_path)
    release_kernel = ReleaseKernel.read(release_kernel_path)
    launches = release_kernel.sample_launches(
        field,
        n_particles=n_launches,
        rng=np.random.default_rng(seed),
        dust_density=density,
        source_scale=scale,
    )
    write_launch_table(Path(output_path), launches)


def main(args: Any) -> int:
    build_launch_table(
        field_path=args.field,
        release_kernel_path=args.release_kernel,
        config_path=args.config,
        output_path=args.output,
        n_particles=args.n_particles,
        source_scale=args.source_scale,
    )
    print(f"wrote {args.output}")
    return 0


__all__ = ["build_launch_table", "main"]
