from __future__ import annotations

from pathlib import Path
from typing import Any, Optional, Union

import numpy as np

from drift.config import load_toml, section
from drift.io.field_snapshot import FieldSnapshot
from drift.io.release_kernel import LaunchBatch
from drift.io.release_kernel import ReleaseKernels


HEADER = "x,y,z,vx,vy,vz,radius,mass,charge,weight_rate,source_face,size_bin"


def write_launch_table(path: Union[str, Path], launches: LaunchBatch) -> None:
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    count = int(launches.position.shape[0])
    with output.open("w", encoding="utf-8") as handle:
        handle.write(HEADER + "\n")
        for index in range(count):
            row = [
                *launches.position[index],
                *launches.velocity[index],
                launches.radius[index],
                launches.mass[index],
                launches.charge[index],
                launches.weight[index],
                int(launches.source_face[index]),
                int(launches.size_bin[index]),
            ]
            handle.write(_format_row(row) + "\n")


def _format_row(row: list[object]) -> str:
    values = []
    for value in row:
        if isinstance(value, (int, np.integer)):
            values.append(str(int(value)))
        else:
            values.append(f"{float(value):.16e}")
    return ",".join(values)


def build_launch_table(
    *,
    field_path: str,
    release_kernel_path: str,
    config_path: str,
    output_path: str,
    n_particles: Optional[int] = None,
    source_scale: Optional[float] = None,
) -> None:
    config = load_toml(config_path)
    run_config = section(config, "run")
    dust_config = section(config, "dust")
    source_config = section(config, "source")
    n_launches = int(n_particles or run_config.get("n_particles", 1))
    seed = int(run_config.get("random_seed", 0))
    density = float(dust_config.get("density", 3000.0))
    scale = float(source_scale if source_scale is not None else source_config.get("J0", 1.0))

    field = FieldSnapshot.read(field_path)
    release_kernel = ReleaseKernels.read(release_kernel_path)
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


__all__ = ["HEADER", "build_launch_table", "main", "write_launch_table"]
