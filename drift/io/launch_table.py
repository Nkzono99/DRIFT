from __future__ import annotations

from pathlib import Path
from typing import Union

import numpy as np

from drift.io.release_kernel import LaunchBatch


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


__all__ = ["HEADER", "write_launch_table"]
