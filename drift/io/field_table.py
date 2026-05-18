from __future__ import annotations

from pathlib import Path
from typing import Union

from drift.io.field_snapshot import FieldSnapshot


HEADER = "i,j,k,x,y,z,Ex,Ey,Ez"


def write_field_table(path: Union[str, Path], field: FieldSnapshot) -> None:
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8") as handle:
        handle.write(HEADER + "\n")
        for k, z in enumerate(field.z):
            for j, y in enumerate(field.y):
                for i, x in enumerate(field.x):
                    electric = field.electric_field_at([x, y, z])
                    values = [
                        i,
                        j,
                        k,
                        float(x),
                        float(y),
                        float(z),
                        float(electric[0]),
                        float(electric[1]),
                        float(electric[2]),
                    ]
                    handle.write(_format_row(values) + "\n")


def _format_row(row: list[object]) -> str:
    values = []
    for value in row:
        if isinstance(value, int):
            values.append(str(value))
        else:
            values.append(f"{float(value):.16e}")
    return ",".join(values)


__all__ = ["HEADER", "write_field_table"]
