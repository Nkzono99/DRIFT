from __future__ import annotations

from pathlib import Path
from typing import Union

from drift.io.field_snapshot import FieldSnapshot


HEADER = (
    "face_id,x0,y0,z0,x1,y1,z1,x2,y2,z2,area,nx,ny,nz,"
    "surface_phi,surface_charge_density,illumination_flag,solar_incidence_angle"
)


def write_surface_table(path: Union[str, Path], field: FieldSnapshot) -> None:
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    surface = field.surface
    with output.open("w", encoding="utf-8") as handle:
        handle.write(HEADER + "\n")
        for face_id in range(surface.nfaces):
            triangle = surface.triangle(face_id)
            row = [
                face_id,
                *triangle[0],
                *triangle[1],
                *triangle[2],
                surface.face_area[face_id],
                *surface.face_normal[face_id],
                surface.surface_phi[face_id],
                surface.surface_charge_density[face_id],
                int(surface.illumination_flag[face_id]),
                surface.solar_incidence_angle[face_id],
            ]
            handle.write(_format_row(row) + "\n")


def _format_row(row: list[object]) -> str:
    values = []
    for value in row:
        if isinstance(value, int):
            values.append(str(value))
        else:
            values.append(f"{float(value):.16e}")
    return ",".join(values)


__all__ = ["HEADER", "write_surface_table"]
