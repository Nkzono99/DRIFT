from __future__ import annotations

from pathlib import Path
from typing import Any, Union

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


def build_surface_table(*, field_path: str, output_path: str) -> None:
    write_surface_table(output_path, FieldSnapshot.read(field_path))


def main(args: Any) -> int:
    build_surface_table(field_path=args.field, output_path=args.output)
    print(f"wrote {args.output}")
    return 0


__all__ = ["HEADER", "build_surface_table", "main", "write_surface_table"]
