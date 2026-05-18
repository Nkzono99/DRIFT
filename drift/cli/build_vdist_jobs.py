from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

import numpy as np

from drift.io.field_snapshot import FieldSnapshot


HEADER = [
    "target_kind",
    "target_id",
    "i",
    "j",
    "k",
    "face_id",
    "x",
    "y",
    "z",
    "phi",
    "Ex",
    "Ey",
    "Ez",
    "space_charge_density",
    "accumulated_charge_density",
    "face_area",
    "nx",
    "ny",
    "nz",
    "surface_phi",
    "surface_charge_density",
    "illumination_flag",
    "solar_incidence_angle",
]


def build_vdist_jobs(*, field_path: str, output_path: str, targets: str = "surface") -> None:
    field = FieldSnapshot.read(field_path)
    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    target_mode = str(targets).lower()
    if target_mode not in {"grid", "surface", "both"}:
        raise ValueError("targets must be 'grid', 'surface', or 'both'")
    with output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(HEADER)
        if target_mode in {"grid", "both"}:
            _write_grid_jobs(writer, field)
        if target_mode in {"surface", "both"}:
            _write_surface_jobs(writer, field)


def _write_grid_jobs(writer: csv.writer, field: FieldSnapshot) -> None:
    target_id = 0
    for k, z in enumerate(field.z):
        for j, y in enumerate(field.y):
            for i, x in enumerate(field.x):
                electric = [field.electric_x[i, j, k], field.electric_y[i, j, k], field.electric_z[i, j, k]]
                writer.writerow(
                    _row(
                        target_kind="grid",
                        target_id=target_id,
                        i=i,
                        j=j,
                        k=k,
                        face_id=-1,
                        position=[x, y, z],
                        phi=field.phi[i, j, k],
                        electric=electric,
                        space_charge=_grid_value(field.space_charge_density, i, j, k),
                        accumulated_charge=_grid_value(field.accumulated_charge_density, i, j, k),
                    )
                )
                target_id += 1


def _write_surface_jobs(writer: csv.writer, field: FieldSnapshot) -> None:
    surface = field.surface
    for face in range(surface.nfaces):
        position = surface.face_center[face]
        i, j, k = _nearest_indices(field, position)
        writer.writerow(
            _row(
                target_kind="surface",
                target_id=face,
                i=i,
                j=j,
                k=k,
                face_id=face,
                position=position,
                phi=field.phi_at(position),
                electric=field.electric_field_at(position),
                space_charge=_grid_value(field.space_charge_density, i, j, k),
                accumulated_charge=_grid_value(field.accumulated_charge_density, i, j, k),
                face_area=surface.face_area[face],
                normal=surface.face_normal[face],
                surface_phi=surface.surface_phi[face],
                surface_charge_density=surface.surface_charge_density[face],
                illumination_flag=surface.illumination_flag[face],
                solar_incidence_angle=surface.solar_incidence_angle[face],
            )
        )


def _nearest_indices(field: FieldSnapshot, position: object) -> tuple[int, int, int]:
    p = field.wrap_periodic(position)
    return (
        int(np.argmin(np.abs(field.x - p[0]))),
        int(np.argmin(np.abs(field.y - p[1]))),
        int(np.argmin(np.abs(field.z - p[2]))),
    )


def _grid_value(values: np.ndarray | None, i: int, j: int, k: int) -> float:
    if values is None:
        return np.nan
    return float(values[i, j, k])


def _row(
    *,
    target_kind: str,
    target_id: int,
    i: int,
    j: int,
    k: int,
    face_id: int,
    position: object,
    phi: float,
    electric: object,
    space_charge: float,
    accumulated_charge: float,
    face_area: float = np.nan,
    normal: object = (np.nan, np.nan, np.nan),
    surface_phi: float = np.nan,
    surface_charge_density: float = np.nan,
    illumination_flag: int = -1,
    solar_incidence_angle: float = np.nan,
) -> list[object]:
    x, y, z = np.asarray(position, dtype=np.float64)
    ex, ey, ez = np.asarray(electric, dtype=np.float64)
    nx, ny, nz = np.asarray(normal, dtype=np.float64)
    return [
        target_kind,
        int(target_id),
        int(i),
        int(j),
        int(k),
        int(face_id),
        _float(x),
        _float(y),
        _float(z),
        _float(phi),
        _float(ex),
        _float(ey),
        _float(ez),
        _float(space_charge),
        _float(accumulated_charge),
        _float(face_area),
        _float(nx),
        _float(ny),
        _float(nz),
        _float(surface_phi),
        _float(surface_charge_density),
        int(illumination_flag),
        _float(solar_incidence_angle),
    ]


def _float(value: object) -> str:
    return f"{float(value):.16e}"


def main(args: Any) -> int:
    build_vdist_jobs(field_path=args.field, output_path=args.output, targets=args.targets)
    print(f"wrote {args.output}")
    return 0


__all__ = ["HEADER", "build_vdist_jobs", "main"]
