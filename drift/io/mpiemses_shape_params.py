from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

from drift.io.mpiemses_boundary_config import AXES


@dataclass(frozen=True)
class SphereParams:
    center: object
    radius: float


@dataclass(frozen=True)
class CylinderParams:
    origin: object
    radius: float
    height: float
    axis: str
    open_side: bool = False


@dataclass(frozen=True)
class DiskParams:
    origin: object
    height: float
    radius: float
    inner_radius: float
    axis: str


@dataclass(frozen=True)
class CircleParams:
    center: object
    radius: float
    axis: str


def object_cylinder_params(
    align: int,
    radius: float,
    edge: object,
    coord: object,
) -> Optional[CylinderParams]:
    edge_values = [float(value) for value in edge]
    coord_values = [float(value) for value in coord]
    if len(edge_values) < 2 or len(coord_values) < 2:
        return None
    lower = min(edge_values[0], edge_values[1])
    upper = max(edge_values[0], edge_values[1])
    height = upper - lower
    if align == 1:
        origin = [lower, coord_values[0], coord_values[1]]
        axis = "x"
    elif align == 2:
        origin = [coord_values[0], lower, coord_values[1]]
        axis = "y"
    else:
        origin = [coord_values[0], coord_values[1], lower]
        axis = "z"
    return CylinderParams(origin, radius, height, axis)


def boundary_sphere_params(entry: dict) -> Optional[SphereParams]:
    center = entry_value(entry, "sphere_origin", None)
    radius = entry_value(entry, "sphere_radius", None)
    if center is None or radius is None:
        return None
    return SphereParams(center, float(radius))


def boundary_cylinder_params(
    btype: str,
    entry: dict,
) -> Optional[CylinderParams]:
    origin = entry_value(entry, "cylinder_origin", None)
    radius = entry_value(entry, "cylinder_radius", None)
    height = entry_value(entry, "cylinder_height", None)
    if origin is None or radius is None or height is None:
        return None
    return CylinderParams(origin, float(radius), float(height), axis_suffix(btype), btype.startswith("open-"))


def boundary_disk_params(
    btype: str,
    entry: dict,
) -> Optional[DiskParams]:
    origin = entry_value(entry, "disk_origin", None)
    height = entry_value(entry, "disk_height", None)
    radius = entry_value(entry, "disk_radius", None)
    inner_radius = entry_value(entry, "disk_inner_radius", 0.0)
    if origin is None or height is None or radius is None or inner_radius is None:
        return None
    return DiskParams(origin, float(height), float(radius), float(inner_radius), axis_suffix(btype))


def boundary_circle_params(
    btype: str,
    entry: dict,
) -> Optional[CircleParams]:
    center = entry_value(entry, "circle_origin", None)
    radius = entry_value(entry, "circle_radius", None)
    if center is None or radius is None:
        return None
    return CircleParams(center, float(radius), axis_suffix(btype))


def boundary_plane_circle_params(
    btype: str,
    entry: dict,
) -> Optional[CircleParams]:
    center = entry_value(entry, "plane_with_circle_origin", None)
    radius = entry_value(entry, "plane_with_circle_radius", None)
    if center is None or radius is None:
        return None
    return CircleParams(center, float(radius), axis_suffix(btype))


def entry_value(entry: dict, key: str, default: object = None) -> object:
    return entry.get(key, default)


def axis_suffix(name: str) -> str:
    axis = name[-1]
    if axis not in AXES:
        raise ValueError(f"unsupported finbound axis suffix in {name!r}")
    return axis


__all__ = [
    "CircleParams",
    "CylinderParams",
    "DiskParams",
    "SphereParams",
    "axis_suffix",
    "boundary_circle_params",
    "boundary_cylinder_params",
    "boundary_disk_params",
    "boundary_plane_circle_params",
    "boundary_sphere_params",
    "entry_value",
    "object_cylinder_params",
]
