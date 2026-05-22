from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Optional, Union

import numpy as np

from drift.io.finbound_primitives import FinboundPrimitive
from drift.io.mpiemses_boundary_config import AXES as _AXES
from drift.io.mpiemses_boundary_config import HOLE_BOUNDARY_TYPES as _HOLE_BOUNDARY_TYPES
from drift.io.mpiemses_boundary_config import MpiemsesBoundaryImport
from drift.io.mpiemses_boundary_config import SUPPORTED_MPIEMSES_BOUNDARY_MESH_TYPES
from drift.io.mpiemses_boundary_config import boundary_entries as _boundary_entries
from drift.io.mpiemses_boundary_config import boundary_modes as _boundary_modes
from drift.io.mpiemses_boundary_config import is_axis_boundary_type as _is_axis_boundary_type
from drift.io.mpiemses_boundary_config import load_boundary_config as _load_boundary_config
from drift.io.mpiemses_boundary_config import normalize_boundary_type as _normalize_boundary_type
from drift.io.mpiemses_boundary_config import object_entries as _object_entries
from drift.io.mpiemses_boundary_config import object_type_name as _object_type_name
from drift.surface.geometry import SurfaceMesh
from drift.surface.mesh_primitives import annular_disk_mesh as _annular_disk_mesh
from drift.surface.mesh_primitives import axis_point as _axis_point
from drift.surface.mesh_primitives import axis_rectangle_mesh as _axis_rectangle_mesh
from drift.surface.mesh_primitives import axisymmetric_z_mesh as _axisymmetric_z_mesh
from drift.surface.mesh_primitives import box_face_specs as _box_face_specs
from drift.surface.mesh_primitives import box_mesh as _box_mesh
from drift.surface.mesh_primitives import cap_with_rectangle_hole_mesh as _cap_with_rectangle_hole_mesh
from drift.surface.mesh_primitives import combine_meshes as _combine_meshes
from drift.surface.mesh_primitives import cylinder_mesh as _cylinder_mesh
from drift.surface.mesh_primitives import disk_mesh as _disk_mesh
from drift.surface.mesh_primitives import mesh_resolution as _mesh_resolution
from drift.surface.mesh_primitives import plane_with_circle_mesh as _plane_with_circle_mesh
from drift.surface.mesh_primitives import quad_corners as _quad_corners
from drift.surface.mesh_primitives import quad_mesh as _quad_mesh
from drift.surface.mesh_primitives import rectangle_mesh as _rectangle_mesh
from drift.surface.mesh_primitives import rectangle_or_box_mesh as _rectangle_or_box
from drift.surface.mesh_primitives import rectangle_plane as _rectangle_plane
from drift.surface.mesh_primitives import sphere_mesh as _sphere_mesh


@dataclass(frozen=True)
class _SphereParams:
    center: object
    radius: float


@dataclass(frozen=True)
class _CylinderParams:
    origin: object
    radius: float
    height: float
    axis: str
    open_side: bool = False


@dataclass(frozen=True)
class _DiskParams:
    origin: object
    height: float
    radius: float
    inner_radius: float
    axis: str


@dataclass(frozen=True)
class _CircleParams:
    center: object
    radius: float
    axis: str


@dataclass(frozen=True)
class _PlaneCircleHoleParams:
    lower: np.ndarray
    upper: np.ndarray
    radius: float
    height: float


@dataclass(frozen=True)
class _ZHoleParams:
    lower: np.ndarray
    center: np.ndarray
    upper: np.ndarray
    radius: float
    height: float


def import_plasma_toml_boundaries(
    path: Union[str, Path],
    *,
    domain_shape: Optional[tuple[int, int, int]] = None,
    mesh_target_length: float | None = None,
) -> MpiemsesBoundaryImport:
    plasma = _load_boundary_config(path, domain_shape=domain_shape)
    data = plasma.data
    ptcond = plasma.ptcond
    domain = plasma.domain
    boundary_modes = _boundary_modes(data)
    resolution = _mesh_resolution(mesh_target_length)

    entries = _boundary_entries(ptcond)
    meshes: list[SurfaceMesh] = []
    unsupported: list[str] = []
    boundary_types: list[str] = []
    for index, entry in enumerate(entries):
        btype = _normalize_boundary_type(entry.get("type", "none"))
        if not btype or btype == "none":
            continue
        boundary_types.append(btype)
        mesh = _mesh_for_boundary(btype, entry, domain, resolution)
        if mesh is None:
            unsupported.append(btype)
            continue
        meshes.append(mesh)

    if not entries:
        for index, entry in enumerate(_object_entries(ptcond)):
            otype = _object_type_name(entry)
            boundary_types.append(otype)
            mesh = _mesh_for_object(entry, resolution)
            if mesh is None:
                unsupported.append(otype)
                continue
            meshes.append(mesh)

    return MpiemsesBoundaryImport(
        surface=_combine_meshes(meshes),
        boundary_types=tuple(boundary_types),
        field_boundary_mode=boundary_modes[0],
        particle_boundary_mode=boundary_modes[1],
        potential_boundary_mode=boundary_modes[2],
        periodic_axes=tuple(bool(v) for v in boundary_modes[3]),
        unsupported=tuple(unsupported),
    )


def import_plasma_toml_finbound_primitives(
    path: Union[str, Path],
    *,
    domain_shape: Optional[tuple[int, int, int]] = None,
) -> tuple[FinboundPrimitive, ...]:
    plasma = _load_boundary_config(path, domain_shape=domain_shape)
    ptcond = plasma.ptcond
    domain = plasma.domain

    entries = _boundary_entries(ptcond)
    primitives: list[FinboundPrimitive] = []
    for index, entry in enumerate(entries):
        btype = _normalize_boundary_type(entry.get("type", "none"))
        if not btype or btype == "none":
            continue
        primitives.extend(_finbound_primitives_for_boundary(btype, entry, index, domain))

    if not entries:
        for entry in _object_entries(ptcond):
            primitives.extend(_finbound_primitives_for_object(entry))

    return tuple(primitives)


def _mesh_for_object(entry: dict, resolution: float | None) -> Optional[SurfaceMesh]:
    try:
        geotype = int(entry.get("geotype", -1))
    except (TypeError, ValueError):
        return None
    if geotype in {0, 1}:
        shape = [
            entry.get("xlpc"),
            entry.get("xupc"),
            entry.get("ylpc"),
            entry.get("yupc"),
            entry.get("zlpc"),
            entry.get("zupc"),
        ]
        if any(value is None for value in shape):
            return None
        return _rectangle_or_box(shape, resolution)
    if geotype == 2:
        align = int(entry.get("bdyalign", 3))
        radius = entry.get("bdyradius")
        edge = entry.get("bdyedge")
        coord = entry.get("bdycoord")
        if radius is None or edge is None or coord is None:
            return None
        params = _object_cylinder_params(align, float(radius), edge, coord)
        if params is None:
            return None
        return _cylinder_mesh(params.origin, params.radius, params.height, params.axis, target_length=resolution)
    if geotype == 3:
        center = entry.get("bdycoord")
        radius = entry.get("bdyradius")
        if center is None or radius is None:
            return None
        return _sphere_mesh(center, float(radius), target_length=resolution)
    return None


def _mesh_for_boundary(
    btype: str,
    entry: dict,
    domain: tuple[float, float, float],
    resolution: float | None,
) -> Optional[SurfaceMesh]:
    if btype == "flat-surface":
        z = float(_entry_value(entry, "zssurf", 0.0))
        return _rectangle_plane([0.0, domain[0], 0.0, domain[1], z, z], target_length=resolution)
    if btype in _HOLE_BOUNDARY_TYPES:
        return _hole_surface_mesh(btype, entry, domain, resolution)
    if btype == "plane-with-circle-hole":
        return _plane_with_circle_hole_surface_mesh(entry, domain, resolution)
    if btype == "rectangle":
        shape = _entry_value(entry, "rectangle_shape", None)
        if shape is None:
            return None
        return _rectangle_mesh(shape, resolution)
    if btype == "rectangle-corners":
        corners = _entry_value(entry, "rectangle_corners", None)
        if corners is None:
            return None
        return _quad_mesh(corners, target_length=resolution)
    if btype == "cuboid":
        shape = _entry_value(entry, "cuboid_shape", None)
        if shape is None:
            return None
        return _box_mesh(shape, target_length=resolution)
    if btype == "sphere":
        params = _boundary_sphere_params(entry)
        if params is None:
            return None
        return _sphere_mesh(params.center, params.radius, target_length=resolution)
    if _is_axis_boundary_type(btype, "cylinder") or _is_axis_boundary_type(btype, "open-cylinder"):
        params = _boundary_cylinder_params(btype, entry)
        if params is None:
            return None
        return _cylinder_mesh(
            params.origin,
            params.radius,
            params.height,
            params.axis,
            open_side=params.open_side,
            target_length=resolution,
        )
    if _is_axis_boundary_type(btype, "disk"):
        params = _boundary_disk_params(btype, entry)
        if params is None:
            return None
        return _annular_disk_mesh(
            params.origin,
            params.height,
            params.radius,
            params.inner_radius,
            params.axis,
            target_length=resolution,
        )
    if _is_axis_boundary_type(btype, "circle"):
        params = _boundary_circle_params(btype, entry)
        if params is None:
            return None
        return _disk_mesh(params.center, params.radius, params.axis, target_length=resolution)
    if _is_axis_boundary_type(btype, "plane-with-circle"):
        params = _boundary_plane_circle_params(btype, entry)
        if params is None:
            return None
        return _plane_with_circle_mesh(params.center, params.radius, params.axis, domain, target_length=resolution)
    return None


def _finbound_primitives_for_object(entry: dict) -> list[FinboundPrimitive]:
    try:
        geotype = int(entry.get("geotype", -1))
    except (TypeError, ValueError):
        return []
    tag = int(entry.get("tag", entry.get("object_id", 0)))
    if geotype in {0, 1}:
        shape = [
            entry.get("xlpc"),
            entry.get("xupc"),
            entry.get("ylpc"),
            entry.get("yupc"),
            entry.get("zlpc"),
            entry.get("zupc"),
        ]
        if any(value is None for value in shape):
            return []
        return _rectangle_or_box_primitives(shape, tag)
    if geotype == 2:
        align = int(entry.get("bdyalign", 3))
        radius = entry.get("bdyradius")
        edge = entry.get("bdyedge")
        coord = entry.get("bdycoord")
        if radius is None or edge is None or coord is None:
            return []
        params = _object_cylinder_params(align, float(radius), edge, coord)
        if params is None:
            return []
        return _cylinder_primitives(
            params.origin,
            params.radius,
            params.height,
            params.axis,
            tag,
            open_side=params.open_side,
        )
    if geotype == 3:
        center = entry.get("bdycoord")
        radius = entry.get("bdyradius")
        if center is None or radius is None:
            return []
        return [_primitive("sphere", tag, [*_vector3(center), float(radius)])]
    return []


def _finbound_primitives_for_boundary(
    btype: str,
    entry: dict,
    index: int,
    domain: tuple[float, float, float],
) -> list[FinboundPrimitive]:
    tag = int(entry.get("tag", entry.get("material_tag", index)))
    if btype == "flat-surface":
        z = float(_entry_value(entry, "zssurf", 0.0))
        return [_axis_rectangle_primitive("z", [0.0, 0.0, z], domain[0], domain[1], tag)]
    if btype in _HOLE_BOUNDARY_TYPES:
        return _hole_primitives(btype, entry, domain, tag)
    if btype == "plane-with-circle-hole":
        return _plane_with_circle_hole_primitives(entry, domain, tag)
    if btype == "rectangle":
        shape = _entry_value(entry, "rectangle_shape", None)
        return [] if shape is None else _rectangle_primitives(shape, tag)
    if btype == "rectangle-corners":
        corners = _entry_value(entry, "rectangle_corners", None)
        return [] if corners is None else _quad_primitives(corners, tag)
    if btype == "cuboid":
        shape = _entry_value(entry, "cuboid_shape", None)
        return [] if shape is None else _box_primitives(shape, tag)
    if btype == "sphere":
        params = _boundary_sphere_params(entry)
        if params is None:
            return []
        return [_primitive("sphere", tag, [*_vector3(params.center), params.radius])]
    if _is_axis_boundary_type(btype, "cylinder") or _is_axis_boundary_type(btype, "open-cylinder"):
        params = _boundary_cylinder_params(btype, entry)
        if params is None:
            return []
        return _cylinder_primitives(
            params.origin,
            params.radius,
            params.height,
            params.axis,
            tag,
            open_side=params.open_side,
        )
    if _is_axis_boundary_type(btype, "disk"):
        params = _boundary_disk_params(btype, entry)
        if params is None:
            return []
        return _annular_disk_primitives(
            params.origin,
            params.height,
            params.radius,
            params.inner_radius,
            params.axis,
            tag,
        )
    if _is_axis_boundary_type(btype, "circle"):
        params = _boundary_circle_params(btype, entry)
        if params is None:
            return []
        return [_primitive(f"circle_{params.axis}", tag, [*_vector3(params.center), params.radius])]
    if _is_axis_boundary_type(btype, "plane-with-circle"):
        params = _boundary_plane_circle_params(btype, entry)
        if params is None:
            return []
        return [_primitive(f"plane_circle_hole_{params.axis}", tag, [*_vector3(params.center), params.radius])]
    return []


def _object_cylinder_params(
    align: int,
    radius: float,
    edge: object,
    coord: object,
) -> Optional[_CylinderParams]:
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
    return _CylinderParams(origin, radius, height, axis)


def _boundary_sphere_params(entry: dict) -> Optional[_SphereParams]:
    center = _entry_value(entry, "sphere_origin", None)
    radius = _entry_value(entry, "sphere_radius", None)
    if center is None or radius is None:
        return None
    return _SphereParams(center, float(radius))


def _boundary_cylinder_params(
    btype: str,
    entry: dict,
) -> Optional[_CylinderParams]:
    origin = _entry_value(entry, "cylinder_origin", None)
    radius = _entry_value(entry, "cylinder_radius", None)
    height = _entry_value(entry, "cylinder_height", None)
    if origin is None or radius is None or height is None:
        return None
    return _CylinderParams(origin, float(radius), float(height), _axis_suffix(btype), btype.startswith("open-"))


def _boundary_disk_params(
    btype: str,
    entry: dict,
) -> Optional[_DiskParams]:
    origin = _entry_value(entry, "disk_origin", None)
    height = _entry_value(entry, "disk_height", None)
    radius = _entry_value(entry, "disk_radius", None)
    inner_radius = _entry_value(entry, "disk_inner_radius", 0.0)
    if origin is None or height is None or radius is None or inner_radius is None:
        return None
    return _DiskParams(origin, float(height), float(radius), float(inner_radius), _axis_suffix(btype))


def _boundary_circle_params(
    btype: str,
    entry: dict,
) -> Optional[_CircleParams]:
    center = _entry_value(entry, "circle_origin", None)
    radius = _entry_value(entry, "circle_radius", None)
    if center is None or radius is None:
        return None
    return _CircleParams(center, float(radius), _axis_suffix(btype))


def _boundary_plane_circle_params(
    btype: str,
    entry: dict,
) -> Optional[_CircleParams]:
    center = _entry_value(entry, "plane_with_circle_origin", None)
    radius = _entry_value(entry, "plane_with_circle_radius", None)
    if center is None or radius is None:
        return None
    return _CircleParams(center, float(radius), _axis_suffix(btype))


def _entry_value(entry: dict, key: str, default: object = None) -> object:
    return entry.get(key, default)


def _primitive(kind: str, tag: int, params: Iterable[float]) -> FinboundPrimitive:
    return FinboundPrimitive(kind=kind, tag=int(tag), params=tuple(float(value) for value in params))


def _vector3(value: object) -> list[float]:
    values = [float(item) for item in value]  # type: ignore[arg-type]
    if len(values) < 3:
        raise ValueError("finbound primitive origin must have three coordinates")
    return values[:3]


def _axis_suffix(name: str) -> str:
    axis = name[-1]
    if axis not in _AXES:
        raise ValueError(f"unsupported finbound axis suffix in {name!r}")
    return axis


def _rectangle_primitives(shape: object, tag: int) -> list[FinboundPrimitive]:
    values = [float(v) for v in shape]
    widths = [values[1] - values[0], values[3] - values[2], values[5] - values[4]]
    if any(width < 0.0 for width in widths):
        raise ValueError("rectangle_shape upper bounds must be greater than or equal to lower bounds")
    if sum(abs(width) <= 1.0e-12 for width in widths) != 1:
        raise ValueError("rectangle_shape must have exactly one zero-thickness axis")
    return _rectangle_shape_primitive(values, tag)


def _rectangle_or_box_primitives(shape: object, tag: int) -> list[FinboundPrimitive]:
    values = [float(v) for v in shape]
    if _is_degenerate(values):
        return _rectangle_shape_primitive(values, tag)
    return _box_primitives(values, tag)


def _rectangle_shape_primitive(shape: object, tag: int) -> list[FinboundPrimitive]:
    xmin, xmax, ymin, ymax, zmin, zmax = [float(v) for v in shape]
    if abs(zmax - zmin) <= 1.0e-12:
        return [_axis_rectangle_primitive("z", [xmin, ymin, zmin], xmax - xmin, ymax - ymin, tag)]
    if abs(xmax - xmin) <= 1.0e-12:
        return [_axis_rectangle_primitive("x", [xmin, ymin, zmin], ymax - ymin, zmax - zmin, tag)]
    return [_axis_rectangle_primitive("y", [xmin, ymin, zmin], zmax - zmin, xmax - xmin, tag)]


def _axis_rectangle_primitive(axis: str, origin: object, w1: float, w2: float, tag: int) -> FinboundPrimitive:
    if w1 <= 0.0 or w2 <= 0.0:
        raise ValueError("rectangle widths must be positive")
    return _primitive(f"rectangle_{axis}", tag, [*_vector3(origin), float(w1), float(w2)])


def _cylinder_primitives(
    origin: object,
    radius: float,
    height: float,
    axis: str,
    tag: int,
    *,
    open_side: bool,
) -> list[FinboundPrimitive]:
    origin_array = np.asarray(origin, dtype=np.float64)
    if radius <= 0.0:
        raise ValueError("cylinder_radius must be positive")
    if height <= 0.0:
        raise ValueError("cylinder_height must be positive")
    primitives = [_primitive(f"cylinder_{axis}", tag, [*_vector3(origin_array), radius, height])]
    if not open_side:
        upper = np.asarray(_axis_point(origin_array, 0.0, 0.0, height, axis), dtype=np.float64)
        primitives.append(_primitive(f"circle_{axis}", tag, [*_vector3(origin_array), radius]))
        primitives.append(_primitive(f"circle_{axis}", tag, [*_vector3(upper), radius]))
    return primitives


def _box_primitives(shape: object, tag: int) -> list[FinboundPrimitive]:
    return [
        _axis_rectangle_primitive(axis, origin, width_a, width_b, tag)
        for axis, origin, width_a, width_b in _box_face_specs(shape)
    ]


def _quad_primitives(corners: object, tag: int) -> list[FinboundPrimitive]:
    array = _quad_corners(corners)
    return [
        _primitive("triangle", tag, array[[0, 1, 2], :].reshape(-1).tolist()),
        _primitive("triangle", tag, array[[0, 2, 3], :].reshape(-1).tolist()),
    ]


def _hole_extent(
    entry: dict,
) -> Optional[tuple[float, float, float, float, float, float]]:
    values = [
        _hole_slot(entry, "xlrechole", 0, None),
        _hole_slot(entry, "xurechole", 0, None),
        _hole_slot(entry, "ylrechole", 0, None),
        _hole_slot(entry, "yurechole", 0, None),
        _hole_slot(entry, "zlrechole", 1, None),
        entry.get("zssurf"),
    ]
    if any(value is None for value in values):
        return None
    xl, xu, yl, yu, zl, zu = [float(value) for value in values]
    if xu <= xl or yu <= yl or zu <= zl:
        raise ValueError("hole extent must have positive x/y/z widths")
    return xl, xu, yl, yu, zl, zu


def _hole_slot(entry: dict, key: str, slot: int, default: object) -> object:
    if key in entry:
        return _slot_value(entry[key], slot, default)
    return default


def _slot_value(value: object, slot: int, default: object) -> object:
    if isinstance(value, list):
        if slot < len(value):
            return value[slot]
        return default
    return value


def _hole_surface_mesh(
    btype: str,
    entry: dict,
    domain: tuple[float, float, float],
    resolution: float | None,
) -> Optional[SurfaceMesh]:
    extent = _hole_extent(entry)
    if extent is None:
        return None
    xl, xu, yl, yu, zl, zu = extent
    if btype == "rectangle-hole":
        return _rectangle_hole_mesh(xl, xu, yl, yu, zl, zu, domain, resolution)
    if btype == "dent-rectangle-hole":
        rcurv = float(entry.get("rcurv", 1.0))
        return _dent_rectangle_hole_mesh(xl, xu, yl, yu, zl, zu, rcurv, domain, resolution)
    if btype == "cylinder-hole":
        return _cylinder_hole_mesh(xl, xu, yl, yu, zl, zu, domain, resolution)
    if btype == "hyperboloid-hole":
        rcurv = float(entry.get("rcurv", 1.0))
        return _hyperboloid_hole_mesh(xl, xu, yl, yu, zl, zu, rcurv, domain, resolution)
    if btype == "ellipsoid-hole":
        rcurv = float(entry.get("rcurv", 1.0))
        return _ellipsoid_hole_mesh(xl, xu, yl, yu, zl, zu, rcurv, domain, resolution)
    return None


def _hole_primitives(
    btype: str,
    entry: dict,
    domain: tuple[float, float, float],
    tag: int,
) -> list[FinboundPrimitive]:
    extent = _hole_extent(entry)
    if extent is None:
        return []
    xl, xu, yl, yu, zl, zu = extent
    if btype == "rectangle-hole":
        return _rectangle_hole_primitives(xl, xu, yl, yu, zl, zu, domain, tag)
    if btype == "dent-rectangle-hole":
        rcurv = float(entry.get("rcurv", 1.0))
        return _dent_rectangle_hole_primitives(xl, xu, yl, yu, zl, zu, rcurv, domain, tag)
    if btype == "cylinder-hole":
        return _cylinder_hole_primitives(xl, xu, yl, yu, zl, zu, tag)
    if btype == "hyperboloid-hole":
        rcurv = float(entry.get("rcurv", 1.0))
        return _hyperboloid_hole_primitives(xl, xu, yl, yu, zl, zu, rcurv, tag)
    if btype == "ellipsoid-hole":
        rcurv = float(entry.get("rcurv", 1.0))
        return _ellipsoid_hole_primitives(xl, xu, yl, yu, zl, zu, rcurv, tag)
    return []


def _rectangle_hole_primitives(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    domain: tuple[float, float, float],
    tag: int,
) -> list[FinboundPrimitive]:
    wx, wy, wz = xu - xl, yu - yl, zu - zl
    return [
        _axis_rectangle_primitive("z", [xl, yl, zl], wx, wy, tag),
        _axis_rectangle_primitive("x", [xl, yl, zl], wy, wz, tag),
        _axis_rectangle_primitive("y", [xl, yl, zl], wz, wx, tag),
        _axis_rectangle_primitive("x", [xu, yl, zl], wy, wz, tag),
        _axis_rectangle_primitive("y", [xl, yu, zl], wz, wx, tag),
        *_cap_with_rectangle_hole_primitives(xl, xu, yl, yu, zu, domain, tag),
    ]


def _cap_with_rectangle_hole_primitives(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    z: float,
    domain: tuple[float, float, float],
    tag: int,
) -> list[FinboundPrimitive]:
    shapes = [
        [0.0, domain[0], 0.0, yl, z, z],
        [0.0, xl, yl, yu, z, z],
        [xu, domain[0], yl, yu, z, z],
        [0.0, domain[0], yu, domain[1], z, z],
    ]
    primitives: list[FinboundPrimitive] = []
    for shape in shapes:
        try:
            primitives.extend(_rectangle_shape_primitive(shape, tag))
        except ValueError:
            continue
    return primitives


def _dent_rectangle_hole_primitives(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    rcurv: float,
    domain: tuple[float, float, float],
    tag: int,
) -> list[FinboundPrimitive]:
    if rcurv <= 0.0:
        raise ValueError("rcurv must be positive for dent-rectangle-hole")
    wx, wy, quads = _dent_rectangle_hole_quads(xl, xu, yl, yu, zl, zu, rcurv)
    primitives = [_axis_rectangle_primitive("z", [xl, yl, zl], wx, wy, tag)]
    for quad in quads:
        primitives.extend(_quad_primitives(quad, tag))
    primitives.extend(_cap_with_rectangle_hole_primitives(xl, xu, yl, yu, zu, domain, tag))
    return primitives


def _cylinder_hole_primitives(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    tag: int,
) -> list[FinboundPrimitive]:
    params = _z_hole_params(xl, xu, yl, yu, zl, zu)
    return [
        _primitive("plane_circle_hole_z", tag, [*params.upper.tolist(), params.radius]),
        _primitive("cylinder_z", tag, [*params.lower.tolist(), params.radius, params.height]),
        _primitive("circle_z", tag, [*params.lower.tolist(), params.radius]),
    ]


def _hyperboloid_hole_primitives(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    rcurv: float,
    tag: int,
) -> list[FinboundPrimitive]:
    if rcurv <= 0.0:
        raise ValueError("rcurv must be positive for hyperboloid-hole")
    params = _z_hole_params(xl, xu, yl, yu, zl, zu)
    min_radius = rcurv * params.radius
    return [
        _primitive("plane_circle_hole_z", tag, [*params.upper.tolist(), params.radius]),
        _primitive("hyperboloid_z", tag, [*params.center.tolist(), params.radius, min_radius, params.height]),
        _primitive("circle_z", tag, [*params.lower.tolist(), params.radius]),
    ]


def _ellipsoid_hole_primitives(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    rcurv: float,
    tag: int,
) -> list[FinboundPrimitive]:
    if rcurv <= 0.0:
        raise ValueError("rcurv must be positive for ellipsoid-hole")
    params = _z_hole_params(xl, xu, yl, yu, zl, zu)
    max_radius = rcurv * params.radius
    return [
        _primitive("plane_circle_hole_z", tag, [*params.upper.tolist(), params.radius]),
        _primitive("ellipsoid_z", tag, [*params.center.tolist(), params.radius, max_radius, params.height]),
        _primitive("circle_z", tag, [*params.lower.tolist(), params.radius]),
    ]


def _rectangle_hole_mesh(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    domain: tuple[float, float, float],
    target_length: float | None,
) -> SurfaceMesh:
    wx, wy, wz = xu - xl, yu - yl, zu - zl
    return _combine_meshes(
        [
            _axis_rectangle_mesh("z", [xl, yl, zl], wx, wy, target_length),
            _axis_rectangle_mesh("x", [xl, yl, zl], wy, wz, target_length),
            _axis_rectangle_mesh("y", [xl, yl, zl], wz, wx, target_length),
            _axis_rectangle_mesh("x", [xu, yl, zl], wy, wz, target_length),
            _axis_rectangle_mesh("y", [xl, yu, zl], wz, wx, target_length),
            _cap_with_rectangle_hole_mesh(xl, xu, yl, yu, zu, domain, target_length),
        ]
    )


def _dent_rectangle_hole_mesh(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    rcurv: float,
    domain: tuple[float, float, float],
    target_length: float | None,
) -> SurfaceMesh:
    if rcurv <= 0.0:
        raise ValueError("rcurv must be positive for dent-rectangle-hole")
    wx, wy, quads = _dent_rectangle_hole_quads(xl, xu, yl, yu, zl, zu, rcurv)
    return _combine_meshes(
        [
            _axis_rectangle_mesh("z", [xl, yl, zl], wx, wy, target_length),
            *[_quad_mesh(quad, target_length=target_length) for quad in quads],
            _cap_with_rectangle_hole_mesh(xl, xu, yl, yu, zu, domain, target_length),
        ]
    )


def _dent_rectangle_hole_quads(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    rcurv: float,
) -> tuple[float, float, list[list[list[float]]]]:
    wx, wy, wz = xu - xl, yu - yl, zu - zl
    xmidl = 0.5 * (xl + xu) - 0.5 * wx * rcurv
    xmidu = xmidl + wx * rcurv
    ymidl = 0.5 * (yl + yu) - 0.5 * wy * rcurv
    ymidu = ymidl + wy * rcurv
    zmid = zl + 0.5 * wz
    return wx, wy, [
        [[xl, yu, zu], [xmidl, ymidu, zmid], [xmidl, ymidl, zmid], [xl, yl, zu]],
        [[xl, yl, zu], [xmidl, ymidl, zmid], [xmidu, ymidl, zmid], [xu, yl, zu]],
        [[xu, yl, zu], [xmidu, ymidl, zmid], [xmidu, ymidu, zmid], [xu, yu, zu]],
        [[xu, yu, zu], [xmidu, ymidu, zmid], [xmidl, ymidu, zmid], [xl, yu, zu]],
        [[xl, yu, zl], [xmidl, ymidu, zmid], [xmidl, ymidl, zmid], [xl, yl, zl]],
        [[xl, yl, zl], [xmidl, ymidl, zmid], [xmidu, ymidl, zmid], [xu, yl, zl]],
        [[xu, yl, zl], [xmidu, ymidl, zmid], [xmidu, ymidu, zmid], [xu, yu, zl]],
        [[xu, yu, zl], [xmidu, ymidu, zmid], [xmidl, ymidu, zmid], [xl, yu, zl]],
    ]


def _cylinder_hole_mesh(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    domain: tuple[float, float, float],
    target_length: float | None,
) -> SurfaceMesh:
    params = _z_hole_params(xl, xu, yl, yu, zl, zu)
    return _combine_meshes(
        [
            _plane_with_circle_mesh(params.upper, params.radius, "z", domain, target_length=target_length),
            _cylinder_mesh(
                params.lower,
                params.radius,
                params.height,
                "z",
                open_side=True,
                target_length=target_length,
            ),
            _disk_mesh(params.lower, params.radius, "z", target_length=target_length),
        ]
    )


def _hyperboloid_hole_mesh(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    rcurv: float,
    domain: tuple[float, float, float],
    target_length: float | None,
) -> SurfaceMesh:
    if rcurv <= 0.0:
        raise ValueError("rcurv must be positive for hyperboloid-hole")
    params = _z_hole_params(xl, xu, yl, yu, zl, zu)
    min_radius = rcurv * params.radius

    def radius_at(fraction: float) -> float:
        u = 2.0 * fraction - 1.0
        return float(
            np.sqrt(min_radius * min_radius + (params.radius * params.radius - min_radius * min_radius) * u * u)
        )

    return _combine_meshes(
        [
            _plane_with_circle_mesh(params.upper, params.radius, "z", domain, target_length=target_length),
            _axisymmetric_z_mesh(params.lower, params.height, radius_at, target_length=target_length),
            _disk_mesh(params.lower, params.radius, "z", target_length=target_length),
        ]
    )


def _ellipsoid_hole_mesh(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
    rcurv: float,
    domain: tuple[float, float, float],
    target_length: float | None,
) -> SurfaceMesh:
    if rcurv <= 0.0:
        raise ValueError("rcurv must be positive for ellipsoid-hole")
    params = _z_hole_params(xl, xu, yl, yu, zl, zu)
    max_radius = rcurv * params.radius

    def radius_at(fraction: float) -> float:
        u = 2.0 * fraction - 1.0
        return float(params.radius + (max_radius - params.radius) * np.sqrt(max(0.0, 1.0 - u * u)))

    return _combine_meshes(
        [
            _plane_with_circle_mesh(params.upper, params.radius, "z", domain, target_length=target_length),
            _axisymmetric_z_mesh(params.lower, params.height, radius_at, target_length=target_length),
            _disk_mesh(params.lower, params.radius, "z", target_length=target_length),
        ]
    )


def _z_hole_params(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
) -> _ZHoleParams:
    x_center = 0.5 * (xl + xu)
    y_center = 0.5 * (yl + yu)
    lower = np.array([x_center, y_center, zl], dtype=np.float64)
    center = np.array([x_center, y_center, 0.5 * (zl + zu)], dtype=np.float64)
    upper = np.array([x_center, y_center, zu], dtype=np.float64)
    return _ZHoleParams(
        lower=lower,
        center=center,
        upper=upper,
        radius=0.5 * (xu - xl),
        height=zu - zl,
    )


def _annular_disk_primitives(
    origin: object,
    height: float,
    outer_radius: float,
    inner_radius: float,
    axis: str,
    tag: int,
) -> list[FinboundPrimitive]:
    origin_array = np.asarray(origin, dtype=np.float64)
    if height <= 0.0:
        raise ValueError("disk_height must be positive")
    if outer_radius <= 0.0:
        raise ValueError("disk_radius must be positive")
    if inner_radius < 0.0 or inner_radius >= outer_radius:
        raise ValueError("disk_inner_radius must be non-negative and smaller than disk_radius")
    upper = np.asarray(_axis_point(origin_array, 0.0, 0.0, height, axis), dtype=np.float64)
    primitives = [
        _primitive(f"cylinder_{axis}", tag, [*_vector3(origin_array), outer_radius, height]),
        _primitive(f"donut_{axis}", tag, [*_vector3(origin_array), outer_radius, inner_radius]),
        _primitive(f"donut_{axis}", tag, [*_vector3(upper), outer_radius, inner_radius]),
    ]
    if inner_radius > 1.0e-12:
        primitives.append(_primitive(f"cylinder_{axis}", tag, [*_vector3(origin_array), inner_radius, height]))
    return primitives


def _plane_with_circle_hole_primitives(
    entry: dict,
    domain: tuple[float, float, float],
    tag: int,
) -> list[FinboundPrimitive]:
    params = _plane_with_circle_hole_params(entry, domain)
    if params is None:
        return []
    return [
        _primitive("plane_circle_hole_z", tag, [*params.upper.tolist(), params.radius]),
        _primitive("cylinder_z", tag, [*params.lower.tolist(), params.radius, params.height]),
        _primitive("plane_circle_hole_z", tag, [*params.lower.tolist(), params.radius]),
    ]


def _plane_with_circle_hole_surface_mesh(
    entry: dict,
    domain: tuple[float, float, float],
    target_length: float | None,
) -> Optional[SurfaceMesh]:
    params = _plane_with_circle_hole_params(entry, domain)
    if params is None:
        return None
    return _combine_meshes(
        [
            _plane_with_circle_mesh(params.upper, params.radius, "z", domain, target_length=target_length),
            _cylinder_mesh(
                params.lower,
                params.radius,
                params.height,
                "z",
                open_side=True,
                target_length=target_length,
            ),
            _plane_with_circle_mesh(params.lower, params.radius, "z", domain, target_length=target_length),
        ]
    )


def _plane_with_circle_hole_params(
    entry: dict,
    domain: tuple[float, float, float],
) -> Optional[_PlaneCircleHoleParams]:
    zlower = _entry_value(entry, "plane_with_circle_hole_zlower", None)
    height = _entry_value(entry, "plane_with_circle_hole_height", None)
    radius = _entry_value(entry, "plane_with_circle_hole_radius", None)
    if zlower is None or height is None or radius is None:
        return None
    zlower = float(zlower)
    height = float(height)
    radius = float(radius)
    if height <= 0.0 or radius <= 0.0:
        raise ValueError("plane-with-circle-hole height and radius must be positive")
    lower = np.array([0.5 * domain[0], 0.5 * domain[1], zlower], dtype=np.float64)
    upper = lower.copy()
    upper[2] = zlower + height
    return _PlaneCircleHoleParams(lower=lower, upper=upper, radius=radius, height=height)


__all__ = [
    "MpiemsesBoundaryImport",
    "SUPPORTED_MPIEMSES_BOUNDARY_MESH_TYPES",
    "import_plasma_toml_boundaries",
    "import_plasma_toml_finbound_primitives",
]
