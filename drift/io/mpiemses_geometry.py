from __future__ import annotations

from pathlib import Path
from typing import Optional, Union

from drift.io.finbound_primitives import FinboundPrimitive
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
from drift.io.mpiemses_finbound_geometry import finbound_primitives_for_boundary as _finbound_primitives_for_boundary
from drift.io.mpiemses_finbound_geometry import finbound_primitives_for_object as _finbound_primitives_for_object
from drift.io.mpiemses_hole_geometry import hole_surface_mesh as _hole_surface_mesh
from drift.io.mpiemses_hole_geometry import plane_with_circle_hole_surface_mesh as _plane_with_circle_hole_surface_mesh
from drift.io.mpiemses_shape_params import boundary_circle_params as _boundary_circle_params
from drift.io.mpiemses_shape_params import boundary_cylinder_params as _boundary_cylinder_params
from drift.io.mpiemses_shape_params import boundary_disk_params as _boundary_disk_params
from drift.io.mpiemses_shape_params import boundary_plane_circle_params as _boundary_plane_circle_params
from drift.io.mpiemses_shape_params import boundary_sphere_params as _boundary_sphere_params
from drift.io.mpiemses_shape_params import entry_value as _entry_value
from drift.io.mpiemses_shape_params import object_cylinder_params as _object_cylinder_params
from drift.surface.geometry import SurfaceMesh
from drift.surface.mesh_primitives import annular_disk_mesh as _annular_disk_mesh
from drift.surface.mesh_primitives import box_mesh as _box_mesh
from drift.surface.mesh_primitives import combine_meshes as _combine_meshes
from drift.surface.mesh_primitives import cylinder_mesh as _cylinder_mesh
from drift.surface.mesh_primitives import disk_mesh as _disk_mesh
from drift.surface.mesh_primitives import mesh_resolution as _mesh_resolution
from drift.surface.mesh_primitives import plane_with_circle_mesh as _plane_with_circle_mesh
from drift.surface.mesh_primitives import quad_mesh as _quad_mesh
from drift.surface.mesh_primitives import rectangle_mesh as _rectangle_mesh
from drift.surface.mesh_primitives import rectangle_or_box_mesh as _rectangle_or_box
from drift.surface.mesh_primitives import rectangle_plane as _rectangle_plane
from drift.surface.mesh_primitives import sphere_mesh as _sphere_mesh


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


__all__ = [
    "MpiemsesBoundaryImport",
    "SUPPORTED_MPIEMSES_BOUNDARY_MESH_TYPES",
    "import_plasma_toml_boundaries",
    "import_plasma_toml_finbound_primitives",
]
