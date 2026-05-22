from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Optional, Union

import numpy as np
from scipy.spatial import cKDTree

from drift.charging.raycast_photoemission import PhotoelectronRaycastModel
from drift.io.emses_units import EmsesUnitSystem
from drift.io.field_snapshot import FieldSnapshot
from drift.io.finbound_primitives import FinboundPrimitive
from drift.io.mpiemses_geometry import (
    import_plasma_toml_boundaries,
    import_plasma_toml_finbound_primitives,
)
from drift.io.mpiemses_grid import (
    discover_mpiemses_output_directory,
    read_accumulated_charge_density,
    read_mpiemses_grid,
    read_optional_grid,
)
from drift.surface.geometry import SurfaceMesh


_DIRECT_ILLUMINATION_FACE_LIMIT = 5000


def load_mpiemses_field_snapshot(
    *,
    output_directory: Union[str, Path],
    plasma_toml: Optional[Union[str, Path]] = None,
    timestep: int = -1,
    charge_components: bool = True,
    surface_mesh_target_length: float | None = 1.0,
    progress: Callable[[str], None] | None = None,
) -> FieldSnapshot:
    output_dir = discover_mpiemses_output_directory(output_directory)
    if plasma_toml is None:
        raise ValueError(
            "plasma_toml is required to convert MPIEMSES3D normalized output to SI units; "
            "run inp2toml first or pass --plasma-toml"
        )
    _progress(progress, f"loading unit conversion from {plasma_toml}")
    units = EmsesUnitSystem.from_toml_file(plasma_toml)
    # DRIFT's particle force uses the total MPIEMSES3D electric field directly.
    _progress(progress, "reading ex grid")
    ex = read_mpiemses_grid(output_dir, "ex", timestep=timestep) * units.electric_field
    _progress(progress, "reading ey grid")
    ey = read_mpiemses_grid(output_dir, "ey", timestep=timestep) * units.electric_field
    _progress(progress, "reading ez grid")
    ez = read_mpiemses_grid(output_dir, "ez", timestep=timestep) * units.electric_field
    _progress(progress, "reading potential grid")
    phi = read_optional_grid(output_dir, ("phisp", "phi"), timestep=timestep)
    if phi is None:
        phi = np.zeros_like(ex)
    else:
        phi = phi * units.potential

    shape = ex.shape
    _progress(progress, f"building SI coordinate axes for grid shape {shape}")
    x = np.arange(shape[0], dtype=np.float64) * units.length
    y = np.arange(shape[1], dtype=np.float64) * units.length
    z = np.arange(shape[2], dtype=np.float64) * units.length

    _progress(progress, "importing surface boundary metadata")
    imported = import_plasma_toml_boundaries(
        plasma_toml,
        domain_shape=shape,
        mesh_target_length=surface_mesh_target_length,
    )
    surface = _scale_surface(imported.surface, units)
    _progress(progress, f"imported surface mesh with {surface.nfaces} faces")
    _progress(progress, "importing finbound primitives")
    finbound_primitives = tuple(
        _scale_finbound_primitive(primitive, units)
        for primitive in import_plasma_toml_finbound_primitives(plasma_toml, domain_shape=shape)
    )
    field_boundary_mode = imported.field_boundary_mode
    particle_boundary_mode = imported.particle_boundary_mode
    potential_boundary_mode = imported.potential_boundary_mode
    periodic_axes = np.asarray(imported.periodic_axes, dtype=np.int8)
    try:
        raycast = PhotoelectronRaycastModel.from_plasma_toml(plasma_toml)
    except Exception:
        raycast = None
    if raycast is not None and surface.nfaces:
        if surface.nfaces > _DIRECT_ILLUMINATION_FACE_LIMIT:
            _progress(
                progress,
                f"computing illumination for {surface.nfaces} surface faces with coarse shadow mesh",
            )
            shadow_imported = import_plasma_toml_boundaries(
                plasma_toml,
                domain_shape=shape,
                mesh_target_length=None,
            )
            shadow_surface = _scale_surface(shadow_imported.surface, units)
            flags, angles = _surface_illumination_from_shadow_mesh(raycast, surface, shadow_surface)
        else:
            _progress(progress, f"computing illumination for {surface.nfaces} surface faces")
            flags, angles = raycast.surface_illumination(surface)
        surface = SurfaceMesh.from_arrays(
            vertices=surface.vertices,
            faces=surface.faces,
            face_center=surface.face_center,
            face_area=surface.face_area,
            face_normal=surface.face_normal,
            surface_phi=surface.surface_phi,
            surface_charge_density=surface.surface_charge_density,
            illumination_flag=flags,
            solar_incidence_angle=angles,
        )

    space_charge = None
    accumulated = None
    if charge_components:
        _progress(progress, "reading charge density components")
        total_charge = read_optional_grid(output_dir, ("rho", "rho_total"), timestep=timestep)
        accumulated = read_accumulated_charge_density(output_dir, timestep=timestep)
        if total_charge is not None and accumulated is not None and total_charge.shape == accumulated.shape:
            space_charge = (total_charge - accumulated) * units.charge_density
        else:
            space_charge = None if total_charge is None else total_charge * units.charge_density
        if accumulated is not None:
            accumulated = accumulated * units.charge_density

    _progress(progress, "assembling field snapshot")
    dx, dy, dz = _axis_spacings(x, y, z)
    return FieldSnapshot.from_arrays(
        x=x,
        y=y,
        z=z,
        phi=phi,
        electric_x=ex,
        electric_y=ey,
        electric_z=ez,
        surface=surface,
        space_charge_density=space_charge,
        accumulated_charge_density=accumulated,
        electric_x_offset=[0.5 * dx, 0.0, 0.0],
        electric_y_offset=[0.0, 0.5 * dy, 0.0],
        electric_z_offset=[0.0, 0.0, 0.5 * dz],
        field_boundary_mode=field_boundary_mode,
        particle_boundary_mode=particle_boundary_mode,
        potential_boundary_mode=potential_boundary_mode,
        periodic_axes=periodic_axes,
        finbound_primitives=finbound_primitives,
    )


def _progress(callback: Callable[[str], None] | None, message: str) -> None:
    if callback is not None:
        callback(message)


def _axis_spacings(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> tuple[float, float, float]:
    return (_axis_spacing(x), _axis_spacing(y), _axis_spacing(z))


def _axis_spacing(axis: np.ndarray) -> float:
    if axis.size <= 1:
        return 0.0
    return float(axis[1] - axis[0])


def _surface_illumination_from_shadow_mesh(
    raycast: PhotoelectronRaycastModel,
    surface: SurfaceMesh,
    shadow_surface: SurfaceMesh,
) -> tuple[np.ndarray, np.ndarray]:
    if shadow_surface.nfaces == 0:
        flags = np.ones(surface.nfaces, dtype=np.int8)
        angles = np.array(
            [
                np.arccos(np.clip(raycast.incidence_cosine(surface.face_normal[face]), -1.0, 1.0))
                for face in range(surface.nfaces)
            ],
            dtype=np.float64,
        )
        return flags, angles

    shadow_flags, _ = raycast.surface_illumination(shadow_surface)
    nearest = _nearest_shadow_faces(surface.face_center, shadow_surface.face_center)
    flags = shadow_flags[nearest].astype(np.int8, copy=True)
    angles = np.full(surface.nfaces, np.pi / 2.0, dtype=np.float64)
    for face in range(surface.nfaces):
        cosine = raycast.incidence_cosine(surface.face_normal[face])
        if cosine <= 0.0:
            flags[face] = 0
            continue
        if flags[face]:
            angles[face] = float(np.arccos(np.clip(cosine, -1.0, 1.0)))
    return flags, angles


def _nearest_shadow_faces(points: np.ndarray, centers: np.ndarray) -> np.ndarray:
    if centers.shape[0] == 0:
        return np.zeros(points.shape[0], dtype=np.int64)
    tree = cKDTree(np.asarray(centers, dtype=np.float64))
    _, nearest = tree.query(np.asarray(points, dtype=np.float64), k=1)
    return np.asarray(nearest, dtype=np.int64)


def _scale_surface(surface: SurfaceMesh, units: EmsesUnitSystem) -> SurfaceMesh:
    if surface.nfaces == 0:
        return surface
    return SurfaceMesh.from_arrays(
        vertices=surface.vertices * units.length,
        faces=surface.faces,
        surface_phi=surface.surface_phi * units.potential,
        surface_charge_density=surface.surface_charge_density * units.charge_density * units.length,
        illumination_flag=surface.illumination_flag,
        solar_incidence_angle=surface.solar_incidence_angle,
    )


def _scale_finbound_primitive(primitive: FinboundPrimitive, units: EmsesUnitSystem) -> FinboundPrimitive:
    return FinboundPrimitive(
        kind=primitive.kind,
        tag=primitive.tag,
        params=tuple(value * units.length for value in primitive.params),
    )


__all__ = [
    "load_mpiemses_field_snapshot",
]
