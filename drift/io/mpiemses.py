from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Optional, Union

import numpy as np
from scipy.spatial import cKDTree

from drift.charging.raycast_photoemission import PhotoelectronRaycastModel
from drift.io.emses_units import EmsesUnitSystem
from drift.io.field_snapshot import FieldSnapshot, FinboundPrimitive
from drift.surface.geometry import SurfaceMesh


def _require_h5py():
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required for MPIEMSES3D HDF5 imports") from exc
    return h5py


def _load_toml(path: Union[str, Path]) -> dict:
    try:
        import tomllib
    except ImportError:
        import tomli as tomllib
    with open(path, "rb") as handle:
        return tomllib.load(handle)


@dataclass(frozen=True)
class MpiemsesBoundaryImport:
    surface: SurfaceMesh
    boundary_type: str
    boundary_types: tuple[str, ...]
    field_boundary_mode: Optional[np.ndarray] = None
    particle_boundary_mode: Optional[np.ndarray] = None
    potential_boundary_mode: Optional[np.ndarray] = None
    periodic_axes: tuple[bool, bool, bool] = (False, False, False)
    unsupported: tuple[str, ...] = ()


_AXES = ("x", "y", "z")
_DIRECT_ILLUMINATION_FACE_LIMIT = 5000
_MAX_CIRCULAR_SEGMENTS = 2048
_MAX_LINEAR_SEGMENTS = 2048
_SINGLE_BOUNDARY_TYPES = (
    "flat-surface",
    "rectangle-hole",
    "dent-rectangle-hole",
    "cylinder-hole",
    "hyperboloid-hole",
    "ellipsoid-hole",
    "plane-with-circle-hole",
)
_COMPLEX_BOUNDARY_TYPES = (
    "rectangle",
    "rectangle-corners",
    "cuboid",
    "sphere",
    *tuple(f"circle{axis}" for axis in _AXES),
    *tuple(f"cylinder{axis}" for axis in _AXES),
    *tuple(f"open-cylinder{axis}" for axis in _AXES),
    *tuple(f"disk{axis}" for axis in _AXES),
    *tuple(f"plane-with-circle{axis}" for axis in _AXES),
)
SUPPORTED_MPIEMSES_BOUNDARY_MESH_TYPES = tuple(
    sorted(_SINGLE_BOUNDARY_TYPES + _COMPLEX_BOUNDARY_TYPES)
)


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
    ex = _read_mpiemses_grid(output_dir, "ex", timestep=timestep) * units.electric_field
    _progress(progress, "reading ey grid")
    ey = _read_mpiemses_grid(output_dir, "ey", timestep=timestep) * units.electric_field
    _progress(progress, "reading ez grid")
    ez = _read_mpiemses_grid(output_dir, "ez", timestep=timestep) * units.electric_field
    _progress(progress, "reading potential grid")
    phi = _read_optional_grid(output_dir, ("phisp", "phi"), timestep=timestep)
    if phi is None:
        phi = np.zeros_like(ex)
    else:
        phi = phi * units.potential

    shape = ex.shape
    _progress(progress, f"building SI coordinate axes for grid shape {shape}")
    x = np.arange(shape[0], dtype=np.float64) * units.length
    y = np.arange(shape[1], dtype=np.float64) * units.length
    z = np.arange(shape[2], dtype=np.float64) * units.length

    surface = SurfaceMesh.empty()
    field_boundary_mode = None
    particle_boundary_mode = None
    potential_boundary_mode = None
    periodic_axes = np.zeros(3, dtype=np.int8)
    finbound_primitives: tuple[FinboundPrimitive, ...] = ()
    if plasma_toml is not None:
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
        total_charge = _read_optional_grid(output_dir, ("rho", "rho_total"), timestep=timestep)
        accumulated = _read_accumulated_charge_density(output_dir, timestep=timestep)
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


def _mesh_resolution(target_length: float | None) -> float | None:
    if target_length is None:
        return None
    value = float(target_length)
    if value <= 0.0:
        return None
    return value


def _segment_count(length: float, target_length: float | None, *, minimum: int = 1) -> int:
    if target_length is None:
        return max(1, int(minimum))
    return min(_MAX_LINEAR_SEGMENTS, max(int(minimum), int(np.ceil(float(length) / float(target_length)))))


def _circular_segment_count(radius: float, target_length: float | None, *, minimum: int) -> int:
    if target_length is None:
        return max(3, int(minimum))
    circumference = 2.0 * np.pi * float(radius)
    return min(
        _MAX_CIRCULAR_SEGMENTS,
        max(8, int(minimum), int(np.ceil(circumference / float(target_length)))),
    )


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


def import_plasma_toml_boundaries(
    path: Union[str, Path],
    *,
    domain_shape: Optional[tuple[int, int, int]] = None,
    mesh_target_length: float | None = None,
) -> MpiemsesBoundaryImport:
    data = _load_toml(path)
    ptcond = data.get("ptcond", {})
    if not isinstance(ptcond, dict):
        ptcond = {}

    boundary_modes = _boundary_modes(data)
    tmgrid = data.get("tmgrid", {}) if isinstance(data.get("tmgrid", {}), dict) else {}
    nx = int(tmgrid.get("nx", domain_shape[0] - 1 if domain_shape else 1))
    ny = int(tmgrid.get("ny", domain_shape[1] - 1 if domain_shape else 1))
    nz = int(tmgrid.get("nz", domain_shape[2] - 1 if domain_shape else 1))
    domain = (float(nx), float(ny), float(nz))
    resolution = _mesh_resolution(mesh_target_length)

    entries, boundary_type = _boundary_entries(ptcond)
    meshes: list[SurfaceMesh] = []
    unsupported: list[str] = []
    boundary_types: list[str] = []
    for index, entry in enumerate(entries):
        btype = _normalize_boundary_type(entry.get("type", entry.get("boundary_type", "none")))
        if not btype or btype == "none":
            continue
        boundary_types.append(btype)
        mesh = _mesh_for_boundary(btype, entry, ptcond, index, domain, resolution)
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
        boundary_type=boundary_type,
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
    data = _load_toml(path)
    ptcond = data.get("ptcond", {})
    if not isinstance(ptcond, dict):
        ptcond = {}

    tmgrid = data.get("tmgrid", {}) if isinstance(data.get("tmgrid", {}), dict) else {}
    nx = int(tmgrid.get("nx", domain_shape[0] - 1 if domain_shape else 1))
    ny = int(tmgrid.get("ny", domain_shape[1] - 1 if domain_shape else 1))
    nz = int(tmgrid.get("nz", domain_shape[2] - 1 if domain_shape else 1))
    domain = (float(nx), float(ny), float(nz))

    entries, _ = _boundary_entries(ptcond)
    primitives: list[FinboundPrimitive] = []
    for index, entry in enumerate(entries):
        btype = _normalize_boundary_type(entry.get("type", entry.get("boundary_type", "none")))
        if not btype or btype == "none":
            continue
        primitives.extend(_finbound_primitives_for_boundary(btype, entry, ptcond, index, domain))

    if not entries:
        for entry in _object_entries(ptcond):
            primitives.extend(_finbound_primitives_for_object(entry))

    return tuple(primitives)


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


def _boundary_modes(data: dict) -> tuple[Optional[np.ndarray], Optional[np.ndarray], Optional[np.ndarray], np.ndarray]:
    system = data.get("system", {}) if isinstance(data.get("system", {}), dict) else {}
    field_mode = _mode_vector(system, "field_boundary_mode", "nfbnd")
    particle_mode = _mode_vector(system, "particle_boundary_mode", "npbnd")
    potential_mode = _mode_vector(system, "potential_boundary_mode", "mtd_vbnd")
    if particle_mode is not None and field_mode is not None:
        particle_mode = np.where(particle_mode == -1, field_mode, particle_mode)
    periodic_basis = field_mode
    if periodic_basis is None:
        periodic_basis = potential_mode
    if periodic_basis is None:
        periodic_axes = np.zeros(3, dtype=np.int8)
    else:
        periodic_axes = np.asarray(periodic_basis == 0, dtype=np.int8)
    return field_mode, particle_mode, potential_mode, periodic_axes


def _mode_vector(section: dict, *keys: str) -> Optional[np.ndarray]:
    for key in keys:
        if key in section:
            return _first_three_ints(section[key])
    return None


def _first_three_ints(value: object) -> Optional[np.ndarray]:
    array = np.asarray(value, dtype=np.int64).reshape(-1)
    if array.size < 3:
        return None
    return np.ascontiguousarray(array[:3])


def _read_optional_grid(output_dir: Path, names: Iterable[str], *, timestep: int) -> Optional[np.ndarray]:
    for name in names:
        try:
            return _read_mpiemses_grid(output_dir, name, timestep=timestep)
        except FileNotFoundError:
            continue
    return None


def _read_accumulated_charge_density(output_dir: Path, *, timestep: int) -> Optional[np.ndarray]:
    arrays = []
    for path in sorted(output_dir.glob("rhobkac*00_*.h5")):
        name = path.name.split("00_")[0]
        try:
            arrays.append(_read_mpiemses_grid(output_dir, name, timestep=timestep))
        except FileNotFoundError:
            continue
    if arrays:
        result = np.zeros_like(arrays[0])
        for array in arrays:
            if array.shape == result.shape:
                result = result + array
        return result
    return _read_optional_grid(
        output_dir,
        ("rho_accumulated", "accumulated_charge_density", "rhobkac"),
        timestep=timestep,
    )


def _read_mpiemses_grid(output_dir: Path, name: str, *, timestep: int) -> np.ndarray:
    h5py = _require_h5py()
    path = _find_grid_file(output_dir, name)
    with h5py.File(path, "r") as handle:
        group = handle[name] if name in handle else handle[list(handle.keys())[0]]
        if hasattr(group, "keys"):
            keys = sorted(
                group.keys(),
                key=lambda key: (0, int(key)) if str(key).isdigit() else (1, str(key)),
            )
            if not keys:
                raise KeyError(f"{path} has no timestep datasets")
            key = keys[timestep] if timestep < 0 else keys[int(timestep)]
            array = np.asarray(group[key], dtype=np.float64)
        else:
            array = np.asarray(group, dtype=np.float64)
    if array.ndim != 3:
        raise ValueError(f"{path} must contain a 3D grid; got shape {array.shape}")
    return np.ascontiguousarray(np.transpose(array, (2, 1, 0)))


def _find_grid_file(output_dir: Path, name: str) -> Path:
    matches = sorted(output_dir.glob(f"{name}00_*.h5"))
    if not matches:
        raise FileNotFoundError(f"{name}00_*.h5 not found in {output_dir}")
    return matches[0]


def discover_mpiemses_output_directory(root: Union[str, Path]) -> Path:
    root_path = Path(root).expanduser().resolve()
    if _has_mpiemses_field_triplet(root_path):
        return root_path
    for candidate_name in ("output", "outputs", "hdf5", "h5", "data"):
        candidate = root_path / candidate_name
        if _has_mpiemses_field_triplet(candidate):
            return candidate
    matches = sorted(root_path.rglob("ex00_*.h5")) if root_path.exists() else []
    for match in matches:
        parent = match.parent
        if _has_mpiemses_field_triplet(parent):
            return parent
    raise FileNotFoundError(f"MPIEMSES3D ex/ey/ez HDF5 files not found under {root_path}")


def discover_mpiemses_plasma_toml(root: Union[str, Path]) -> Path | None:
    root_path = Path(root).expanduser().resolve()
    direct_candidates = [
        root_path / "plasma.toml",
        root_path / "input" / "plasma.toml",
        root_path / "inputs" / "plasma.toml",
        root_path.parent / "plasma.toml",
    ]
    for candidate in direct_candidates:
        if candidate.is_file():
            return candidate
    matches = sorted(root_path.rglob("plasma.toml")) if root_path.exists() else []
    return matches[0] if matches else None


def discover_mpiemses_plasma_inp(root: Union[str, Path]) -> Path | None:
    root_path = Path(root).expanduser().resolve()
    direct_candidates = [
        root_path / "plasma.inp",
        root_path / "input" / "plasma.inp",
        root_path / "inputs" / "plasma.inp",
        root_path.parent / "plasma.inp",
    ]
    for candidate in direct_candidates:
        if candidate.is_file():
            return candidate
    matches = sorted(root_path.rglob("plasma.inp")) if root_path.exists() else []
    return matches[0] if matches else None


def _has_mpiemses_field_triplet(path: Path) -> bool:
    return (
        path.is_dir()
        and any(path.glob("ex00_*.h5"))
        and any(path.glob("ey00_*.h5"))
        and any(path.glob("ez00_*.h5"))
    )


def _boundary_entries(ptcond: dict) -> tuple[list[dict], str]:
    if isinstance(ptcond.get("boundaries"), list):
        groups = ptcond.get("boundary_groups", {})
        entries = []
        for raw in ptcond["boundaries"]:
            if not isinstance(raw, dict):
                continue
            merged = {}
            group_id = raw.get("group_id")
            if isinstance(groups, dict) and isinstance(group_id, str) and isinstance(groups.get(group_id), dict):
                merged.update(groups[group_id])
            merged.update(raw)
            merged.pop("group_id", None)
            entries.append(merged)
        return entries, "complex"

    boundary_type = _normalize_boundary_type(
        ptcond.get("boundary_type", "complex" if "boundary_types" in ptcond else "none")
    )
    if boundary_type == "complex":
        boundary_types = ptcond.get("boundary_types", [])
        if isinstance(boundary_types, str):
            boundary_types = [boundary_types]
        return [{"type": btype} for btype in boundary_types], boundary_type
    if boundary_type == "none":
        return [], boundary_type
    return [{"type": boundary_type}], boundary_type


def _normalize_boundary_type(raw: object) -> str:
    btype = str(raw).strip().lower().replace("_", "-")
    if btype.startswith("open-cylinder-") and btype[-1:] in _AXES:
        return f"open-cylinder{btype[-1]}"
    if btype.startswith("plane-with-circle-") and btype[-1:] in _AXES:
        return f"plane-with-circle{btype[-1]}"
    if btype.startswith("circle-") and btype[-1:] in _AXES:
        return f"circle{btype[-1]}"
    if btype.startswith("cylinder-") and btype[-1:] in _AXES:
        return f"cylinder{btype[-1]}"
    if btype.startswith("disk-") and btype[-1:] in _AXES:
        return f"disk{btype[-1]}"
    return btype


def _is_axis_boundary_type(btype: str, prefix: str) -> bool:
    return btype.startswith(prefix) and btype[-1] in _AXES


def _object_entries(ptcond: dict) -> list[dict]:
    objects = ptcond.get("objects", [])
    if not isinstance(objects, list):
        return []
    groups = ptcond.get("object_groups", {})
    entries = []
    for raw in objects:
        if not isinstance(raw, dict):
            continue
        merged = {}
        group_id = raw.get("group_id")
        if isinstance(groups, dict) and isinstance(group_id, str) and isinstance(groups.get(group_id), dict):
            merged.update(groups[group_id])
        merged.update(raw)
        merged.pop("group_id", None)
        entries.append(merged)
    return entries


def _object_type_name(entry: dict) -> str:
    try:
        geotype = int(entry.get("geotype", -1))
    except (TypeError, ValueError):
        geotype = -1
    if geotype in {0, 1}:
        return "object:box"
    if geotype == 2:
        return "object:cylinder"
    if geotype == 3:
        return "object:sphere"
    return f"object:geotype-{geotype}"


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
        return _object_cylinder_mesh(align, float(radius), edge, coord, resolution)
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
    ptcond: dict,
    index: int,
    domain: tuple[float, float, float],
    resolution: float | None,
) -> Optional[SurfaceMesh]:
    if btype == "flat-surface":
        z = float(_entry_value(entry, ptcond, "zssurf", index, 0.0))
        return _rectangle_plane([0.0, domain[0], 0.0, domain[1], z, z], target_length=resolution)
    if btype in {
        "rectangle-hole",
        "dent-rectangle-hole",
        "cylinder-hole",
        "hyperboloid-hole",
        "ellipsoid-hole",
    }:
        return _hole_surface_mesh(btype, entry, ptcond, domain, resolution)
    if btype == "plane-with-circle-hole":
        return _plane_with_circle_hole_surface_mesh(entry, ptcond, index, domain, resolution)
    if btype == "rectangle":
        shape = _entry_value(entry, ptcond, "rectangle_shape", index, None)
        if shape is None:
            return None
        return _rectangle_mesh(shape, resolution)
    if btype == "rectangle-corners":
        corners = _entry_value(entry, ptcond, "rectangle_corners", index, None)
        if corners is None:
            return None
        return _quad_mesh(corners, target_length=resolution)
    if btype == "cuboid":
        shape = _entry_value(entry, ptcond, "cuboid_shape", index, None)
        if shape is None:
            return None
        return _box_mesh(shape, target_length=resolution)
    if btype == "sphere":
        center = _entry_value(entry, ptcond, "sphere_origin", index, None)
        radius = _entry_value(entry, ptcond, "sphere_radius", index, None)
        if center is None or radius is None:
            return None
        return _sphere_mesh(center, float(radius), target_length=resolution)
    if _is_axis_boundary_type(btype, "cylinder") or _is_axis_boundary_type(btype, "open-cylinder"):
        origin = _entry_value(entry, ptcond, "cylinder_origin", index, None)
        radius = _entry_value(entry, ptcond, "cylinder_radius", index, None)
        height = _entry_value(entry, ptcond, "cylinder_height", index, None)
        if origin is None or radius is None or height is None:
            return None
        return _cylinder_mesh(
            origin,
            float(radius),
            float(height),
            btype[-1],
            open_side=btype.startswith("open-"),
            target_length=resolution,
        )
    if _is_axis_boundary_type(btype, "disk"):
        origin = _entry_value(entry, ptcond, "disk_origin", index, None)
        height = _entry_value(entry, ptcond, "disk_height", index, None)
        radius = _entry_value(entry, ptcond, "disk_radius", index, None)
        inner_radius = _entry_value(entry, ptcond, "disk_inner_radius", index, 0.0)
        if origin is None or height is None or radius is None or inner_radius is None:
            return None
        return _annular_disk_mesh(
            origin,
            float(height),
            float(radius),
            float(inner_radius),
            btype[-1],
            target_length=resolution,
        )
    if _is_axis_boundary_type(btype, "circle"):
        center = _entry_value(entry, ptcond, "circle_origin", index, None)
        radius = _entry_value(entry, ptcond, "circle_radius", index, None)
        if center is None or radius is None:
            return None
        return _disk_mesh(center, float(radius), btype[-1], target_length=resolution)
    if _is_axis_boundary_type(btype, "plane-with-circle"):
        origin = _entry_value(entry, ptcond, "plane_with_circle_origin", index, None)
        radius = _entry_value(entry, ptcond, "plane_with_circle_radius", index, None)
        if origin is None or radius is None:
            return None
        return _plane_with_circle_mesh(origin, float(radius), btype[-1], domain, target_length=resolution)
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
        edge_values = [float(value) for value in edge]
        coord_values = [float(value) for value in coord]
        if len(edge_values) < 2 or len(coord_values) < 2:
            return []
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
        return _cylinder_primitives(origin, float(radius), height, axis, tag, open_side=False)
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
    ptcond: dict,
    index: int,
    domain: tuple[float, float, float],
) -> list[FinboundPrimitive]:
    tag = int(entry.get("tag", entry.get("material_tag", index)))
    if btype == "flat-surface":
        z = float(_entry_value(entry, ptcond, "zssurf", index, 0.0))
        return [_axis_rectangle_primitive("z", [0.0, 0.0, z], domain[0], domain[1], tag)]
    if btype in {
        "rectangle-hole",
        "dent-rectangle-hole",
        "cylinder-hole",
        "hyperboloid-hole",
        "ellipsoid-hole",
    }:
        return _hole_primitives(btype, entry, ptcond, domain, tag)
    if btype == "plane-with-circle-hole":
        return _plane_with_circle_hole_primitives(entry, ptcond, index, domain, tag)
    if btype == "rectangle":
        shape = _entry_value(entry, ptcond, "rectangle_shape", index, None)
        return [] if shape is None else _rectangle_primitives(shape, tag)
    if btype == "rectangle-corners":
        corners = _entry_value(entry, ptcond, "rectangle_corners", index, None)
        return [] if corners is None else _quad_primitives(corners, tag)
    if btype == "cuboid":
        shape = _entry_value(entry, ptcond, "cuboid_shape", index, None)
        return [] if shape is None else _box_primitives(shape, tag)
    if btype == "sphere":
        center = _entry_value(entry, ptcond, "sphere_origin", index, None)
        radius = _entry_value(entry, ptcond, "sphere_radius", index, None)
        if center is None or radius is None:
            return []
        return [_primitive("sphere", tag, [*_vector3(center), float(radius)])]
    if _is_axis_boundary_type(btype, "cylinder") or _is_axis_boundary_type(btype, "open-cylinder"):
        origin = _entry_value(entry, ptcond, "cylinder_origin", index, None)
        radius = _entry_value(entry, ptcond, "cylinder_radius", index, None)
        height = _entry_value(entry, ptcond, "cylinder_height", index, None)
        if origin is None or radius is None or height is None:
            return []
        axis = _axis_suffix(btype)
        return _cylinder_primitives(
            origin,
            float(radius),
            float(height),
            axis,
            tag,
            open_side=btype.startswith("open-"),
        )
    if _is_axis_boundary_type(btype, "disk"):
        origin = _entry_value(entry, ptcond, "disk_origin", index, None)
        height = _entry_value(entry, ptcond, "disk_height", index, None)
        radius = _entry_value(entry, ptcond, "disk_radius", index, None)
        inner_radius = _entry_value(entry, ptcond, "disk_inner_radius", index, 0.0)
        if origin is None or height is None or radius is None or inner_radius is None:
            return []
        return _annular_disk_primitives(origin, float(height), float(radius), float(inner_radius), btype[-1], tag)
    if _is_axis_boundary_type(btype, "circle"):
        center = _entry_value(entry, ptcond, "circle_origin", index, None)
        radius = _entry_value(entry, ptcond, "circle_radius", index, None)
        if center is None or radius is None:
            return []
        return [_primitive(f"circle_{btype[-1]}", tag, [*_vector3(center), float(radius)])]
    if _is_axis_boundary_type(btype, "plane-with-circle"):
        origin = _entry_value(entry, ptcond, "plane_with_circle_origin", index, None)
        radius = _entry_value(entry, ptcond, "plane_with_circle_radius", index, None)
        if origin is None or radius is None:
            return []
        return [_primitive(f"plane_circle_hole_{btype[-1]}", tag, [*_vector3(origin), float(radius)])]
    return []


def _object_cylinder_mesh(
    align: int,
    radius: float,
    edge: object,
    coord: object,
    resolution: float | None,
) -> Optional[SurfaceMesh]:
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
    return _cylinder_mesh(origin, radius, height, axis, target_length=resolution)


def _entry_value(entry: dict, ptcond: dict, key: str, index: int, default: object = None) -> object:
    if key in entry:
        return entry[key]
    if key not in ptcond:
        return default
    value = ptcond[key]
    if not isinstance(value, list):
        return value
    if not value:
        return default
    if key in {"rectangle_shape", "cuboid_shape"}:
        return _indexed_vector(value, index, 6)
    if key == "rectangle_corners":
        return _indexed_matrix(value, index, (3, 4))
    if key in {
        "sphere_origin",
        "circle_origin",
        "cylinder_origin",
        "disk_origin",
        "plane_with_circle_origin",
    }:
        return _indexed_vector(value, index, 3)
    if index < len(value):
        return value[index]
    return default


def _indexed_vector(value: list, index: int, width: int) -> object:
    if len(value) == width and not isinstance(value[0], list):
        return value
    if index < len(value) and isinstance(value[index], list):
        return value[index]
    if len(value) == width and all(isinstance(item, list) for item in value):
        return [value[axis][index] for axis in range(width)]
    return None


def _indexed_matrix(value: list, index: int, shape: tuple[int, int]) -> object:
    array = np.asarray(value, dtype=np.float64)
    if array.shape == shape:
        return array
    transposed_shape = (shape[1], shape[0])
    if array.shape == transposed_shape:
        return array.T
    if array.ndim == 3:
        if array.shape[0] > index and array.shape[1:] == shape:
            return array[index]
        if array.shape[0] > index and array.shape[1:] == transposed_shape:
            return array[index].T
        if array.shape[:2] == shape and array.shape[2] > index:
            return array[:, :, index]
    return None


def _rectangle_mesh(shape: object, target_length: float | None) -> SurfaceMesh:
    values = [float(v) for v in shape]
    widths = [values[1] - values[0], values[3] - values[2], values[5] - values[4]]
    if any(width < 0.0 for width in widths):
        raise ValueError("rectangle_shape upper bounds must be greater than or equal to lower bounds")
    if sum(abs(width) <= 1.0e-12 for width in widths) != 1:
        raise ValueError("rectangle_shape must have exactly one zero-thickness axis")
    if any(0.0 < width <= 1.0e-12 for width in widths):
        raise ValueError("rectangle_shape non-flat widths must be positive")
    return _rectangle_plane(values, target_length=target_length)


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
    xmin, xmax, ymin, ymax, zmin, zmax = [float(v) for v in shape]
    return [
        _axis_rectangle_primitive("z", [xmin, ymin, zmin], xmax - xmin, ymax - ymin, tag),
        _axis_rectangle_primitive("z", [xmin, ymin, zmax], xmax - xmin, ymax - ymin, tag),
        _axis_rectangle_primitive("x", [xmin, ymin, zmin], ymax - ymin, zmax - zmin, tag),
        _axis_rectangle_primitive("x", [xmax, ymin, zmin], ymax - ymin, zmax - zmin, tag),
        _axis_rectangle_primitive("y", [xmin, ymin, zmin], zmax - zmin, xmax - xmin, tag),
        _axis_rectangle_primitive("y", [xmin, ymax, zmin], zmax - zmin, xmax - xmin, tag),
    ]


def _quad_primitives(corners: object, tag: int) -> list[FinboundPrimitive]:
    array = np.asarray(corners, dtype=np.float64)
    if array.shape == (3, 4):
        array = array.T
    if array.shape != (4, 3):
        raise ValueError("rectangle_corners must have shape (3,4) or (4,3)")
    return [
        _primitive("triangle", tag, array[[0, 1, 2], :].reshape(-1).tolist()),
        _primitive("triangle", tag, array[[0, 2, 3], :].reshape(-1).tolist()),
    ]


def _rectangle_or_box(shape: object, target_length: float | None) -> SurfaceMesh:
    values = [float(v) for v in shape]
    if _is_degenerate(values):
        return _rectangle_plane(values, target_length=target_length)
    return _box_mesh(values, target_length=target_length)


def _is_degenerate(values: list[float]) -> bool:
    return (
        abs(values[1] - values[0]) <= 1.0e-12
        or abs(values[3] - values[2]) <= 1.0e-12
        or abs(values[5] - values[4]) <= 1.0e-12
    )


def _rectangle_plane(shape: object, *, target_length: float | None = None) -> SurfaceMesh:
    xmin, xmax, ymin, ymax, zmin, zmax = [float(v) for v in shape]
    if abs(zmax - zmin) <= 1.0e-12:
        return _axis_rectangle_grid("z", [xmin, ymin, zmin], xmax - xmin, ymax - ymin, target_length)
    elif abs(xmax - xmin) <= 1.0e-12:
        return _axis_rectangle_grid("x", [xmin, ymin, zmin], ymax - ymin, zmax - zmin, target_length)
    return _axis_rectangle_grid("y", [xmin, ymin, zmin], zmax - zmin, xmax - xmin, target_length)


def _quad_mesh(corners: object, *, target_length: float | None = None) -> SurfaceMesh:
    array = np.asarray(corners, dtype=np.float64)
    if array.shape == (3, 4):
        array = array.T
    if array.shape != (4, 3):
        raise ValueError("rectangle_corners must have shape (3,4) or (4,3)")
    nu = _segment_count(
        max(float(np.linalg.norm(array[1] - array[0])), float(np.linalg.norm(array[2] - array[3]))),
        target_length,
    )
    nv = _segment_count(
        max(float(np.linalg.norm(array[3] - array[0])), float(np.linalg.norm(array[2] - array[1]))),
        target_length,
    )
    vertices = []
    for iv in range(nv + 1):
        v = iv / nv
        left = (1.0 - v) * array[0] + v * array[3]
        right = (1.0 - v) * array[1] + v * array[2]
        for iu in range(nu + 1):
            u = iu / nu
            vertices.append(((1.0 - u) * left + u * right).tolist())
    faces = []
    stride = nu + 1
    for iv in range(nv):
        for iu in range(nu):
            a = iv * stride + iu
            b = a + 1
            c = a + stride + 1
            d = a + stride
            faces.append([a, b, c])
            faces.append([a, c, d])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces, dtype=np.int64))


def _axis_rectangle_mesh(
    axis: str,
    origin: object,
    w1: float,
    w2: float,
    target_length: float | None,
) -> SurfaceMesh:
    x, y, z = [float(v) for v in origin]
    if w1 <= 0.0 or w2 <= 0.0:
        raise ValueError("rectangle widths must be positive")
    if axis == "x":
        return _rectangle_plane([x, x, y, y + w1, z, z + w2], target_length=target_length)
    if axis == "y":
        return _rectangle_plane([x, x + w2, y, y, z, z + w1], target_length=target_length)
    return _rectangle_plane([x, x + w1, y, y + w2, z, z], target_length=target_length)


def _axis_rectangle_grid(
    axis: str,
    origin: object,
    w1: float,
    w2: float,
    target_length: float | None,
) -> SurfaceMesh:
    origin_array = np.asarray(origin, dtype=np.float64)
    if w1 < 0.0 or w2 < 0.0:
        raise ValueError("rectangle widths must be non-negative")
    n1 = _segment_count(w1, target_length)
    n2 = _segment_count(w2, target_length)
    vertices = []
    for i2 in range(n2 + 1):
        b = w2 * i2 / n2
        for i1 in range(n1 + 1):
            a = w1 * i1 / n1
            vertices.append(_axis_point(origin_array, a, b, 0.0, axis))
    faces = []
    stride = n1 + 1
    for i2 in range(n2):
        for i1 in range(n1):
            a = i2 * stride + i1
            b = a + 1
            c = a + stride + 1
            d = a + stride
            faces.append([a, b, c])
            faces.append([a, c, d])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces, dtype=np.int64))


def _optional_rectangle_plane(shape: object, target_length: float | None) -> Optional[SurfaceMesh]:
    xmin, xmax, ymin, ymax, zmin, zmax = [float(v) for v in shape]
    widths = [abs(xmax - xmin), abs(ymax - ymin), abs(zmax - zmin)]
    if sum(width <= 1.0e-12 for width in widths) != 1:
        return None
    if any(0.0 < width <= 1.0e-12 for width in widths):
        return None
    if xmax < xmin or ymax < ymin or zmax < zmin:
        return None
    return _rectangle_plane(shape, target_length=target_length)


def _cap_with_rectangle_hole_mesh(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    z: float,
    domain: tuple[float, float, float],
    target_length: float | None,
) -> SurfaceMesh:
    xmin, xmax = 0.0, float(domain[0])
    ymin, ymax = 0.0, float(domain[1])
    pieces = [
        _optional_rectangle_plane([xmin, xmax, ymin, yl, z, z], target_length),
        _optional_rectangle_plane([xmin, xl, yl, yu, z, z], target_length),
        _optional_rectangle_plane([xu, xmax, yl, yu, z, z], target_length),
        _optional_rectangle_plane([xmin, xmax, yu, ymax, z, z], target_length),
    ]
    return _combine_meshes([piece for piece in pieces if piece is not None])


def _hole_extent(
    entry: dict,
    ptcond: dict,
) -> Optional[tuple[float, float, float, float, float, float]]:
    values = [
        _hole_slot(entry, ptcond, "xlrechole", 0, None),
        _hole_slot(entry, ptcond, "xurechole", 0, None),
        _hole_slot(entry, ptcond, "ylrechole", 0, None),
        _hole_slot(entry, ptcond, "yurechole", 0, None),
        _hole_slot(entry, ptcond, "zlrechole", 1, None),
        entry.get("zssurf", ptcond.get("zssurf")),
    ]
    if any(value is None for value in values):
        return None
    xl, xu, yl, yu, zl, zu = [float(value) for value in values]
    if xu <= xl or yu <= yl or zu <= zl:
        raise ValueError("hole extent must have positive x/y/z widths")
    return xl, xu, yl, yu, zl, zu


def _hole_slot(entry: dict, ptcond: dict, key: str, slot: int, default: object) -> object:
    if key in entry:
        return _slot_value(entry[key], slot, default)
    if key in ptcond:
        return _slot_value(ptcond[key], slot, default)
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
    ptcond: dict,
    domain: tuple[float, float, float],
    resolution: float | None,
) -> Optional[SurfaceMesh]:
    extent = _hole_extent(entry, ptcond)
    if extent is None:
        return None
    xl, xu, yl, yu, zl, zu = extent
    if btype == "rectangle-hole":
        return _rectangle_hole_mesh(xl, xu, yl, yu, zl, zu, domain, resolution)
    if btype == "dent-rectangle-hole":
        rcurv = float(entry.get("rcurv", ptcond.get("rcurv", 1.0)))
        return _dent_rectangle_hole_mesh(xl, xu, yl, yu, zl, zu, rcurv, domain, resolution)
    if btype == "cylinder-hole":
        return _cylinder_hole_mesh(xl, xu, yl, yu, zl, zu, domain, resolution)
    if btype == "hyperboloid-hole":
        rcurv = float(entry.get("rcurv", ptcond.get("rcurv", 1.0)))
        return _hyperboloid_hole_mesh(xl, xu, yl, yu, zl, zu, rcurv, domain, resolution)
    if btype == "ellipsoid-hole":
        rcurv = float(entry.get("rcurv", ptcond.get("rcurv", 1.0)))
        return _ellipsoid_hole_mesh(xl, xu, yl, yu, zl, zu, rcurv, domain, resolution)
    return None


def _hole_primitives(
    btype: str,
    entry: dict,
    ptcond: dict,
    domain: tuple[float, float, float],
    tag: int,
) -> list[FinboundPrimitive]:
    extent = _hole_extent(entry, ptcond)
    if extent is None:
        return []
    xl, xu, yl, yu, zl, zu = extent
    if btype == "rectangle-hole":
        return _rectangle_hole_primitives(xl, xu, yl, yu, zl, zu, domain, tag)
    if btype == "dent-rectangle-hole":
        rcurv = float(entry.get("rcurv", ptcond.get("rcurv", 1.0)))
        return _dent_rectangle_hole_primitives(xl, xu, yl, yu, zl, zu, rcurv, domain, tag)
    if btype == "cylinder-hole":
        return _cylinder_hole_primitives(xl, xu, yl, yu, zl, zu, tag)
    if btype == "hyperboloid-hole":
        rcurv = float(entry.get("rcurv", ptcond.get("rcurv", 1.0)))
        return _hyperboloid_hole_primitives(xl, xu, yl, yu, zl, zu, rcurv, tag)
    if btype == "ellipsoid-hole":
        rcurv = float(entry.get("rcurv", ptcond.get("rcurv", 1.0)))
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
    wx, wy, wz = xu - xl, yu - yl, zu - zl
    xmidl = 0.5 * (xl + xu) - 0.5 * wx * rcurv
    xmidu = xmidl + wx * rcurv
    ymidl = 0.5 * (yl + yu) - 0.5 * wy * rcurv
    ymidu = ymidl + wy * rcurv
    zmid = zl + 0.5 * wz
    quads = [
        [[xl, yu, zu], [xmidl, ymidu, zmid], [xmidl, ymidl, zmid], [xl, yl, zu]],
        [[xl, yl, zu], [xmidl, ymidl, zmid], [xmidu, ymidl, zmid], [xu, yl, zu]],
        [[xu, yl, zu], [xmidu, ymidl, zmid], [xmidu, ymidu, zmid], [xu, yu, zu]],
        [[xu, yu, zu], [xmidu, ymidu, zmid], [xmidl, ymidu, zmid], [xl, yu, zu]],
        [[xl, yu, zl], [xmidl, ymidu, zmid], [xmidl, ymidl, zmid], [xl, yl, zl]],
        [[xl, yl, zl], [xmidl, ymidl, zmid], [xmidu, ymidl, zmid], [xu, yl, zl]],
        [[xu, yl, zl], [xmidu, ymidl, zmid], [xmidu, ymidu, zmid], [xu, yu, zl]],
        [[xu, yu, zl], [xmidu, ymidu, zmid], [xmidl, ymidu, zmid], [xl, yu, zl]],
    ]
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
    center = [0.5 * (xl + xu), 0.5 * (yl + yu), zl]
    radius = 0.5 * (xu - xl)
    height = zu - zl
    top = [center[0], center[1], zu]
    return [
        _primitive("plane_circle_hole_z", tag, [*top, radius]),
        _primitive("cylinder_z", tag, [*center, radius, height]),
        _primitive("circle_z", tag, [*center, radius]),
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
    center = [0.5 * (xl + xu), 0.5 * (yl + yu), 0.5 * (zl + zu)]
    bottom = [center[0], center[1], zl]
    top = [center[0], center[1], zu]
    max_radius = 0.5 * (xu - xl)
    min_radius = rcurv * max_radius
    height = zu - zl
    return [
        _primitive("plane_circle_hole_z", tag, [*top, max_radius]),
        _primitive("hyperboloid_z", tag, [*center, max_radius, min_radius, height]),
        _primitive("circle_z", tag, [*bottom, max_radius]),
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
    center = [0.5 * (xl + xu), 0.5 * (yl + yu), 0.5 * (zl + zu)]
    bottom = [center[0], center[1], zl]
    top = [center[0], center[1], zu]
    min_radius = 0.5 * (xu - xl)
    max_radius = rcurv * min_radius
    height = zu - zl
    return [
        _primitive("plane_circle_hole_z", tag, [*top, min_radius]),
        _primitive("ellipsoid_z", tag, [*center, min_radius, max_radius, height]),
        _primitive("circle_z", tag, [*bottom, min_radius]),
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
    wx, wy, wz = xu - xl, yu - yl, zu - zl
    xmidl = 0.5 * (xl + xu) - 0.5 * wx * rcurv
    xmidu = xmidl + wx * rcurv
    ymidl = 0.5 * (yl + yu) - 0.5 * wy * rcurv
    ymidu = ymidl + wy * rcurv
    zmid = zl + 0.5 * wz
    quads = [
        [[xl, yu, zu], [xmidl, ymidu, zmid], [xmidl, ymidl, zmid], [xl, yl, zu]],
        [[xl, yl, zu], [xmidl, ymidl, zmid], [xmidu, ymidl, zmid], [xu, yl, zu]],
        [[xu, yl, zu], [xmidu, ymidl, zmid], [xmidu, ymidu, zmid], [xu, yu, zu]],
        [[xu, yu, zu], [xmidu, ymidu, zmid], [xmidl, ymidu, zmid], [xl, yu, zu]],
        [[xl, yu, zl], [xmidl, ymidu, zmid], [xmidl, ymidl, zmid], [xl, yl, zl]],
        [[xl, yl, zl], [xmidl, ymidl, zmid], [xmidu, ymidl, zmid], [xu, yl, zl]],
        [[xu, yl, zl], [xmidu, ymidl, zmid], [xmidu, ymidu, zmid], [xu, yu, zl]],
        [[xu, yu, zl], [xmidu, ymidu, zmid], [xmidl, ymidu, zmid], [xl, yu, zl]],
    ]
    return _combine_meshes(
        [
            _axis_rectangle_mesh("z", [xl, yl, zl], wx, wy, target_length),
            *[_quad_mesh(quad, target_length=target_length) for quad in quads],
            _cap_with_rectangle_hole_mesh(xl, xu, yl, yu, zu, domain, target_length),
        ]
    )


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
    center = np.array([0.5 * (xl + xu), 0.5 * (yl + yu), zl], dtype=np.float64)
    radius = 0.5 * (xu - xl)
    height = zu - zl
    top = center.copy()
    top[2] = zu
    return _combine_meshes(
        [
            _plane_with_circle_mesh(top, radius, "z", domain, target_length=target_length),
            _cylinder_mesh(center, radius, height, "z", open_side=True, target_length=target_length),
            _disk_mesh(center, radius, "z", target_length=target_length),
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
    center = np.array([0.5 * (xl + xu), 0.5 * (yl + yu), zl], dtype=np.float64)
    max_radius = 0.5 * (xu - xl)
    min_radius = rcurv * max_radius
    height = zu - zl

    def radius_at(fraction: float) -> float:
        u = 2.0 * fraction - 1.0
        return float(np.sqrt(min_radius * min_radius + (max_radius * max_radius - min_radius * min_radius) * u * u))

    top = center.copy()
    top[2] = zu
    return _combine_meshes(
        [
            _plane_with_circle_mesh(top, max_radius, "z", domain, target_length=target_length),
            _axisymmetric_z_mesh(center, height, radius_at, target_length=target_length),
            _disk_mesh(center, max_radius, "z", target_length=target_length),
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
    center = np.array([0.5 * (xl + xu), 0.5 * (yl + yu), zl], dtype=np.float64)
    min_radius = 0.5 * (xu - xl)
    max_radius = rcurv * min_radius
    height = zu - zl

    def radius_at(fraction: float) -> float:
        u = 2.0 * fraction - 1.0
        return float(min_radius + (max_radius - min_radius) * np.sqrt(max(0.0, 1.0 - u * u)))

    top = center.copy()
    top[2] = zu
    return _combine_meshes(
        [
            _plane_with_circle_mesh(top, min_radius, "z", domain, target_length=target_length),
            _axisymmetric_z_mesh(center, height, radius_at, target_length=target_length),
            _disk_mesh(center, min_radius, "z", target_length=target_length),
        ]
    )


def _box_mesh(shape: object, *, target_length: float | None = None) -> SurfaceMesh:
    xmin, xmax, ymin, ymax, zmin, zmax = [float(v) for v in shape]
    return _combine_meshes(
        [
            _rectangle_plane([xmin, xmax, ymin, ymax, zmin, zmin], target_length=target_length),
            _rectangle_plane([xmin, xmax, ymin, ymax, zmax, zmax], target_length=target_length),
            _rectangle_plane([xmin, xmin, ymin, ymax, zmin, zmax], target_length=target_length),
            _rectangle_plane([xmax, xmax, ymin, ymax, zmin, zmax], target_length=target_length),
            _rectangle_plane([xmin, xmax, ymin, ymin, zmin, zmax], target_length=target_length),
            _rectangle_plane([xmin, xmax, ymax, ymax, zmin, zmax], target_length=target_length),
        ]
    )


def _sphere_mesh(
    center: object,
    radius: float,
    *,
    target_length: float | None = None,
    ntheta: int = 12,
    nphi: int = 24,
) -> SurfaceMesh:
    if target_length is not None:
        ntheta = _segment_count(np.pi * radius, target_length, minimum=4)
        nphi = _circular_segment_count(radius, target_length, minimum=8)
    center_array = np.asarray(center, dtype=np.float64)
    vertices = [[center_array[0], center_array[1], center_array[2] + radius]]
    for itheta in range(1, ntheta):
        theta = np.pi * itheta / ntheta
        for iphi in range(nphi):
            phi = 2.0 * np.pi * iphi / nphi
            vertices.append(
                [
                    center_array[0] + radius * np.sin(theta) * np.cos(phi),
                    center_array[1] + radius * np.sin(theta) * np.sin(phi),
                    center_array[2] + radius * np.cos(theta),
                ]
            )
    bottom = len(vertices)
    vertices.append([center_array[0], center_array[1], center_array[2] - radius])
    faces = []
    for iphi in range(nphi):
        faces.append([0, 1 + iphi, 1 + ((iphi + 1) % nphi)])
    for itheta in range(ntheta - 2):
        row = 1 + itheta * nphi
        next_row = row + nphi
        for iphi in range(nphi):
            faces.append([row + iphi, next_row + iphi, next_row + ((iphi + 1) % nphi)])
            faces.append([row + iphi, next_row + ((iphi + 1) % nphi), row + ((iphi + 1) % nphi)])
    last_row = 1 + (ntheta - 2) * nphi
    for iphi in range(nphi):
        faces.append([last_row + iphi, bottom, last_row + ((iphi + 1) % nphi)])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces))


def _axisymmetric_z_mesh(
    origin: object,
    height: float,
    radius_at,
    *,
    nz: int = 12,
    nphi: int = 32,
    target_length: float | None = None,
) -> SurfaceMesh:
    origin_array = np.asarray(origin, dtype=np.float64)
    if height <= 0.0:
        raise ValueError("axisymmetric surface height must be positive")
    if target_length is not None:
        sample_radii = [float(radius_at(i / 16)) for i in range(17)]
        nz = _segment_count(height, target_length, minimum=1)
        nphi = _circular_segment_count(max(sample_radii), target_length, minimum=8)
    vertices = []
    for iz in range(nz + 1):
        fraction = iz / nz
        radius = float(radius_at(fraction))
        z = height * fraction
        for iphi in range(nphi):
            phi = 2.0 * np.pi * iphi / nphi
            vertices.append(_axis_point(origin_array, radius * np.cos(phi), radius * np.sin(phi), z, "z"))
    faces = []
    for iz in range(nz):
        row = iz * nphi
        next_row = row + nphi
        for iphi in range(nphi):
            a = row + iphi
            b = row + ((iphi + 1) % nphi)
            c = next_row + ((iphi + 1) % nphi)
            d = next_row + iphi
            faces.append([a, b, c])
            faces.append([a, c, d])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces))


def _cylinder_mesh(
    origin: object,
    radius: float,
    height: float,
    axis: str,
    *,
    nphi: int = 24,
    target_length: float | None = None,
    open_side: bool = False,
) -> SurfaceMesh:
    origin_array = np.asarray(origin, dtype=np.float64)
    vertices = []
    nz = _segment_count(height, target_length)
    if target_length is not None:
        nphi = _circular_segment_count(radius, target_length, minimum=8)
    for iz in range(nz + 1):
        z = height * iz / nz
        for iphi in range(nphi):
            phi = 2.0 * np.pi * iphi / nphi
            vertices.append(_axis_point(origin_array, radius * np.cos(phi), radius * np.sin(phi), z, axis))
    faces = []
    for iz in range(nz):
        row = iz * nphi
        next_row = row + nphi
        for iphi in range(nphi):
            a = row + iphi
            b = row + ((iphi + 1) % nphi)
            c = next_row + ((iphi + 1) % nphi)
            d = next_row + iphi
            faces.append([a, b, c])
            faces.append([a, c, d])
    if not open_side:
        bottom_center = len(vertices)
        top_center = bottom_center + 1
        vertices.append(_axis_point(origin_array, 0.0, 0.0, 0.0, axis))
        vertices.append(_axis_point(origin_array, 0.0, 0.0, height, axis))
        top_row = nz * nphi
        for iphi in range(nphi):
            faces.append([bottom_center, (iphi + 1) % nphi, iphi])
            faces.append([top_center, top_row + iphi, top_row + ((iphi + 1) % nphi)])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces))


def _disk_mesh(
    center: object,
    radius: float,
    axis: str,
    *,
    target_length: float | None = None,
    nphi: int = 24,
) -> SurfaceMesh:
    center_array = np.asarray(center, dtype=np.float64)
    if target_length is not None:
        nphi = _circular_segment_count(radius, target_length, minimum=8)
    nr = _segment_count(radius, target_length)
    vertices = [center_array.tolist()]
    for ir in range(1, nr + 1):
        r = radius * ir / nr
        for iphi in range(nphi):
            phi = 2.0 * np.pi * iphi / nphi
            vertices.append(_axis_point(center_array, r * np.cos(phi), r * np.sin(phi), 0.0, axis))
    faces = []
    for iphi in range(nphi):
        faces.append([0, 1 + iphi, 1 + ((iphi + 1) % nphi)])
    for ir in range(1, nr):
        inner = 1 + (ir - 1) * nphi
        outer = 1 + ir * nphi
        for iphi in range(nphi):
            a = inner + iphi
            b = inner + ((iphi + 1) % nphi)
            c = outer + ((iphi + 1) % nphi)
            d = outer + iphi
            faces.append([a, b, c])
            faces.append([a, c, d])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces))


def _annulus_cap_mesh(
    center: object,
    outer_radius: float,
    inner_radius: float,
    axis: str,
    *,
    target_length: float | None = None,
    nphi: int = 32,
) -> SurfaceMesh:
    center_array = np.asarray(center, dtype=np.float64)
    if outer_radius <= 0.0:
        raise ValueError("disk_radius must be positive")
    if inner_radius < 0.0 or inner_radius >= outer_radius:
        raise ValueError("disk_inner_radius must be non-negative and smaller than disk_radius")
    if inner_radius <= 1.0e-12:
        return _disk_mesh(center_array, outer_radius, axis, target_length=target_length, nphi=nphi)
    if target_length is not None:
        nphi = _circular_segment_count(outer_radius, target_length, minimum=8)
    nr = _segment_count(outer_radius - inner_radius, target_length)
    vertices = []
    for ir in range(nr + 1):
        radius = inner_radius + (outer_radius - inner_radius) * ir / nr
        for iphi in range(nphi):
            phi = 2.0 * np.pi * iphi / nphi
            vertices.append(_axis_point(center_array, radius * np.cos(phi), radius * np.sin(phi), 0.0, axis))
    faces = []
    for ir in range(nr):
        inner = ir * nphi
        outer = (ir + 1) * nphi
        for iphi in range(nphi):
            inner_a = inner + iphi
            inner_b = inner + ((iphi + 1) % nphi)
            outer_a = outer + iphi
            outer_b = outer + ((iphi + 1) % nphi)
            faces.append([inner_a, outer_a, outer_b])
            faces.append([inner_a, outer_b, inner_b])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces))


def _annular_disk_mesh(
    origin: object,
    height: float,
    outer_radius: float,
    inner_radius: float,
    axis: str,
    *,
    target_length: float | None = None,
) -> SurfaceMesh:
    origin_array = np.asarray(origin, dtype=np.float64)
    if height <= 0.0:
        raise ValueError("disk_height must be positive")
    if outer_radius <= 0.0:
        raise ValueError("disk_radius must be positive")
    if inner_radius < 0.0 or inner_radius >= outer_radius:
        raise ValueError("disk_inner_radius must be non-negative and smaller than disk_radius")
    upper = np.asarray(_axis_point(origin_array, 0.0, 0.0, height, axis), dtype=np.float64)
    pieces = [
        _cylinder_mesh(origin_array, outer_radius, height, axis, open_side=True, target_length=target_length),
        _annulus_cap_mesh(origin_array, outer_radius, inner_radius, axis, target_length=target_length),
        _annulus_cap_mesh(upper, outer_radius, inner_radius, axis, target_length=target_length),
    ]
    if inner_radius > 1.0e-12:
        pieces.append(
            _cylinder_mesh(origin_array, inner_radius, height, axis, open_side=True, target_length=target_length)
        )
    return _combine_meshes(pieces)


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


def _plane_with_circle_mesh(
    origin: object,
    radius: float,
    axis: str,
    domain: tuple[float, float, float],
    *,
    target_length: float | None = None,
    nphi: int = 32,
) -> SurfaceMesh:
    origin_array = np.asarray(origin, dtype=np.float64)
    plane_axes = _plane_axes(axis)
    a_min = -float(origin_array[plane_axes[0]])
    a_max = float(domain[plane_axes[0]]) - float(origin_array[plane_axes[0]])
    b_min = -float(origin_array[plane_axes[1]])
    b_max = float(domain[plane_axes[1]]) - float(origin_array[plane_axes[1]])
    if a_min >= a_max or b_min >= b_max or radius <= 0.0:
        return SurfaceMesh.empty()
    if target_length is not None:
        return _axis_plane_with_circle_grid(
            origin_array,
            radius,
            axis,
            a_min,
            a_max,
            b_min,
            b_max,
            target_length,
        )

    vertices = []
    for iphi in range(nphi):
        phi = 2.0 * np.pi * iphi / nphi
        c = float(np.cos(phi))
        s = float(np.sin(phi))
        vertices.append(_axis_point(origin_array, radius * c, radius * s, 0.0, axis))
    for iphi in range(nphi):
        phi = 2.0 * np.pi * iphi / nphi
        c = float(np.cos(phi))
        s = float(np.sin(phi))
        outer_radius = max(radius, _rectangle_radial_extent(c, s, a_min, a_max, b_min, b_max))
        vertices.append(_axis_point(origin_array, outer_radius * c, outer_radius * s, 0.0, axis))

    faces = []
    for iphi in range(nphi):
        inner_a = iphi
        inner_b = (iphi + 1) % nphi
        outer_a = nphi + iphi
        outer_b = nphi + ((iphi + 1) % nphi)
        faces.append([inner_a, outer_a, outer_b])
        faces.append([inner_a, outer_b, inner_b])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces))


def _axis_plane_with_circle_grid(
    origin: np.ndarray,
    radius: float,
    axis: str,
    a_min: float,
    a_max: float,
    b_min: float,
    b_max: float,
    target_length: float,
) -> SurfaceMesh:
    na = _segment_count(a_max - a_min, target_length)
    nb = _segment_count(b_max - b_min, target_length)
    vertices = []
    for ib in range(nb + 1):
        b = b_min + (b_max - b_min) * ib / nb
        for ia in range(na + 1):
            a = a_min + (a_max - a_min) * ia / na
            vertices.append(_axis_point(origin, a, b, 0.0, axis))
    faces = []
    stride = na + 1
    radius2 = radius * radius
    for ib in range(nb):
        bc = b_min + (b_max - b_min) * (ib + 0.5) / nb
        for ia in range(na):
            ac = a_min + (a_max - a_min) * (ia + 0.5) / na
            if ac * ac + bc * bc < radius2:
                continue
            a = ib * stride + ia
            b = a + 1
            c = a + stride + 1
            d = a + stride
            faces.append([a, b, c])
            faces.append([a, c, d])
    if not faces:
        return SurfaceMesh.empty()
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces, dtype=np.int64))


def _plane_with_circle_hole_primitives(
    entry: dict,
    ptcond: dict,
    index: int,
    domain: tuple[float, float, float],
    tag: int,
) -> list[FinboundPrimitive]:
    zlower = _entry_value(entry, ptcond, "plane_with_circle_hole_zlower", index, None)
    height = _entry_value(entry, ptcond, "plane_with_circle_hole_height", index, None)
    radius = _entry_value(entry, ptcond, "plane_with_circle_hole_radius", index, None)
    if zlower is None or height is None or radius is None:
        return []
    zlower = float(zlower)
    height = float(height)
    radius = float(radius)
    if height <= 0.0 or radius <= 0.0:
        raise ValueError("plane-with-circle-hole height and radius must be positive")
    lower = [0.5 * domain[0], 0.5 * domain[1], zlower]
    upper = [lower[0], lower[1], zlower + height]
    return [
        _primitive("plane_circle_hole_z", tag, [*upper, radius]),
        _primitive("cylinder_z", tag, [*lower, radius, height]),
        _primitive("plane_circle_hole_z", tag, [*lower, radius]),
    ]


def _plane_with_circle_hole_surface_mesh(
    entry: dict,
    ptcond: dict,
    index: int,
    domain: tuple[float, float, float],
    target_length: float | None,
) -> Optional[SurfaceMesh]:
    zlower = _entry_value(entry, ptcond, "plane_with_circle_hole_zlower", index, None)
    height = _entry_value(entry, ptcond, "plane_with_circle_hole_height", index, None)
    radius = _entry_value(entry, ptcond, "plane_with_circle_hole_radius", index, None)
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
    return _combine_meshes(
        [
            _plane_with_circle_mesh(upper, radius, "z", domain, target_length=target_length),
            _cylinder_mesh(lower, radius, height, "z", open_side=True, target_length=target_length),
            _plane_with_circle_mesh(lower, radius, "z", domain, target_length=target_length),
        ]
    )


def _plane_axes(axis: str) -> tuple[int, int]:
    if axis == "x":
        return (1, 2)
    if axis == "y":
        return (0, 2)
    return (0, 1)


def _rectangle_radial_extent(
    c: float,
    s: float,
    a_min: float,
    a_max: float,
    b_min: float,
    b_max: float,
) -> float:
    candidates = []
    eps = 1.0e-12
    if c > eps:
        candidates.append(a_max / c)
    elif c < -eps:
        candidates.append(a_min / c)
    if s > eps:
        candidates.append(b_max / s)
    elif s < -eps:
        candidates.append(b_min / s)
    positive = [value for value in candidates if value > 0.0]
    return min(positive) if positive else 0.0


def _axis_point(origin: np.ndarray, a: float, b: float, t: float, axis: str) -> list[float]:
    if axis == "x":
        return [origin[0] + t, origin[1] + a, origin[2] + b]
    if axis == "y":
        return [origin[0] + a, origin[1] + t, origin[2] + b]
    return [origin[0] + a, origin[1] + b, origin[2] + t]


def _combine_meshes(meshes: list[SurfaceMesh]) -> SurfaceMesh:
    meshes = [mesh for mesh in meshes if mesh.nfaces > 0]
    if not meshes:
        return SurfaceMesh.empty()
    vertices = []
    faces = []
    offset = 0
    for mesh in meshes:
        vertices.append(mesh.vertices)
        faces.append(mesh.faces + offset)
        offset += mesh.vertices.shape[0]
    return SurfaceMesh.from_arrays(vertices=np.vstack(vertices), faces=np.vstack(faces))


__all__ = [
    "FinboundPrimitive",
    "MpiemsesBoundaryImport",
    "SUPPORTED_MPIEMSES_BOUNDARY_MESH_TYPES",
    "discover_mpiemses_output_directory",
    "discover_mpiemses_plasma_inp",
    "discover_mpiemses_plasma_toml",
    "import_plasma_toml_finbound_primitives",
    "import_plasma_toml_boundaries",
    "load_mpiemses_field_snapshot",
]
