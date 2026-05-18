from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Optional, Union

import numpy as np

from drift.charging.raycast_photoemission import PhotoelectronRaycastModel
from drift.io.field_snapshot import FieldSnapshot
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


def load_mpiemses_field_snapshot(
    *,
    output_directory: Union[str, Path],
    plasma_toml: Optional[Union[str, Path]] = None,
    timestep: int = -1,
    charge_components: bool = True,
) -> FieldSnapshot:
    output_dir = Path(output_directory)
    # DRIFT's particle force uses the total MPIEMSES3D electric field directly.
    ex = _read_mpiemses_grid(output_dir, "ex", timestep=timestep)
    ey = _read_mpiemses_grid(output_dir, "ey", timestep=timestep)
    ez = _read_mpiemses_grid(output_dir, "ez", timestep=timestep)
    phi = _read_optional_grid(output_dir, ("phisp", "phi"), timestep=timestep)
    if phi is None:
        phi = np.zeros_like(ex)

    shape = ex.shape
    x = np.arange(shape[0], dtype=np.float64)
    y = np.arange(shape[1], dtype=np.float64)
    z = np.arange(shape[2], dtype=np.float64)

    surface = SurfaceMesh.empty()
    field_boundary_mode = None
    particle_boundary_mode = None
    potential_boundary_mode = None
    periodic_axes = np.zeros(3, dtype=np.int8)
    if plasma_toml is not None:
        imported = import_plasma_toml_boundaries(plasma_toml, domain_shape=shape)
        surface = imported.surface
        field_boundary_mode = imported.field_boundary_mode
        particle_boundary_mode = imported.particle_boundary_mode
        potential_boundary_mode = imported.potential_boundary_mode
        periodic_axes = np.asarray(imported.periodic_axes, dtype=np.int8)
        try:
            raycast = PhotoelectronRaycastModel.from_plasma_toml(plasma_toml)
        except Exception:
            raycast = None
        if raycast is not None and surface.nfaces:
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
        total_charge = _read_optional_grid(output_dir, ("rho", "rho_total"), timestep=timestep)
        accumulated = _read_accumulated_charge_density(output_dir, timestep=timestep)
        if total_charge is not None and accumulated is not None and total_charge.shape == accumulated.shape:
            space_charge = total_charge - accumulated
        else:
            space_charge = total_charge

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
        electric_x_offset=[0.5, 0.0, 0.0],
        electric_y_offset=[0.0, 0.5, 0.0],
        electric_z_offset=[0.0, 0.0, 0.5],
        field_boundary_mode=field_boundary_mode,
        particle_boundary_mode=particle_boundary_mode,
        potential_boundary_mode=potential_boundary_mode,
        periodic_axes=periodic_axes,
    )


def import_plasma_toml_boundaries(
    path: Union[str, Path],
    *,
    domain_shape: Optional[tuple[int, int, int]] = None,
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

    entries, boundary_type = _boundary_entries(ptcond)
    meshes: list[SurfaceMesh] = []
    unsupported: list[str] = []
    boundary_types: list[str] = []
    for index, entry in enumerate(entries):
        btype = str(entry.get("type", entry.get("boundary_type", "none"))).strip()
        if not btype or btype == "none":
            continue
        boundary_types.append(btype)
        mesh = _mesh_for_boundary(btype, entry, ptcond, index, domain)
        if mesh is None:
            unsupported.append(btype)
            continue
        meshes.append(mesh)

    if not entries:
        for index, entry in enumerate(_object_entries(ptcond)):
            otype = _object_type_name(entry)
            boundary_types.append(otype)
            mesh = _mesh_for_object(entry)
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

    boundary_type = str(ptcond.get("boundary_type", "complex" if "boundary_types" in ptcond else "none"))
    if boundary_type == "complex":
        boundary_types = ptcond.get("boundary_types", [])
        if isinstance(boundary_types, str):
            boundary_types = [boundary_types]
        return [{"type": btype} for btype in boundary_types], boundary_type
    if boundary_type == "none":
        return [], boundary_type
    return [{"type": boundary_type}], boundary_type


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


def _mesh_for_object(entry: dict) -> Optional[SurfaceMesh]:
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
        return _rectangle_or_box(shape)
    if geotype == 2:
        align = int(entry.get("bdyalign", 3))
        radius = entry.get("bdyradius")
        edge = entry.get("bdyedge")
        coord = entry.get("bdycoord")
        if radius is None or edge is None or coord is None:
            return None
        return _object_cylinder_mesh(align, float(radius), edge, coord)
    if geotype == 3:
        center = entry.get("bdycoord")
        radius = entry.get("bdyradius")
        if center is None or radius is None:
            return None
        return _sphere_mesh(center, float(radius))
    return None


def _mesh_for_boundary(
    btype: str,
    entry: dict,
    ptcond: dict,
    index: int,
    domain: tuple[float, float, float],
) -> Optional[SurfaceMesh]:
    if btype == "flat-surface":
        z = float(_entry_value(entry, ptcond, "zssurf", index, 0.0))
        return _rectangle_plane([0.0, domain[0], 0.0, domain[1], z, z])
    if btype == "rectangle":
        shape = _entry_value(entry, ptcond, "rectangle_shape", index, None)
        if shape is None:
            return None
        return _rectangle_or_box(shape)
    if btype == "cuboid":
        shape = _entry_value(entry, ptcond, "cuboid_shape", index, None)
        if shape is None:
            return None
        return _box_mesh(shape)
    if btype == "sphere":
        center = _entry_value(entry, ptcond, "sphere_origin", index, None)
        radius = _entry_value(entry, ptcond, "sphere_radius", index, None)
        if center is None or radius is None:
            return None
        return _sphere_mesh(center, float(radius))
    if btype.startswith("cylinder") or btype.startswith("open-cylinder"):
        origin = _entry_value(entry, ptcond, "cylinder_origin", index, None)
        radius = _entry_value(entry, ptcond, "cylinder_radius", index, None)
        height = _entry_value(entry, ptcond, "cylinder_height", index, None)
        if origin is None or radius is None or height is None:
            return None
        return _cylinder_mesh(origin, float(radius), float(height), btype[-1], open_side=btype.startswith("open-"))
    if btype.startswith("circle"):
        center = _entry_value(entry, ptcond, "circle_origin", index, None)
        radius = _entry_value(entry, ptcond, "circle_radius", index, None)
        if center is None or radius is None:
            return None
        return _disk_mesh(center, float(radius), btype[-1])
    if btype.startswith("plane-with-circle") and btype[-1] in {"x", "y", "z"}:
        origin = _entry_value(entry, ptcond, "plane_with_circle_origin", index, None)
        radius = _entry_value(entry, ptcond, "plane_with_circle_radius", index, None)
        if origin is None or radius is None:
            return None
        return _plane_with_circle_mesh(origin, float(radius), btype[-1], domain)
    return None


def _object_cylinder_mesh(align: int, radius: float, edge: object, coord: object) -> Optional[SurfaceMesh]:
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
    return _cylinder_mesh(origin, radius, height, axis)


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
    if key in {"sphere_origin", "circle_origin", "cylinder_origin", "plane_with_circle_origin"}:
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


def _rectangle_or_box(shape: object) -> SurfaceMesh:
    values = [float(v) for v in shape]
    if _is_degenerate(values):
        return _rectangle_plane(values)
    return _box_mesh(values)


def _is_degenerate(values: list[float]) -> bool:
    return (
        abs(values[1] - values[0]) <= 1.0e-12
        or abs(values[3] - values[2]) <= 1.0e-12
        or abs(values[5] - values[4]) <= 1.0e-12
    )


def _rectangle_plane(shape: object) -> SurfaceMesh:
    xmin, xmax, ymin, ymax, zmin, zmax = [float(v) for v in shape]
    if abs(zmax - zmin) <= 1.0e-12:
        z = zmin
        vertices = [[xmin, ymin, z], [xmax, ymin, z], [xmax, ymax, z], [xmin, ymax, z]]
    elif abs(xmax - xmin) <= 1.0e-12:
        x = xmin
        vertices = [[x, ymin, zmin], [x, ymax, zmin], [x, ymax, zmax], [x, ymin, zmax]]
    else:
        y = ymin
        vertices = [[xmin, y, zmin], [xmin, y, zmax], [xmax, y, zmax], [xmax, y, zmin]]
    faces = [[0, 1, 2], [0, 2, 3]]
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces))


def _box_mesh(shape: object) -> SurfaceMesh:
    xmin, xmax, ymin, ymax, zmin, zmax = [float(v) for v in shape]
    vertices = np.array(
        [
            [xmin, ymin, zmin],
            [xmax, ymin, zmin],
            [xmax, ymax, zmin],
            [xmin, ymax, zmin],
            [xmin, ymin, zmax],
            [xmax, ymin, zmax],
            [xmax, ymax, zmax],
            [xmin, ymax, zmax],
        ],
        dtype=np.float64,
    )
    faces = np.array(
        [
            [0, 2, 1],
            [0, 3, 2],
            [4, 5, 6],
            [4, 6, 7],
            [0, 1, 5],
            [0, 5, 4],
            [1, 2, 6],
            [1, 6, 5],
            [2, 3, 7],
            [2, 7, 6],
            [3, 0, 4],
            [3, 4, 7],
        ],
        dtype=np.int64,
    )
    return SurfaceMesh.from_arrays(vertices=vertices, faces=faces)


def _sphere_mesh(center: object, radius: float, *, ntheta: int = 12, nphi: int = 24) -> SurfaceMesh:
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


def _cylinder_mesh(
    origin: object,
    radius: float,
    height: float,
    axis: str,
    *,
    nphi: int = 24,
    open_side: bool = False,
) -> SurfaceMesh:
    origin_array = np.asarray(origin, dtype=np.float64)
    vertices = []
    for iz in (0.0, height):
        for iphi in range(nphi):
            phi = 2.0 * np.pi * iphi / nphi
            vertices.append(_axis_point(origin_array, radius * np.cos(phi), radius * np.sin(phi), iz, axis))
    faces = []
    for iphi in range(nphi):
        a = iphi
        b = (iphi + 1) % nphi
        c = nphi + (iphi + 1) % nphi
        d = nphi + iphi
        faces.append([a, b, c])
        faces.append([a, c, d])
    if not open_side:
        bottom_center = len(vertices)
        top_center = bottom_center + 1
        vertices.append(_axis_point(origin_array, 0.0, 0.0, 0.0, axis))
        vertices.append(_axis_point(origin_array, 0.0, 0.0, height, axis))
        for iphi in range(nphi):
            faces.append([bottom_center, (iphi + 1) % nphi, iphi])
            faces.append([top_center, nphi + iphi, nphi + ((iphi + 1) % nphi)])
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces))


def _disk_mesh(center: object, radius: float, axis: str, *, nphi: int = 24) -> SurfaceMesh:
    center_array = np.asarray(center, dtype=np.float64)
    vertices = [center_array.tolist()]
    for iphi in range(nphi):
        phi = 2.0 * np.pi * iphi / nphi
        vertices.append(_axis_point(center_array, radius * np.cos(phi), radius * np.sin(phi), 0.0, axis))
    faces = [[0, 1 + iphi, 1 + ((iphi + 1) % nphi)] for iphi in range(nphi)]
    return SurfaceMesh.from_arrays(vertices=np.asarray(vertices), faces=np.asarray(faces))


def _plane_with_circle_mesh(
    origin: object,
    radius: float,
    axis: str,
    domain: tuple[float, float, float],
    *,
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
    "MpiemsesBoundaryImport",
    "import_plasma_toml_boundaries",
    "load_mpiemses_field_snapshot",
]
