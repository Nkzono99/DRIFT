from __future__ import annotations

import tomllib
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Union

import numpy as np

from drift.surface.geometry import SurfaceMesh


def load_toml(path: Union[str, Path]) -> dict:
    with open(path, "rb") as handle:
        return tomllib.load(handle)


@dataclass(frozen=True)
class MpiemsesBoundaryImport:
    surface: SurfaceMesh
    boundary_types: tuple[str, ...]
    field_boundary_mode: Optional[np.ndarray] = None
    particle_boundary_mode: Optional[np.ndarray] = None
    potential_boundary_mode: Optional[np.ndarray] = None
    periodic_axes: tuple[bool, bool, bool] = (False, False, False)
    unsupported: tuple[str, ...] = ()


@dataclass(frozen=True)
class PlasmaBoundaryConfig:
    data: dict
    ptcond: dict
    domain: tuple[float, float, float]


AXES = ("x", "y", "z")
HOLE_BOUNDARY_TYPES = (
    "rectangle-hole",
    "dent-rectangle-hole",
    "cylinder-hole",
    "hyperboloid-hole",
    "ellipsoid-hole",
)
SINGLE_BOUNDARY_TYPES = (
    "flat-surface",
    *HOLE_BOUNDARY_TYPES,
    "plane-with-circle-hole",
)
COMPLEX_BOUNDARY_TYPES = (
    "rectangle",
    "rectangle-corners",
    "cuboid",
    "sphere",
    *tuple(f"circle{axis}" for axis in AXES),
    *tuple(f"cylinder{axis}" for axis in AXES),
    *tuple(f"open-cylinder{axis}" for axis in AXES),
    *tuple(f"disk{axis}" for axis in AXES),
    *tuple(f"plane-with-circle{axis}" for axis in AXES),
)
SUPPORTED_MPIEMSES_BOUNDARY_MESH_TYPES = tuple(
    sorted(SINGLE_BOUNDARY_TYPES + COMPLEX_BOUNDARY_TYPES)
)


def load_boundary_config(
    path: Union[str, Path],
    *,
    domain_shape: Optional[tuple[int, int, int]] = None,
) -> PlasmaBoundaryConfig:
    data = load_toml(path)
    ptcond = data.get("ptcond", {})
    if not isinstance(ptcond, dict):
        ptcond = {}
    tmgrid = data.get("tmgrid", {}) if isinstance(data.get("tmgrid", {}), dict) else {}
    nx = int(tmgrid.get("nx", domain_shape[0] - 1 if domain_shape else 1))
    ny = int(tmgrid.get("ny", domain_shape[1] - 1 if domain_shape else 1))
    nz = int(tmgrid.get("nz", domain_shape[2] - 1 if domain_shape else 1))
    domain = (float(nx), float(ny), float(nz))
    return PlasmaBoundaryConfig(data=data, ptcond=ptcond, domain=domain)


def boundary_modes(data: dict) -> tuple[Optional[np.ndarray], Optional[np.ndarray], Optional[np.ndarray], np.ndarray]:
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


def boundary_entries(ptcond: dict) -> list[dict]:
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
        return entries
    return []


def object_entries(ptcond: dict) -> list[dict]:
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


def object_type_name(entry: dict) -> str:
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


def normalize_boundary_type(raw: object) -> str:
    btype = str(raw).strip().lower().replace("_", "-")
    for prefix in ("open-cylinder", "plane-with-circle", "circle", "cylinder", "disk"):
        for axis in AXES:
            if btype == f"{prefix}-{axis}":
                return f"{prefix}{axis}"
    return btype


def is_axis_boundary_type(btype: str, prefix: str) -> bool:
    return btype in {f"{prefix}{axis}" for axis in AXES}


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


__all__ = [
    "AXES",
    "HOLE_BOUNDARY_TYPES",
    "MpiemsesBoundaryImport",
    "PlasmaBoundaryConfig",
    "SUPPORTED_MPIEMSES_BOUNDARY_MESH_TYPES",
    "boundary_entries",
    "boundary_modes",
    "is_axis_boundary_type",
    "load_boundary_config",
    "normalize_boundary_type",
    "object_entries",
    "object_type_name",
]
