from __future__ import annotations

from pathlib import Path
from typing import Iterable, Optional, Union

import numpy as np


def _require_h5py():
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required for MPIEMSES3D HDF5 imports") from exc
    return h5py


def read_optional_grid(output_dir: Path, names: Iterable[str], *, timestep: int) -> Optional[np.ndarray]:
    for name in names:
        try:
            return read_mpiemses_grid(output_dir, name, timestep=timestep)
        except FileNotFoundError:
            continue
    return None


def read_accumulated_charge_density(output_dir: Path, *, timestep: int) -> Optional[np.ndarray]:
    arrays = []
    for path in sorted(output_dir.glob("rhobkac*00_*.h5")):
        name = path.name.split("00_")[0]
        try:
            arrays.append(read_mpiemses_grid(output_dir, name, timestep=timestep))
        except FileNotFoundError:
            continue
    if arrays:
        result = np.zeros_like(arrays[0])
        for array in arrays:
            if array.shape == result.shape:
                result = result + array
        return result
    return read_optional_grid(
        output_dir,
        ("rho_accumulated", "accumulated_charge_density", "rhobkac"),
        timestep=timestep,
    )


def read_mpiemses_grid(output_dir: Path, name: str, *, timestep: int) -> np.ndarray:
    h5py = _require_h5py()
    path = find_grid_file(output_dir, name)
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


def find_grid_file(output_dir: Path, name: str) -> Path:
    matches = sorted(output_dir.glob(f"{name}00_*.h5"))
    if not matches:
        raise FileNotFoundError(f"{name}00_*.h5 not found in {output_dir}")
    return matches[0]


def discover_mpiemses_output_directory(root: Union[str, Path]) -> Path:
    root_path = Path(root).expanduser().resolve()
    if has_mpiemses_field_triplet(root_path):
        return root_path
    for candidate_name in ("output", "outputs", "hdf5", "h5", "data"):
        candidate = root_path / candidate_name
        if has_mpiemses_field_triplet(candidate):
            return candidate
    matches = sorted(root_path.rglob("ex00_*.h5")) if root_path.exists() else []
    for match in matches:
        parent = match.parent
        if has_mpiemses_field_triplet(parent):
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


def has_mpiemses_field_triplet(path: Path) -> bool:
    return (
        path.is_dir()
        and any(path.glob("ex00_*.h5"))
        and any(path.glob("ey00_*.h5"))
        and any(path.glob("ez00_*.h5"))
    )


__all__ = [
    "discover_mpiemses_output_directory",
    "discover_mpiemses_plasma_inp",
    "discover_mpiemses_plasma_toml",
    "find_grid_file",
    "has_mpiemses_field_triplet",
    "read_accumulated_charge_density",
    "read_mpiemses_grid",
    "read_optional_grid",
]
