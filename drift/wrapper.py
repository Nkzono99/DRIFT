from __future__ import annotations

import ctypes
import sys
from pathlib import Path
from typing import Iterable

import numpy as np

from .core import Particle


LIBNAME = "drift"


def _library_suffix() -> str:
    if sys.platform.startswith("linux"):
        return ".so"
    if sys.platform == "darwin":
        return ".dylib"
    if sys.platform.startswith("win"):
        return ".dll"
    raise RuntimeError(f"Unsupported platform for DRIFT: {sys.platform}")


def _library_path() -> Path:
    return Path(__file__).resolve().parent / f"lib{LIBNAME}{_library_suffix()}"


def _load_library() -> ctypes.CDLL:
    path = _library_path()
    if not path.exists():
        raise RuntimeError(
            f"DRIFT shared library is not built: {path}. "
            "Run `make` from the repository root before using the Python wrapper."
        )
    if sys.platform.startswith("win"):
        return ctypes.WinDLL(str(path))
    return ctypes.CDLL(str(path))


def _vector3(values: Iterable[float], *, name: str) -> np.ndarray:
    array = np.asarray(list(values), dtype=np.float64)
    if array.shape != (3,):
        raise ValueError(f"{name} must contain exactly three values")
    return np.ascontiguousarray(array, dtype=np.float64)


def _configure_advance_uniform(dll: ctypes.CDLL) -> None:
    vector_arg = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, shape=(3,), flags="C_CONTIGUOUS")
    dll.drift_advance_uniform.argtypes = [
        vector_arg,
        vector_arg,
        ctypes.c_double,
        ctypes.c_double,
        vector_arg,
        vector_arg,
        ctypes.c_double,
    ]
    dll.drift_advance_uniform.restype = None


def advance_uniform(
    particle: Particle,
    *,
    charge: float,
    mass: float,
    electric_field: Iterable[float],
    magnetic_field: Iterable[float],
    dt: float,
) -> Particle:
    dll = _load_library()
    _configure_advance_uniform(dll)

    position = np.ascontiguousarray(particle.position, dtype=np.float64)
    velocity = np.ascontiguousarray(particle.velocity, dtype=np.float64)
    electric = _vector3(electric_field, name="electric_field")
    magnetic = _vector3(magnetic_field, name="magnetic_field")

    dll.drift_advance_uniform(
        position,
        velocity,
        float(charge),
        float(mass),
        electric,
        magnetic,
        float(dt),
    )
    return Particle(position=position, velocity=velocity, radius=particle.radius)

