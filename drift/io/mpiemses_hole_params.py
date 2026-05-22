from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np


@dataclass(frozen=True)
class PlaneCircleHoleParams:
    lower: np.ndarray
    upper: np.ndarray
    radius: float
    height: float


@dataclass(frozen=True)
class ZHoleParams:
    lower: np.ndarray
    center: np.ndarray
    upper: np.ndarray
    radius: float
    height: float


def hole_extent(entry: dict) -> Optional[tuple[float, float, float, float, float, float]]:
    values = [
        hole_slot(entry, "xlrechole", 0, None),
        hole_slot(entry, "xurechole", 0, None),
        hole_slot(entry, "ylrechole", 0, None),
        hole_slot(entry, "yurechole", 0, None),
        hole_slot(entry, "zlrechole", 1, None),
        entry.get("zssurf"),
    ]
    if any(value is None for value in values):
        return None
    xl, xu, yl, yu, zl, zu = [float(value) for value in values]
    if xu <= xl or yu <= yl or zu <= zl:
        raise ValueError("hole extent must have positive x/y/z widths")
    return xl, xu, yl, yu, zl, zu


def hole_slot(entry: dict, key: str, slot: int, default: object) -> object:
    if key in entry:
        return slot_value(entry[key], slot, default)
    return default


def slot_value(value: object, slot: int, default: object) -> object:
    if isinstance(value, list):
        if slot < len(value):
            return value[slot]
        return default
    return value


def dent_rectangle_hole_quads(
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


def z_hole_params(
    xl: float,
    xu: float,
    yl: float,
    yu: float,
    zl: float,
    zu: float,
) -> ZHoleParams:
    x_center = 0.5 * (xl + xu)
    y_center = 0.5 * (yl + yu)
    lower = np.array([x_center, y_center, zl], dtype=np.float64)
    center = np.array([x_center, y_center, 0.5 * (zl + zu)], dtype=np.float64)
    upper = np.array([x_center, y_center, zu], dtype=np.float64)
    return ZHoleParams(
        lower=lower,
        center=center,
        upper=upper,
        radius=0.5 * (xu - xl),
        height=zu - zl,
    )


def plane_with_circle_hole_params(
    entry: dict,
    domain: tuple[float, float, float],
) -> Optional[PlaneCircleHoleParams]:
    zlower = entry.get("plane_with_circle_hole_zlower")
    height = entry.get("plane_with_circle_hole_height")
    radius = entry.get("plane_with_circle_hole_radius")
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
    return PlaneCircleHoleParams(lower=lower, upper=upper, radius=radius, height=height)


__all__ = [
    "PlaneCircleHoleParams",
    "ZHoleParams",
    "dent_rectangle_hole_quads",
    "hole_extent",
    "hole_slot",
    "plane_with_circle_hole_params",
    "slot_value",
    "z_hole_params",
]
