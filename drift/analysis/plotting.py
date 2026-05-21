from __future__ import annotations

from pathlib import Path
from typing import Literal

import numpy as np

from drift.analysis.dataset import Drift
from drift.io.field_snapshot import FieldSnapshot


Projection = Literal["xy", "xz", "yz"]


def plot_surface_quantity(
    *,
    output_path: str | Path,
    field_path: str | Path,
    quantity: str,
    image_path: str | Path,
    size_bin: int | None = None,
    projection: Projection = "xy",
    cmap: str = "viridis",
) -> None:
    """Plot a grid accumulation quantity interpolated onto imported surface face centers."""

    try:
        import matplotlib

        matplotlib.use("Agg", force=True)
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise RuntimeError("matplotlib is required for DRIFT plotting helpers") from exc

    values = np.asarray(Drift(output_path).grid_accumulation(quantity), dtype=np.float64)
    if values.ndim != 4:
        raise ValueError(f"grid quantity must have shape (x, y, z, size_bin): {quantity}")
    if size_bin is None:
        grid_values = np.sum(values, axis=3)
        size_label = "all size bins"
    else:
        index = int(size_bin)
        if index < 0 or index >= values.shape[3]:
            raise IndexError(f"size_bin out of range for {quantity}: {index}")
        grid_values = values[:, :, :, index]
        size_label = f"size_bin {index}"

    field = FieldSnapshot.read(field_path)
    centers = np.asarray(field.surface.face_center, dtype=np.float64)
    x, y, z = _output_grid_axes(output_path, grid_values.shape, field.x, field.y, field.z)
    face_values = np.asarray(
        [_interp3(grid_values, x, y, z, center) for center in centers],
        dtype=np.float64,
    )
    x_axis, y_axis = _projection_axes(projection)
    image = Path(image_path)
    image.parent.mkdir(parents=True, exist_ok=True)

    figure, axis = plt.subplots(figsize=(6.0, 5.0), constrained_layout=True)
    scatter = axis.scatter(
        centers[:, x_axis],
        centers[:, y_axis],
        c=face_values,
        s=36.0,
        cmap=cmap,
        edgecolors="none",
    )
    axis.set_aspect("equal", adjustable="box")
    axis.set_xlabel(_axis_label(x_axis))
    axis.set_ylabel(_axis_label(y_axis))
    axis.set_title(f"{quantity} ({size_label})")
    figure.colorbar(scatter, ax=axis, label=quantity)
    figure.savefig(image, dpi=160)
    plt.close(figure)


def _projection_axes(projection: Projection) -> tuple[int, int]:
    if projection == "xy":
        return 0, 1
    if projection == "xz":
        return 0, 2
    if projection == "yz":
        return 1, 2
    raise ValueError("projection must be 'xy', 'xz', or 'yz'")


def _axis_label(axis: int) -> str:
    return ["x", "y", "z"][axis]


def _output_grid_axes(
    output_path: str | Path,
    shape: tuple[int, int, int],
    field_x: np.ndarray,
    field_y: np.ndarray,
    field_z: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    output_axes = _read_output_grid_axes(output_path)
    if output_axes is not None and tuple(axis.size for axis in output_axes) == tuple(shape):
        return output_axes
    field_axes = (np.asarray(field_x), np.asarray(field_y), np.asarray(field_z))
    if tuple(axis.size for axis in field_axes) == tuple(shape):
        return field_axes
    return tuple(_resampled_axis(axis, count) for axis, count in zip(field_axes, shape, strict=True))


def _read_output_grid_axes(output_path: str | Path) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    try:
        import h5py
    except ImportError:
        return None

    path = Path(output_path)
    product = path / "dust_output.h5" if path.is_dir() else path
    if not product.exists():
        return None
    with h5py.File(product, "r") as handle:
        if "grid" not in handle:
            return None
        grid = handle["grid"]
        if not all(name in grid for name in ("x", "y", "z")):
            return None
        return tuple(np.asarray(grid[name], dtype=np.float64) for name in ("x", "y", "z"))


def _resampled_axis(axis: np.ndarray, count: int) -> np.ndarray:
    if count <= 0:
        raise ValueError("grid axis length must be positive")
    if axis.size == 0:
        raise ValueError("field axes must be non-empty")
    if count == 1:
        return np.asarray([(float(axis[0]) + float(axis[-1])) * 0.5], dtype=np.float64)
    if axis.size == 1:
        return np.full(count, float(axis[0]), dtype=np.float64)
    spacing = float(axis[1] - axis[0])
    lower = float(axis[0])
    upper = lower + spacing * float(axis.size)
    cell = (upper - lower) / float(count)
    return lower + (np.arange(count, dtype=np.float64) + 0.5) * cell


def _axis_index(axis: np.ndarray, value: float) -> tuple[int, int, float]:
    if axis.ndim != 1 or axis.size == 0:
        raise ValueError("grid axes must be non-empty 1D arrays")
    if axis.size == 1:
        return 0, 0, 0.0
    if value <= axis[0]:
        return 0, 0, 0.0
    if value >= axis[-1]:
        last = axis.size - 1
        return last, last, 0.0
    upper = int(np.searchsorted(axis, value, side="right"))
    lower = upper - 1
    span = axis[upper] - axis[lower]
    fraction = 0.0 if span == 0.0 else float((value - axis[lower]) / span)
    return lower, upper, fraction


def _interp3(values: np.ndarray, x: np.ndarray, y: np.ndarray, z: np.ndarray, position: np.ndarray) -> float:
    i0, i1, tx = _axis_index(x, float(position[0]))
    j0, j1, ty = _axis_index(y, float(position[1]))
    k0, k1, tz = _axis_index(z, float(position[2]))
    c000 = values[i0, j0, k0]
    c100 = values[i1, j0, k0]
    c010 = values[i0, j1, k0]
    c110 = values[i1, j1, k0]
    c001 = values[i0, j0, k1]
    c101 = values[i1, j0, k1]
    c011 = values[i0, j1, k1]
    c111 = values[i1, j1, k1]
    c00 = c000 * (1.0 - tx) + c100 * tx
    c10 = c010 * (1.0 - tx) + c110 * tx
    c01 = c001 * (1.0 - tx) + c101 * tx
    c11 = c011 * (1.0 - tx) + c111 * tx
    c0 = c00 * (1.0 - ty) + c10 * ty
    c1 = c01 * (1.0 - ty) + c11 * ty
    return float(c0 * (1.0 - tz) + c1 * tz)


__all__ = ["Projection", "plot_surface_quantity"]
