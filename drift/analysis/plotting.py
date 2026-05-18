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
    """Plot a surface accumulation quantity on imported surface face centers."""

    try:
        import matplotlib

        matplotlib.use("Agg", force=True)
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise RuntimeError("matplotlib is required for DRIFT plotting helpers") from exc

    values = np.asarray(Drift(output_path).surface_accumulation(quantity), dtype=np.float64)
    if values.ndim != 2:
        raise ValueError(f"surface quantity must have shape (face, size_bin): {quantity}")
    if size_bin is None:
        face_values = np.sum(values, axis=1)
        size_label = "all size bins"
    else:
        index = int(size_bin)
        if index < 0 or index >= values.shape[1]:
            raise IndexError(f"size_bin out of range for {quantity}: {index}")
        face_values = values[:, index]
        size_label = f"size_bin {index}"

    field = FieldSnapshot.read(field_path)
    centers = np.asarray(field.surface.face_center, dtype=np.float64)
    if centers.shape[0] != face_values.size:
        raise ValueError(
            "field surface face count does not match surface accumulation face count: "
            f"{centers.shape[0]} != {face_values.size}"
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


__all__ = ["Projection", "plot_surface_quantity"]
