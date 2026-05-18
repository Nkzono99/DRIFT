from __future__ import annotations

from typing import Any

from drift.analysis.plotting import plot_surface_quantity


def main(args: Any) -> int:
    plot_surface_quantity(
        output_path=args.input,
        field_path=args.field,
        quantity=args.quantity,
        image_path=args.output,
        size_bin=args.size_bin,
        projection=args.projection,
        cmap=args.cmap,
    )
    print(f"wrote {args.output}")
    return 0


__all__ = ["main"]
