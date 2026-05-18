from __future__ import annotations

from typing import Any

from drift.io.charging_lut import ChargingLUT
from drift.io.charging_table import write_charging_table
from drift.io.field_snapshot import FieldSnapshot
from drift.io.release_kernel import ReleaseKernel


def build_charging_table(
    *,
    field_path: str,
    charging_lut_path: str,
    release_kernel_path: str,
    output_path: str,
) -> None:
    write_charging_table(
        output_path,
        field=FieldSnapshot.read(field_path),
        lut=ChargingLUT.read(charging_lut_path),
        release_kernel=ReleaseKernel.read(release_kernel_path),
    )


def main(args: Any) -> int:
    build_charging_table(
        field_path=args.field,
        charging_lut_path=args.charging_lut,
        release_kernel_path=args.release_kernel,
        output_path=args.output,
    )
    print(f"wrote {args.output}")
    return 0


__all__ = ["build_charging_table", "main"]
