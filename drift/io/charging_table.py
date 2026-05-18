from __future__ import annotations

from pathlib import Path
from typing import Union

from drift.io.charging_lut import ChargingLUT
from drift.io.field_snapshot import FieldSnapshot
from drift.io.release_kernel import ReleaseKernel


HEADER = "node,i,j,k,x,y,z,size_bin,radius,Q_eq,psi_eq,tau_Q"


def write_charging_table(
    path: Union[str, Path],
    *,
    field: FieldSnapshot,
    lut: ChargingLUT,
    release_kernel: ReleaseKernel,
) -> None:
    from drift.charging.equilibrium import EquilibriumChargingModel

    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
    with output.open("w", encoding="utf-8") as handle:
        handle.write(HEADER + "\n")
        node = 0
        for k, z in enumerate(field.z):
            for j, y in enumerate(field.y):
                for i, x in enumerate(field.x):
                    position = [float(x), float(y), float(z)]
                    for size_slot, size_bin in enumerate(release_kernel.size_bin):
                        radius = float(release_kernel.radius[size_slot])
                        q_eq, psi_eq = model.charge_at(position, radius, size_bin=int(size_bin))
                        tau_q = lut.relaxation_time(node, size_bin=int(size_bin))
                        row = [
                            node,
                            i,
                            j,
                            k,
                            *position,
                            int(size_bin),
                            radius,
                            q_eq,
                            psi_eq,
                            tau_q,
                        ]
                        handle.write(_format_row(row) + "\n")
                    node += 1


def _format_row(row: list[object]) -> str:
    values = []
    for value in row:
        if isinstance(value, int):
            values.append(str(value))
        else:
            values.append(f"{float(value):.16e}")
    return ",".join(values)


__all__ = ["HEADER", "write_charging_table"]
