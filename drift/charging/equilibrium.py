from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

from drift.charging.photoemission import photoemission_current
from drift.io.charging_lut import ChargingLUT
from drift.io.field_snapshot import FieldSnapshot


@dataclass(frozen=True)
class EquilibriumChargingModel:
    lut: ChargingLUT
    field: FieldSnapshot
    use_photoemission: bool = True
    jph0: float = 0.0
    electron_volt_energy: float = 2.0

    def charge_at(
        self,
        position: np.ndarray,
        radius: float,
        *,
        size_bin: int = 0,
        source_face: Optional[int] = None,
    ) -> tuple[float, float]:
        node = self.field.nearest_grid_node_index(position)
        if self.lut.node_count != int(np.prod(self.field.shape)):
            if source_face is None:
                node = min(node, self.lut.node_count - 1)
            else:
                node = min(max(int(source_face), 0), self.lut.node_count - 1)

        photo_current = None
        if self.use_photoemission and self.jph0 > 0.0:
            cos_theta = 1.0
            if source_face is not None and 0 <= int(source_face) < self.field.surface.nfaces:
                angle = self.field.surface.solar_incidence_angle[int(source_face)]
                cos_theta = float(np.cos(angle))

            def photo_current(psi: np.ndarray) -> np.ndarray:
                return photoemission_current(
                    psi,
                    radius=radius,
                    jph0=self.jph0,
                    cos_solar_incidence=cos_theta,
                    electron_volt_energy=self.electron_volt_energy,
                )

        return self.lut.equilibrium_charge(
            node,
            radius,
            size_bin=size_bin,
            photoemission_current=photo_current,
        )


__all__ = ["EquilibriumChargingModel"]
