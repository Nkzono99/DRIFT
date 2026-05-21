from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

from drift.charging.photoemission import photoemission_current
from drift.charging.raycast_photoemission import PhotoelectronRaycastModel
from drift.io.charging_lut import ChargingLUT
from drift.io.field_snapshot import FieldSnapshot


@dataclass(frozen=True)
class EquilibriumChargingModel:
    lut: ChargingLUT
    field: FieldSnapshot
    use_photoemission: bool = True
    jph0: float = 0.0
    electron_volt_energy: float = 2.0
    raycast_photoemission: Optional[PhotoelectronRaycastModel] = None

    def charge_at(
        self,
        position: np.ndarray,
        radius: float,
        *,
        size_bin: int = 0,
        source_face: Optional[int] = None,
    ) -> tuple[float, float]:
        photo_current = None
        if self.use_photoemission and self.jph0 > 0.0:
            cos_theta = 1.0
            if source_face is not None and 0 <= int(source_face) < self.field.surface.nfaces:
                angle = self.field.surface.solar_incidence_angle[int(source_face)]
                cos_theta = float(np.cos(angle))
            if self.raycast_photoemission is not None:
                if not self.raycast_photoemission.is_illuminated(
                    position,
                    self.field.surface,
                    ignore_face=source_face,
                ):
                    cos_theta = 0.0
                elif source_face is not None and 0 <= int(source_face) < self.field.surface.nfaces:
                    cos_theta = self.raycast_photoemission.incidence_cosine(
                        self.field.surface.face_normal[int(source_face)]
                    )

            def photo_current(psi: np.ndarray) -> np.ndarray:
                return photoemission_current(
                    psi,
                    radius=radius,
                    jph0=self.jph0,
                    cos_solar_incidence=cos_theta,
                    electron_volt_energy=self.electron_volt_energy,
                )

        if self._lut_matches_field_grid():
            nodes, weights = self.field.grid_interpolation_weights(position)
            return self.lut.equilibrium_charge_weighted(
                nodes,
                weights,
                radius,
                size_bin=size_bin,
                photoemission_current=photo_current,
            )

        node = self._node_for(position, source_face=source_face)
        return self.lut.equilibrium_charge(
            node,
            radius,
            size_bin=size_bin,
            photoemission_current=photo_current,
        )

    def relaxation_time_at(
        self,
        position: np.ndarray,
        *,
        size_bin: int = 0,
        source_face: Optional[int] = None,
    ) -> float:
        if self._lut_matches_field_grid():
            nodes, weights = self.field.grid_interpolation_weights(position)
            return self.lut.relaxation_time_weighted(nodes, weights, size_bin=size_bin)
        node = self._node_for(position, source_face=source_face)
        return self.lut.relaxation_time(node, size_bin=size_bin)

    def photoelectron_charge_increment(
        self,
        position: np.ndarray,
        radius: float,
        elapsed: float,
        *,
        source_face: Optional[int] = None,
    ) -> float:
        if self.raycast_photoemission is None:
            return 0.0
        return self.raycast_photoemission.charge_increment(
            position=position,
            radius=radius,
            dt=elapsed,
            surface=self.field.surface,
            source_face=source_face,
        )

    def _node_for(self, position: np.ndarray, *, source_face: Optional[int] = None) -> int:
        node = self.field.nearest_grid_node_index(position)
        if self._lut_matches_field_grid():
            return node
        if source_face is None:
            return min(node, self.lut.node_count - 1)
        return min(max(int(source_face), 0), self.lut.node_count - 1)

    def _lut_matches_field_grid(self) -> bool:
        return self.lut.node_count == int(np.prod(self.field.shape))

__all__ = ["EquilibriumChargingModel"]
