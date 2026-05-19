from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np


@dataclass(frozen=True)
class AdhesionModel:
    model: str = "vdw_work"
    hamaker_constant: float = 1.0e-19
    contact_distance: float = 0.4e-9
    cutoff_distance: float = 10.0e-9
    roughness_factor: float = 1.0
    contact_geometry: str = "sphere_sphere"
    contact_count: float = 1.0
    peel_factor: float = 1.0
    work_mean: float | None = None
    sigma_ln: float = 0.0

    @classmethod
    def from_config(cls, config: dict[str, Any]) -> "AdhesionModel":
        model = str(config.get("model", "vdw_work"))
        return cls(
            model=model,
            hamaker_constant=float(config.get("hamaker_constant", config.get("A_H", 1.0e-19))),
            contact_distance=float(config.get("contact_distance", config.get("z0", 0.4e-9))),
            cutoff_distance=float(config.get("cutoff_distance", config.get("s_c", 10.0e-9))),
            roughness_factor=float(config.get("roughness_factor", config.get("eta", 1.0))),
            contact_geometry=str(config.get("contact_geometry", "sphere_sphere")),
            contact_count=float(config.get("contact_count", 1.0)),
            peel_factor=float(config.get("peel_factor", config.get("chi_peel", 1.0))),
            work_mean=(
                float(config["Wadh_mean"])
                if "Wadh_mean" in config
                else (float(config["work_mean"]) if "work_mean" in config else None)
            ),
            sigma_ln=float(config.get("sigma_ln", 0.0)),
        )

    def effective_radius(self, radius: np.ndarray | float) -> np.ndarray:
        radius_array = np.asarray(radius, dtype=np.float64)
        geometry = self.contact_geometry.lower()
        if geometry in {"sphere_plane", "plane", "flat"}:
            return radius_array
        if geometry in {"sphere_sphere", "two_sphere", "beach_grain"}:
            return 0.5 * radius_array
        raise ValueError("contact_geometry must be 'sphere_sphere' or 'sphere_plane'")

    def pull_off_force(self, radius: np.ndarray | float) -> np.ndarray:
        r_star = self.effective_radius(radius)
        return self.contact_count * self.roughness_factor * self.hamaker_constant * r_star / (
            6.0 * self.contact_distance**2
        )

    def adhesion_work(self, radius: np.ndarray | float) -> np.ndarray:
        if self.work_mean is not None and self.model == "lognormal_work":
            return np.full_like(np.asarray(radius, dtype=np.float64), self.work_mean, dtype=np.float64)
        r_star = self.effective_radius(radius)
        if self.contact_distance <= 0.0:
            raise ValueError("contact_distance must be positive")
        if self.cutoff_distance <= self.contact_distance:
            raise ValueError("cutoff_distance must be larger than contact_distance")
        work_per_contact = self.roughness_factor * self.hamaker_constant * r_star / 6.0
        work_per_contact *= 1.0 / self.contact_distance - 1.0 / self.cutoff_distance
        return self.peel_factor * self.contact_count * work_per_contact


def adhesion_diagnostics(model: AdhesionModel, radii: np.ndarray, nface: int) -> dict[str, np.ndarray]:
    radius = np.asarray(radii, dtype=np.float64)
    force = np.tile(model.pull_off_force(radius)[None, :], (int(nface), 1))
    work = np.tile(model.adhesion_work(radius)[None, :], (int(nface), 1))
    r_star = np.tile(model.effective_radius(radius)[None, :], (int(nface), 1))
    return {
        "F_adh_mean": force,
        "W_adh_mean": work,
        "R_star_adh": r_star,
        "adhesion_contact_count": np.full((int(nface), radius.size), model.contact_count, dtype=np.float64),
        "adhesion_peel_factor": np.full((int(nface), radius.size), model.peel_factor, dtype=np.float64),
    }


__all__ = ["AdhesionModel", "adhesion_diagnostics"]
