"""Dust-origin photoemission shared by analytical and backtraced charging."""
from pathlib import Path

import numpy as np

from drift.charging.photoemission import escape_probability
from drift.charging.photoemission_config import _resolve_species_groups
from drift.charging.raycast_photoemission import PhotoelectronRaycastModel, sun_direction_from_angles
from drift.config import load_toml, section
from drift.io.field_snapshot import FieldSnapshot


def _photo_model(config: dict, plasma_path: Path | None) -> PhotoelectronRaycastModel | None:
    photo = section(config, "photoemission")
    if "ray_zenith_angle_deg" in photo and "ray_azimuth_angle_deg" in photo:
        return PhotoelectronRaycastModel(float(photo.get("current_density", 0.0)),
            sun_direction_from_angles(photo["ray_zenith_angle_deg"], photo["ray_azimuth_angle_deg"]))
    if plasma_path is not None:
        data = load_toml(str(plasma_path))
        entries = _resolve_species_groups(data)
        emission = data.get("emissn", {})
        has_angles = ("ray_zenith_angle_deg" in emission and "ray_azimuth_angle_deg" in emission)
        has_angles |= bool(entries and "vdthz" in entries[0] and "vdthxy" in entries[0])
        if not has_angles:
            return None
        try:
            return PhotoelectronRaycastModel.from_plasma_toml(plasma_path,
                current_density=float(photo.get("current_density", 0.0)))
        except (ValueError, KeyError, IndexError):
            pass
    return None


def dust_photoemission(config: dict, plasma_path: Path | None, field: FieldSnapshot,
                       target: str, ids: np.ndarray, psi: np.ndarray) -> tuple[np.ndarray, str]:
    """SI j_photo for grid nodes or face centres, with the OML illumination rules."""
    current = float(section(config, "photoemission").get("current_density", 0.0))
    if not np.isfinite(current) or current < 0:
        raise ValueError("[photoemission] current_density must be finite and nonnegative (A/m^2)")
    raycast = _photo_model(config, plasma_path) if current > 0 else None
    illumination = config.get("oml", {}).get("dust_photoemission",
        "raycast" if current > 0 and raycast is not None and field.surface.nfaces else "none")
    if illumination not in {"none", "uniform", "raycast"}:
        raise ValueError("[oml] dust_photoemission must be none, uniform, or raycast")
    if illumination == "raycast" and (raycast is None or not field.surface.nfaces):
        raise ValueError("OML raycast requires surface mesh and sun direction in photoemission/plasma.toml")
    result = np.zeros((len(ids), len(psi)))
    if illumination != "none" and current > 0:
        curve = current * escape_probability(psi, 2.0)
        for start in range(0, len(ids), 8192):
            chunk = ids[start:start + 8192]
            lit = np.ones(len(chunk), dtype=bool)
            if illumination == "raycast":
                if target == "grid":
                    nx, ny, _ = field.shape
                    positions = np.column_stack([field.x[chunk % nx], field.y[(chunk // nx) % ny],
                                                 field.z[chunk // (nx * ny)]])
                    ignored = None
                else:
                    positions, ignored = field.surface.face_center[chunk], chunk
                lit = raycast.is_illuminated_many(positions, field.surface, ignore_faces=ignored)
            result[start:start + len(chunk)] = lit[:, None] * curve
    return result, illumination
