"""DRIFT-side batch planning and replaceable per-target velocity box provider."""
from dataclasses import dataclass

import numpy as np

from drift.prepare.defaults import DEFAULT_MAX_VDIST_TARGETS
from .selection import select_grid_target_ids, select_surface_target_ids
from .velocity_range import velocity_range_config_from_mapping, velocity_range_context, velocity_range_payload


def positive_integer(value, name):
    if type(value) is not int or value < 1:
        raise ValueError(f"{name} must be a positive integer")
    return value


def split_batches(count: int, size: int):
    positive_integer(size, "[vdist] batch_size")
    return [slice(start, min(start + size, count)) for start in range(0, count, size)]


def surface_positions(field, ids, offset: float, length_scale: float):
    """Face centres displaced along outward normals; offset is in grid units."""
    if not np.isfinite(offset) or offset < 0:
        raise ValueError("[vdist.solver] surface_offset must be finite and nonnegative")
    return field.surface.face_center[ids] + offset * length_scale * field.surface.face_normal[ids]


def target_positions(field, kind: str, settings: dict, units):
    limit = settings.get(f"max_{kind}_targets", DEFAULT_MAX_VDIST_TARGETS)
    selection = settings.get(f"{kind}_selection", "feature_stratified")
    select = select_grid_target_ids if kind == "grid" else select_surface_target_ids
    ids = select(field, max_targets=limit, method=selection)
    if not len(ids):
        raise ValueError(f"vdist {kind} has no targets")
    if kind == "grid":
        nx, ny, _ = field.shape
        positions = np.column_stack([field.x[ids % nx], field.y[(ids // nx) % ny], field.z[ids // (nx * ny)]])
    else:
        positions = surface_positions(field, ids, settings.get("solver", {}).get("surface_offset", 0.5), units.length)
    return ids, positions


def thermal_boxes(species, potential, *, coverage_sigma=5.0, margin_fraction=0.2, margin_speed=0.0):
    """SI tier-1 energy bound; thermal_sigma = sqrt(kT/m), not sqrt(2kT/m)."""
    if not np.all(np.isfinite([coverage_sigma, margin_fraction, margin_speed])) or min(coverage_sigma, margin_fraction, margin_speed) < 0:
        raise ValueError("velocity coverage/margins must be finite and nonnegative")
    seed = species.drift_speed + coverage_sigma * species.thermal_sigma
    vmax = np.sqrt(np.maximum(0., seed**2 + 2. * species.charge * (species.reference_phi - np.asarray(potential)) / species.mass))
    vmax = vmax * (1. + margin_fraction) + margin_speed
    return np.column_stack([-vmax, vmax] * 3)


@dataclass
class VelocityBoxProvider:
    """SI boxes from manual, thermal, or EMSES-normalized range maps."""
    mapping: dict
    field: object
    range_maps: dict | None = None
    units: object = None
    covered: dict | None = None

    def boxes(self, species, potential, *, positions=None, kind="grid"):
        mode = self.mapping.get("mode", "thermal")
        if mode == "thermal":
            values = thermal_boxes(species, potential, **{key: self.mapping[key] for key in
                ("coverage_sigma", "margin_fraction", "margin_speed") if key in self.mapping})
        elif mode == "manual":
            config = velocity_range_config_from_mapping({**self.mapping, "enabled": True})
            context = velocity_range_context(self.field, config)
            speeds = []
            for phi in potential:
                rows = velocity_range_payload(context, phi)["species"]
                matches = [r for r in rows if (r["species_index"] == species.species_index
                           if r.get("species_index") is not None else r["name"] == species.name)]
                if len(matches) != 1:
                    raise ValueError(f"manual velocity range requires exactly one entry for {species.name}")
                speeds.append(matches[0]["speed_max"])
            vmax = np.asarray(speeds)
            values = np.column_stack([-vmax, vmax] * 3)
        elif mode == "autorange":
            from .autorange import lookup_boxes, range_settings
            _, radius = range_settings(self.mapping)
            values = thermal_boxes(species, potential, **{key: self.mapping[key] for key in
                ("coverage_sigma", "margin_fraction", "margin_speed") if key in self.mapping})
            sources = ["autorange_fallback"] * len(potential)
            range_map = (self.range_maps or {}).get(species.species_index)
            if range_map is not None and (self.covered or {}).get(species.species_index, True):
                if positions is None or self.units is None:
                    raise ValueError("autorange box lookup requires positions and EMSES units")
                bounds, valid = lookup_boxes(range_map, np.asarray(positions) / self.units.length,
                                              kind=kind, radius=radius)
                bounds *= self.units.velocity
                centre = (bounds[:, 0::2] + bounds[:, 1::2]) / 2.
                half = (bounds[:, 1::2] - bounds[:, 0::2]) / 2.
                half = half * (1. + self.mapping.get("margin_fraction", .2)) + self.mapping.get("margin_speed", 0.)
                bounds[:, 0::2], bounds[:, 1::2] = centre - half, centre + half
                values[valid] = bounds[valid]
                sources = ["autorange" if ok else "autorange_fallback" for ok in valid]
            return values, sources
        else:
            raise ValueError('[vdist_velocity_range] mode must be "thermal", "manual", or "autorange"')
        return values, [mode] * len(potential)


def emses_targets(positions, boxes, units):
    """Canonical SI to the (n,9) EMSES batch target layout."""
    return np.column_stack([np.asarray(positions) / units.length, np.asarray(boxes) / units.velocity])
