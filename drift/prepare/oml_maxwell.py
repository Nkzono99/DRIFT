"""Build canonical grid/surface charging products without a VDF solver."""
from __future__ import annotations

import json
from pathlib import Path
from collections.abc import Callable

import h5py
import numpy as np

from drift.charging.current_balance import auto_psi_grid, equilibrium_from_current_density
from drift.charging.oml import maxwell_oml_current_density
from drift.config import DRIFT_CONFIG_SECTIONS, load_toml, require_known_sections, section
from drift.io.charging_lut import ChargingLUT
from drift.io.field_snapshot import FieldSnapshot
from drift.io.hdf5_schema import validate_field_snapshot_schema
from drift.prepare.plasma_species import MaxwellSpecies, resolve_plasma_species
from drift.prepare.dust_photoemission import dust_photoemission
from drift.prepare.pipeline import PipelineDeclaration


def _interpolate_species(species: MaxwellSpecies, potential: np.ndarray, psi: np.ndarray) -> np.ndarray:
    delta = potential - species.reference_phi
    unique = np.unique(delta)
    delta_grid = unique if unique.size <= 4097 else np.linspace(delta.min(), delta.max(), 4097)
    table = np.empty((delta_grid.size, psi.size))
    for start in range(0, delta_grid.size, 64):
        table[start:start + 64] = maxwell_oml_current_density(
            charge=species.charge, mass=species.mass, density=species.density,
            thermal_speed=species.thermal_speed, drift_speed=species.drift_speed,
            delta=delta_grid[start:start + 64, None], psi=psi[None, :])
    result = np.empty((delta.size, psi.size))
    if delta_grid.size == 1:
        result[:] = table[0]
        return result
    # Interpolate all psi at once, in bounded blocks of nodes.
    for start in range(0, delta.size, 8192):
        values = delta[start:start + 8192]
        slots = np.clip(np.searchsorted(delta_grid, values, side="right") - 1, 0, len(delta_grid) - 2)
        weight = (values - delta_grid[slots]) / (delta_grid[slots + 1] - delta_grid[slots])
        result[start:start + len(values)] = (1 - weight[:, None]) * table[slots] + weight[:, None] * table[slots + 1]
    return result


def build_oml_maxwell_luts(config_path, *, targets="both", output_dir=None,
                           progress: Callable[[str], None] | None = None) -> list[Path]:
    """Write canonical products; all input/default output paths are config-relative."""
    if targets not in {"grid", "surface", "both"}:
        raise ValueError("targets must be grid, surface, or both")
    config_path = Path(config_path).resolve()
    config = load_toml(str(config_path))
    require_known_sections(config, DRIFT_CONFIG_SECTIONS, path=str(config_path))
    PipelineDeclaration.from_config(config)
    fields, oml = section(config, "fields"), section(config, "oml")
    unknown = oml.keys() - {"species", "species_mode", "reference", "psi_grid", "dust_photoemission"}
    if unknown:
        raise ValueError(f"unsupported [oml] key(s): {', '.join(sorted(unknown))}")
    if oml.get("reference", "z_upper") not in {"z_upper", "z_lower", "domain"}:
        raise ValueError("[oml] reference must be z_upper, z_lower, or domain")
    base = config_path.parent
    field_path = base / fields.get("field_snapshot", "inputs/field_snapshot.h5")
    validate_field_snapshot_schema(field_path)
    field = FieldSnapshot.read(field_path)
    plasma = fields.get("plasma_toml")
    plasma_path = None if not plasma else base / plasma
    species = resolve_plasma_species(oml, plasma_path, field)
    psi = np.asarray(oml["psi_grid"] if "psi_grid" in oml else auto_psi_grid(row.temperature_ev for row in species),
                     dtype=float)
    if psi.ndim != 1 or psi.size < 2 or np.any(~np.isfinite(psi)) or np.any(np.diff(psi) <= 0):
        raise ValueError("[oml] psi_grid must have at least two finite, strictly increasing voltages")
    if targets in {"surface", "both"} and not field.surface.nfaces:
        raise ValueError("surface OML target requires a surface mesh; use --targets grid")
    if np.any(~np.isfinite(field.phi)):
        raise ValueError("OML field potential must be finite")
    output = base / (Path(output_dir) if output_dir is not None else Path("prepare/charging/oml_maxwell"))
    output.mkdir(parents=True, exist_ok=True)
    written = []
    for target in (["grid", "surface"] if targets == "both" else [targets]):
        if progress:
            progress(f"building {target} oml_maxwell charging LUT")
        if target == "grid":
            potential = field.phi.ravel(order="F")  # x fastest: i + nx * (j + ny * k)
        else:
            potential = field.phi_at_many(field.surface.face_center)
        je = np.zeros((potential.size, psi.size))
        ji = np.zeros_like(je)
        for row in species:
            if progress:
                progress(f"integrating {row.name} ({target})")
            (je if row.charge < 0 else ji)[:] += _interpolate_species(row, potential, psi)
        jphoto, illumination = dust_photoemission(config, plasma_path, field, target,
                                                  np.arange(potential.size), psi)
        total = je + ji + jphoto
        equilibrium, status = equilibrium_from_current_density(psi, total)
        lut = ChargingLUT.from_arrays(psi_grid=psi, j_e=je, j_i=ji, j_photo=jphoto, j_total=total,
                                     psi_eq=equilibrium, equilibrium_status=status)
        path = output / ("charging_lut.h5" if target == "grid" else "surface_charging_lut.h5")
        lut.write(path)
        with h5py.File(path, "a") as handle:
            handle.attrs["model"] = "oml_maxwell"
            handle.attrs["target_kind"] = target
            handle.attrs["node_order"] = "x_fastest" if target == "grid" else "face_index"
            handle.attrs["species_json"] = json.dumps([row.metadata() for row in species])
            handle.attrs["dust_photoemission"] = illumination
            handle.attrs["config_path"] = str(config_path)
        written.append(path)
    return written


def main(args) -> int:
    for path in build_oml_maxwell_luts(args.config, targets=args.targets, progress=print):
        print(f"wrote {path}")
    return 0
