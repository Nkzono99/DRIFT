"""Shared SI plasma species, resolved from EMSES TOML and overrides."""
from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from drift.charging.photoemission import ELEMENTARY_CHARGE as E
from drift.charging.photoemission_config import _resolve_species_groups
from drift.config import load_toml
from drift.io.charging_lut import EPSILON_0
from drift.io.emses_units import EmsesUnitSystem
from drift.io.field_snapshot import FieldSnapshot
from drift.prepare.vdist.velocity_range import _reference_phi_values

ELECTRON_MASS = 9.1093837015e-31


@dataclass(frozen=True)
class MaxwellSpecies:
    name: str
    species_index: int | None
    charge: float
    mass: float
    density: float
    thermal_speed: float
    drift_speed: float
    reference: str | float
    reference_phi: float

    @property
    def temperature_ev(self) -> float:
        return self.mass * self.thermal_speed**2 / (2.0 * E)

    @property
    def thermal_sigma(self) -> float:
        """Per-component standard deviation of the isotropised Maxwellian."""
        return self.thermal_speed / np.sqrt(2.0)

    def metadata(self) -> dict:
        return {**asdict(self), "temperature_ev": self.temperature_ev}


def reference_potential(field: FieldSnapshot, reference: str | float) -> float:
    if isinstance(reference, (float, int)) and not isinstance(reference, bool):
        result = float(reference)
    elif reference == "surface_mean":
        if not field.surface.nfaces:
            raise ValueError("OML surface_mean reference requires a surface mesh")
        result = float(np.mean(field.surface.surface_phi))
    elif reference in {"z_upper", "z_lower", "domain"}:
        result = float(np.mean(_reference_phi_values(field, reference)))
    else:
        raise ValueError("OML reference must be z_upper, z_lower, domain, surface_mean, or volts")
    if not np.isfinite(result):
        raise ValueError("OML reference potential must be finite")
    return result


def _value(data: dict, species: dict, index: int, group: str, key: str, default=None):
    value = species.get(key)
    if value is None:
        value = data.get(group, {}).get(key, default)
        if isinstance(value, list):
            value = value[index] if index < len(value) else default
    if isinstance(value, list):
        value = value[0] if value else default
    return value


def _auto_rows(path: Path, overrides: list[dict]) -> list[dict]:
    data = load_toml(str(path))
    entries = _resolve_species_groups(data)
    if not entries:
        # Also accept the legacy namelist-shaped TOML arrays.
        entries = [{} for _ in data.get("intp", {}).get("qm", [])]
    if not entries:
        raise ValueError("OML auto species requires [[species]] or [intp] qm in plasma.toml")
    physical = data.get("meta", {}).get("physical", {})
    physical_rows = _resolve_species_groups(physical)
    units = None

    def scales():
        nonlocal units
        if units is None:
            units = EmsesUnitSystem.from_toml_file(path)
        return units

    rows = []
    for index, species in enumerate(entries):
        name = str(species.get("label", species.get("id", f"species_{index}")))
        override = {}
        for item in overrides:
            if not isinstance(item, dict):
                raise ValueError("[[oml.species]] entries must be tables")
            if (item.get("species_index") == index if "species_index" in item else item.get("name") == name):
                override.update(item)
        if not override.get("enabled", True):
            rows.append(dict(name=name, species_index=index, enabled=False))
            continue
        phys = physical_rows[index] if index < len(physical_rows) else {}
        qm = _value(data, species, index, "intp", "qm")
        if qm is not None:
            qm = float(qm)
            if qm == 0 or not np.isfinite(qm):
                raise ValueError(f"OML species {index}: qm must be finite and nonzero")
            charge = np.copysign(E, qm)
            mass = E / abs(qm * scales().charge / scales().mass)
        elif "charge" in override and "mass" in override:
            charge, mass = float(override["charge"]), float(override["mass"])
        else:
            if "qm_sign" not in phys or "mass_ratio" not in phys:
                raise ValueError(f"OML species {index} requires qm or physical qm_sign/mass_ratio")
            charge = np.copysign(E, float(phys["qm_sign"]))
            mass = float(phys["mass_ratio"]) * ELECTRON_MASS
        charge = float(override.get("charge", charge))
        mass = float(override.get("mass", mass))
        if not np.isfinite(mass) or mass <= 0 or not np.isfinite(charge) or charge == 0:
            raise ValueError(f"OML species {index} requires finite nonzero charge and positive mass")
        # EMSES path/peth are Gaussian component standard deviations.
        parallel = _value(data, species, index, "intp", "path")
        perpendicular = _value(data, species, index, "intp", "peth", parallel)
        if parallel is not None and perpendicular is not None:
            vt = np.sqrt(2.0 * (float(parallel)**2 + 2.0 * float(perpendicular)**2) / 3.0) * scales().velocity
        elif "thermal_speed" in override:
            vt = float(override["thermal_speed"])
        elif "temperature_ev" in override:
            vt = np.sqrt(2.0 * E * float(override["temperature_ev"]) / mass)
        elif "temperature_eV" in phys:
            vt = np.sqrt(2.0 * E * float(phys["temperature_eV"]) / mass)
        else:
            raise ValueError(f"OML species {index} requires path/peth or physical temperature_eV")
        if "thermal_speed" in override:
            vt = float(override["thermal_speed"])
        elif "temperature_ev" in override:
            vt = np.sqrt(2.0 * E * float(override["temperature_ev"]) / mass)
        if not np.isfinite(vt) or vt <= 0:
            raise ValueError(f"OML species {index} requires a positive finite temperature/thermal_speed")
        drift = _value(data, species, index, "intp", "vdri")
        if drift is not None:
            drift = abs(float(drift)) * scales().velocity
        else:
            drift = float(np.linalg.norm(phys.get("drift_velocity_m_s", physical.get("drift_velocity_m_s", 0.0))))
        emitting = int(_value(data, species, index, "emissn", "nflag_emit", 0)) != 0
        if "density" in override:
            density = float(override["density"])
        elif emitting:
            current = phys.get("emission_current_density_A_m2")
            if current is None:
                current = float(_value(data, species, index, "emissn", "curf", 0.0)) * scales().current_density
            if float(current) < 0:
                raise ValueError(f"OML species {index}: emission current magnitude must be nonnegative")
            density = float(current) / (2.0 * E * vt / (2.0 * np.sqrt(np.pi)))
        else:
            wp = _value(data, species, index, "plasma", "wp")
            if wp is not None:
                density = EPSILON_0 * mass * (float(wp) / scales().time)**2 / charge**2
            else:
                density = override.get("density", phys.get("density_m3", physical.get("density_m3")))
                if density is None:
                    raise ValueError(f"OML species {index} requires wp or physical density_m3")
        rows.append(dict(name=str(species.get("label", species.get("id", f"species_{index}"))),
                         species_index=index, charge=float(charge), mass=float(mass), density=float(density),
                         thermal_speed=float(vt), drift_speed=drift,
                         **({"reference": "surface_mean"} if emitting else {})))
    return rows


def resolve_plasma_species(mapping: dict, plasma_path: Path | None, field: FieldSnapshot) -> list[MaxwellSpecies]:
    raw = mapping.get("species", "auto")
    if not isinstance(raw, (str, list)):
        raise ValueError('[oml] species must be "auto", "manual", or [[oml.species]] tables')
    # TOML cannot store both a scalar species mode and [[oml.species]].
    mode = mapping.get("species_mode", raw if isinstance(raw, str) else "auto")
    if mode not in {"auto", "manual"}:
        raise ValueError('[oml] species / species_mode must be "auto" or "manual"')
    overrides = raw if isinstance(raw, list) else []
    if mode == "auto":
        if plasma_path is None:
            raise ValueError("OML auto species requires [fields] plasma_toml")
        rows = _auto_rows(plasma_path, overrides)
    else:
        rows = []
    for override in overrides:
        if not isinstance(override, dict):
            raise ValueError("[[oml.species]] entries must be tables")
        if not override.get("name") and (mode != "auto" or "species_index" not in override or "name" in override):
            raise ValueError("[[oml.species]] requires a name or an existing auto species_index")
        if "enabled" in override and not isinstance(override["enabled"], bool):
            raise ValueError("OML species enabled must be boolean")
        if "species_index" in override and (type(override["species_index"]) is not int or override["species_index"] < 0):
            raise ValueError("OML species_index must be a nonnegative integer (zero based)")
        if "thermal_speed" in override and "temperature_ev" in override:
            raise ValueError("specify only one of OML temperature_ev and thermal_speed")
        unknown = override.keys() - {"name", "species_index", "charge", "mass", "density", "temperature_ev",
                                     "thermal_speed", "drift_speed", "reference", "enabled"}
        if unknown:
            raise ValueError(f"unsupported OML species key(s): {', '.join(sorted(unknown))}")
        matches = [i for i, row in enumerate(rows) if (
            row.get("species_index") == override["species_index"] if "species_index" in override
            else row["name"] == override["name"])]
        if len(matches) > 1:
            raise ValueError(f"ambiguous OML species override {override!r}; use a unique species_index")
        if matches:
            rows[matches[0]] = {**rows[matches[0]], **override}
        else:
            if not override.get("name"):
                raise ValueError(f"unknown EMSES species_index {override['species_index']}")
            rows.append(dict(override))
    result = []
    for row in rows:
        if not row.get("enabled", True):
            continue
        try:
            q, m, n = (float(row[key]) for key in ("charge", "mass", "density"))
            vt = (np.sqrt(2.0 * E * float(row["temperature_ev"]) / m) if "temperature_ev" in row
                  else float(row["thermal_speed"]))
        except (KeyError, ZeroDivisionError) as exc:
            raise ValueError(f"OML species {row['name']!r} requires charge, mass, density and temperature_ev/thermal_speed") from exc
        drift = float(row.get("drift_speed", 0.0))
        if not np.all(np.isfinite([q, m, n, vt, drift])) or q == 0 or m <= 0 or n < 0 or vt <= 0 or drift < 0:
            raise ValueError(f"invalid SI parameters for OML species {row['name']!r}")
        reference = row.get("reference", mapping.get("reference", "z_upper"))
        result.append(MaxwellSpecies(row["name"], row.get("species_index"), q, m, n, vt, drift,
                                     reference, reference_potential(field, reference)))
    if not result:
        raise ValueError("OML requires at least one enabled species")
    return result
