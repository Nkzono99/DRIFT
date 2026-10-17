"""Species scaling for the boundary and surface source conventions in vdist."""
from dataclasses import replace
from pathlib import Path

import numpy as np

from drift.charging.photoemission_config import _resolve_species_groups
from drift.config import load_toml
from drift.io.emses_units import EmsesUnitSystem
from drift.prepare.plasma_species import _value, resolve_plasma_species


def resolve_vdist_species(mapping: dict, plasma_path: Path, field):
    """Return (SI species, normalization labels), with zero-based EMSES indices.

    Boundary and raycast sources return unit-density PDFs. Explicit emission
    patches already include C=curf/I(u,sigma_normal) as charge-equivalent density;
    their density multiplier is therefore rho_unit/abs(q), NOT the physical
    half-Maxwellian density used by analytical OML. Thus q*n*V_unit*F equals
    sign(q)*J_unit*F. Patch-specific curfs remain inside F.
    """
    raw = mapping.get("species", "auto")
    if not isinstance(raw, (str, list)) or (isinstance(raw, str) and raw != "auto"):
        raise ValueError('[vdist] batch species must be "auto" or [[vdist.species]] overrides')
    data = load_toml(str(plasma_path))
    entries = _resolve_species_groups(data)
    if not entries:
        entries = [{} for _ in data.get("intp", {}).get("qm", [])]
    overrides = []
    for item in (raw if isinstance(raw, list) else []):
        if not isinstance(item, dict):
            raise ValueError("[[vdist.species]] entries must be tables")
        item = dict(item)
        index = item.get("species_index")
        if "name" not in item and type(index) is int and 0 <= index < len(entries):
            item["name"] = str(entries[index].get("label", entries[index].get("id", f"species_{index}")))
        overrides.append(item)
    resolved = resolve_plasma_species({"species": overrides, "reference": mapping.get("reference", "z_upper")},
                                      plasma_path, field)
    units = EmsesUnitSystem.from_toml_file(plasma_path)
    result, labels, indices = [], [], set()
    for row in resolved:
        index = row.species_index
        if type(index) is not int or not 0 <= index < len(entries) or index in indices:
            raise ValueError("vdist requires a unique, in-range species_index for every enabled species")
        indices.add(index)
        source = entries[index]
        override = {}
        for item in overrides:
            if (item.get("species_index") == index if "species_index" in item else item.get("name") == row.name):
                override.update(item)
        emission_flag = int(_value(data, source, index, "emissn", "nflag_emit", 0))
        emitting = emission_flag != 0
        patches = int(_value(data, source, index, "emissn", "nepl", 0))
        raycast = data.get("emissn", {}).get("use_raycast", False) and emission_flag == 2
        if patches and (raycast or not emitting):
            raise ValueError(f"vdist species {index}: mixed boundary/raycast and explicit emission patches have "
                             "incompatible density normalizations; disable one source")
        label = "boundary_unit_density"
        if emitting and patches:
            label = "emission_patch_density_in_pdf"
            if "density" not in override:
                row = replace(row, density=units.charge_density / abs(row.charge))
        elif emitting:
            # Isotropised zero-drift half-Maxwellian normalization, matching OML.
            # Raycast uses 2*PDF with outward/illumination gates, not curf/H.
            label = "raycast_half_maxwellian_provisional"
        if "density" in override:
            label += ":density_override"
        # For anisotropic sources the largest principal sigma bounds every
        # Cartesian component conservatively; OML keeps its original RMS sigma.
        if not ({"thermal_speed", "temperature_ev"} & override.keys()):
            path = _value(data, source, index, "intp", "path")
            peth = _value(data, source, index, "intp", "peth", path)
            if path is not None and peth is not None:
                row = replace(row, thermal_speed=np.sqrt(2.0) * max(abs(float(path)), abs(float(peth))) * units.velocity)
        result.append(row)
        labels.append(label)
    return result, labels
