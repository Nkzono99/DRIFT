from __future__ import annotations

from drift.io.emses_units import EmsesUnitSystem


def resolve_vdist_units(
    *,
    input_unit_system: str,
    plasma_toml: str | None,
    operation: str,
) -> EmsesUnitSystem | None:
    name = str(input_unit_system).lower()
    if name == "si":
        return None
    if name != "emses":
        raise ValueError("vdist input_unit_system must be 'si' or 'emses'")
    if plasma_toml is None:
        raise ValueError(f"plasma_toml is required when {operation} EMSES-unit vdist data")
    return EmsesUnitSystem.from_toml_file(plasma_toml)


def vdist_unit_system_name(units: EmsesUnitSystem | None) -> str:
    return "emses" if units is not None else "si"
