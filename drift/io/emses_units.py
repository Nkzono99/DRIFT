from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Union


CLIGHT = 299792458.0
ELEMCHG = 1.602176634e-19
MASSELE = 9.1093837015e-31
EPS0 = 8.8541878128e-12
QM_E = ELEMCHG / MASSELE


@dataclass(frozen=True)
class EmsesUnitSystem:
    """EMSES normalized-unit to SI conversion scales."""

    length: float
    time: float
    velocity: float
    mass: float
    charge: float
    electric_field: float
    magnetic_field: float
    potential: float
    charge_density: float
    current_density: float

    @classmethod
    def from_toml(cls, data: dict[str, Any]) -> "EmsesUnitSystem":
        meta = data.get("meta", {})
        unit_conversion = meta.get("unit_conversion", {}) if isinstance(meta, dict) else {}
        dx = _scalar(unit_conversion.get("dx"))
        to_c = _scalar(unit_conversion.get("to_c", unit_conversion.get("cv")))
        if dx is None or to_c is None:
            raise ValueError("plasma.toml must contain [meta.unit_conversion] dx and to_c for SI conversion")
        return cls.from_dx_to_c(float(dx), float(to_c))

    @classmethod
    def from_toml_file(cls, path: Union[str, Path]) -> "EmsesUnitSystem":
        try:
            import tomllib
        except ImportError:
            import tomli as tomllib
        with open(path, "rb") as handle:
            return cls.from_toml(tomllib.load(handle))

    @classmethod
    def from_dx_to_c(cls, dx: float, to_c: float) -> "EmsesUnitSystem":
        velocity = CLIGHT / float(to_c)
        length = float(dx)
        time = length / velocity
        mass = EPS0 * length**3 / (QM_E**2 * time**2)
        charge = mass * QM_E
        electric_field = velocity**2 / (QM_E * length)
        magnetic_field = velocity / (QM_E * length)
        potential = electric_field * length
        charge_density = charge / length**3
        current_density = charge * velocity / length**3
        return cls(
            length=length,
            time=time,
            velocity=velocity,
            mass=mass,
            charge=charge,
            electric_field=electric_field,
            magnetic_field=magnetic_field,
            potential=potential,
            charge_density=charge_density,
            current_density=current_density,
        )


def _scalar(value: object) -> float | None:
    if value is None:
        return None
    if isinstance(value, (list, tuple)):
        if not value:
            return None
        return float(value[0])
    return float(value)


__all__ = ["EmsesUnitSystem"]
