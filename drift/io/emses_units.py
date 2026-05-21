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
        emout_units = _from_emout_toml_file(path)
        if emout_units is not None:
            return emout_units
        try:
            import tomllib
        except ImportError:
            import tomli as tomllib
        with open(path, "rb") as handle:
            return cls.from_toml(tomllib.load(handle))

    @classmethod
    def from_emout_unit(cls, unit: object) -> "EmsesUnitSystem":
        """Build DRIFT SI scales from ``emout.Emout(...).unit`` translators."""

        return cls(
            length=_translator_scale(unit, "length"),
            time=_translator_scale(unit, "t"),
            velocity=_translator_scale(unit, "v"),
            mass=_translator_scale(unit, "m"),
            charge=_translator_scale(unit, "q"),
            electric_field=_translator_scale(unit, "E"),
            magnetic_field=_translator_scale(unit, "B"),
            potential=_translator_scale(unit, "phi"),
            charge_density=_translator_scale(unit, "rho"),
            current_density=_translator_scale(unit, "J"),
        )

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


def _from_emout_toml_file(path: Union[str, Path]) -> EmsesUnitSystem | None:
    try:
        import emout
    except ImportError:
        return None

    toml_path = Path(path)
    try:
        data = emout.Emout(
            toml_path.parent,
            input_path=toml_path,
            output_directory=toml_path.parent,
        )
    except (AttributeError, TypeError, OSError, ValueError):
        return None
    unit = getattr(data, "unit", None)
    if unit is None:
        return None
    try:
        return EmsesUnitSystem.from_emout_unit(unit)
    except (AttributeError, TypeError, ValueError):
        return None


def _translator_scale(unit: object, name: str) -> float:
    translator = getattr(unit, name)
    return float(translator.reverse(1.0))


__all__ = ["EmsesUnitSystem"]
