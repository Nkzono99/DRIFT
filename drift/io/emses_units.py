from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import tomllib
from typing import Union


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
    def from_toml_file(cls, path: Union[str, Path]) -> "EmsesUnitSystem":
        import emout

        toml_path = Path(path)
        with toml_path.open("rb") as stream:
            conversion = tomllib.load(stream).get("meta", {}).get("unit_conversion", {})
        if "dx" in conversion and "to_c" in conversion and hasattr(emout, "Units"):
            return cls.from_emout_unit(emout.Units(dx=float(conversion["dx"]), to_c=float(conversion["to_c"])))
        data = emout.Emout(
            toml_path.parent,
            input_path=toml_path,
            output_directory=toml_path.parent,
        )
        unit = getattr(data, "unit", None)
        if unit is None:
            conversion = getattr(getattr(data, "toml", None), "meta", {}).get("unit_conversion", {})
            if conversion:
                unit = emout.Units(dx=float(conversion["dx"]), to_c=float(conversion["to_c"]))
        if unit is None:
            raise ValueError("emout.Emout(...).unit is required for EMSES SI conversion")
        return cls.from_emout_unit(unit)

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

def _translator_scale(unit: object, name: str) -> float:
    translator = getattr(unit, name)
    return float(translator.reverse(1.0))


__all__ = ["EmsesUnitSystem"]
