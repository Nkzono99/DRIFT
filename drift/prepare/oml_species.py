"""Compatibility imports for the shared SI plasma species resolver."""
from .plasma_species import (ELECTRON_MASS, MaxwellSpecies, reference_potential,
                             resolve_plasma_species as resolve_oml_species)

__all__ = ["ELECTRON_MASS", "MaxwellSpecies", "reference_potential", "resolve_oml_species"]
