from __future__ import annotations

from .charging import validate_charging_equilibrium
from .prepare import validate_prepare_pipeline
from .release import validate_beach_release_kernel
from .release import validate_release_sampling
from .release import validate_source_scaling
from .schema import validate_hdf5_schema


VALIDATION_CASES = {
    "release_sampling": validate_release_sampling,
    "charging_equilibrium": validate_charging_equilibrium,
    "source_scaling": validate_source_scaling,
    "beach_release_kernel": validate_beach_release_kernel,
    "prepare_pipeline": validate_prepare_pipeline,
    "hdf5_schema": validate_hdf5_schema,
}


__all__ = [
    "VALIDATION_CASES",
    "validate_beach_release_kernel",
    "validate_charging_equilibrium",
    "validate_hdf5_schema",
    "validate_prepare_pipeline",
    "validate_release_sampling",
    "validate_source_scaling",
]
