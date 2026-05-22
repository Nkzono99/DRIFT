from __future__ import annotations

from typing import Any

from drift.cli.validation_cases import VALIDATION_CASES
from drift.cli.validation_cases import validate_beach_release_kernel
from drift.cli.validation_cases import validate_charging_equilibrium
from drift.cli.validation_cases import validate_hdf5_schema
from drift.cli.validation_cases import validate_prepare_pipeline
from drift.cli.validation_cases import validate_release_sampling
from drift.cli.validation_cases import validate_source_scaling


def main(args: Any) -> int:
    if args.case == "all":
        cases = VALIDATION_CASES
    else:
        if args.case not in VALIDATION_CASES:
            names = ", ".join(["all"] + sorted(VALIDATION_CASES))
            raise SystemExit(f"unknown validation case: {args.case}; choose one of: {names}")
        cases = {args.case: VALIDATION_CASES[args.case]}
    for name, validator in cases.items():
        validator()
        print(f"validation passed: {name}")
    return 0


__all__ = [
    "VALIDATION_CASES",
    "main",
    "validate_beach_release_kernel",
    "validate_charging_equilibrium",
    "validate_hdf5_schema",
    "validate_prepare_pipeline",
    "validate_release_sampling",
    "validate_source_scaling",
]
