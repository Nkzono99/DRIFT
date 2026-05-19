from __future__ import annotations

__all__ = [
    "ChargingLUT",
    "DistributionSpec",
    "Drift",
    "FieldSnapshot",
    "ReleaseKernel",
]
__version__ = "0.1.0.dev0"


def __getattr__(name: str):
    if name == "Drift":
        from .analysis import Drift

        return Drift
    if name in {"ChargingLUT", "DistributionSpec", "FieldSnapshot", "ReleaseKernel"}:
        from .io import ChargingLUT, DistributionSpec, FieldSnapshot, ReleaseKernel

        return {
            "ChargingLUT": ChargingLUT,
            "DistributionSpec": DistributionSpec,
            "FieldSnapshot": FieldSnapshot,
            "ReleaseKernel": ReleaseKernel,
        }[name]
    raise AttributeError(f"module 'drift' has no attribute {name!r}")
