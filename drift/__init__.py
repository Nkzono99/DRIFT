from __future__ import annotations

__all__ = [
    "ChargingLUT",
    "DistributionSpec",
    "Drift",
    "FieldSnapshot",
    "ReleaseKernels",
]
__version__ = "0.1.0.dev0"


def __getattr__(name: str):
    if name == "Drift":
        from .analysis import Drift

        return Drift
    if name in {"ChargingLUT", "DistributionSpec", "FieldSnapshot", "ReleaseKernels"}:
        from .io import ChargingLUT, DistributionSpec, FieldSnapshot, ReleaseKernels

        return {
            "ChargingLUT": ChargingLUT,
            "DistributionSpec": DistributionSpec,
            "FieldSnapshot": FieldSnapshot,
            "ReleaseKernels": ReleaseKernels,
        }[name]
    raise AttributeError(f"module 'drift' has no attribute {name!r}")
