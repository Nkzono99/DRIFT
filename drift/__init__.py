from __future__ import annotations

__all__ = [
    "ChargingLUT",
    "DistributionSpec",
    "Drift",
    "FieldSnapshot",
    "Particle",
    "ReleaseKernel",
    "advance_uniform",
]
__version__ = "0.1.0.dev0"


def __getattr__(name: str):
    if name == "Particle":
        from .core import Particle

        return Particle
    if name == "advance_uniform":
        from .wrapper import advance_uniform

        return advance_uniform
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
