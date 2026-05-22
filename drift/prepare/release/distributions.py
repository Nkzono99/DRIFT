from __future__ import annotations

import numpy as np

from drift.io.distribution_spec import DistributionSpec
from drift.release.stochastic import weighted_histogram_distribution


def velocity_distribution_from_samples(
    samples: np.ndarray,
    *,
    weights: np.ndarray | None = None,
    default: float,
) -> DistributionSpec:
    representation, values = weighted_histogram_distribution(
        samples,
        weights,
        bins=16,
        default=default,
    )
    if representation == "constant":
        return DistributionSpec.constant(float(values["value"]))
    return DistributionSpec(
        representation=representation,
        values=values,
        attrs={},
    )


def scalar_distribution_from_launch(
    launch: dict[str, object],
    *,
    prefix: str,
    default: float,
) -> DistributionSpec:
    edges_key = f"{prefix}_bin_edges"
    pdf_key = f"{prefix}_pdf"
    if edges_key in launch or pdf_key in launch:
        if edges_key not in launch or pdf_key not in launch:
            raise ValueError(f"launch {prefix} histogram requires {edges_key} and {pdf_key}")
        return DistributionSpec(
            representation="histogram",
            values={
                "bin_edges": np.asarray(launch[edges_key], dtype=np.float64),
                "pdf": np.asarray(launch[pdf_key], dtype=np.float64),
            },
            attrs={},
        )

    representation = str(launch.get(f"{prefix}_distribution", "constant"))
    if representation == "constant":
        return DistributionSpec.constant(default)
    if representation == "lognormal":
        return DistributionSpec(
            representation="lognormal",
            values={},
            attrs={
                "mean": float(launch.get(f"{prefix}_mean", default)),
                "sigma_ln": float(launch.get(f"{prefix}_sigma_ln", 0.0)),
            },
        )
    if representation == "normal":
        return DistributionSpec(
            representation="normal",
            values={},
            attrs={
                "mean": float(launch.get(f"{prefix}_mean", default)),
                "std": float(launch.get(f"{prefix}_std", 0.0)),
            },
        )
    raise ValueError(f"unsupported launch {prefix}_distribution: {representation}")


def has_explicit_scalar_distribution(launch: dict[str, object], prefix: str) -> bool:
    return any(
        key in launch
        for key in (
            f"{prefix}_distribution",
            f"{prefix}_bin_edges",
            f"{prefix}_pdf",
            f"{prefix}_mean",
            f"{prefix}_sigma_ln",
            f"{prefix}_std",
        )
    )


def launch_direction_from_config(launch: dict[str, object]) -> DistributionSpec:
    representation = str(launch.get("direction", "surface_normal"))
    if representation == "surface_normal":
        return DistributionSpec(representation="surface_normal", values={}, attrs={})
    if representation == "cone":
        if "direction_theta_rms" in launch:
            raise ValueError("launch cone direction uses direction_theta_rms_deg")
        theta = float(np.deg2rad(float(launch.get("direction_theta_rms_deg", 0.0))))
        return DistributionSpec(representation="cone", values={}, attrs={"theta_rms": theta})
    if representation == "histogram":
        if "theta_bin_edges" in launch or "phi_bin_edges" in launch:
            raise ValueError("launch direction histogram uses direction_theta_bin_edges and direction_phi_bin_edges")
        if "direction_theta_bin_edges" not in launch or "direction_phi_bin_edges" not in launch:
            raise ValueError(
                "launch direction histogram requires direction_theta_bin_edges and direction_phi_bin_edges"
            )
        theta_edges = np.asarray(launch["direction_theta_bin_edges"], dtype=np.float64)
        phi_edges = np.asarray(launch["direction_phi_bin_edges"], dtype=np.float64)
        pdf = np.asarray(launch["direction_pdf"], dtype=np.float64)
        return DistributionSpec(
            representation="histogram",
            values={
                "theta_bin_edges": theta_edges,
                "phi_bin_edges": phi_edges,
                "pdf": pdf,
            },
            attrs={},
        )
    raise ValueError(f"unsupported launch direction: {representation}")


__all__ = [
    "has_explicit_scalar_distribution",
    "launch_direction_from_config",
    "scalar_distribution_from_launch",
    "velocity_distribution_from_samples",
]
