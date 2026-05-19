from __future__ import annotations

from pathlib import Path
from typing import Any, Optional

import numpy as np

from drift.charging.equilibrium import EquilibriumChargingModel
from drift.config import load_toml as _load_toml
from drift.config import section as _section
from drift.io.beach_history import BeachChargeHistory
from drift.io.charging_lut import ChargingLUT
from drift.io.field_snapshot import FieldSnapshot
from drift.io.hdf5_schema import (
    validate_beach_charge_history_schema,
    validate_charging_lut_schema,
    validate_field_snapshot_schema,
)
from drift.io.release_kernel import DistributionSpec, ReleaseKernel
from drift.release.adhesion import AdhesionModel, adhesion_diagnostics
from drift.release.beach import BeachReleaseDiagnostics, beach_release_diagnostics
from drift.release.stochastic import weighted_histogram_distribution


def build_simple_release_kernel(
    *,
    field_path: str,
    config_path: str,
    output_path: str,
    beach_path: Optional[str] = None,
    charging_lut_path: Optional[str] = None,
) -> None:
    config = _load_toml(config_path)
    validate_field_snapshot_schema(field_path)
    if beach_path is not None and not Path(beach_path).is_dir():
        validate_beach_charge_history_schema(beach_path)
    if charging_lut_path is not None:
        validate_charging_lut_schema(charging_lut_path)
    field = FieldSnapshot.read(field_path)
    if field.surface.nfaces == 0:
        raise ValueError("field_snapshot surface is required to build a release kernel")

    source = _section(config, "source")
    dust = _section(config, "dust")
    launch = _section(config, "launch")
    beach = _section(config, "beach_postprocess")
    adhesion = _section(config, "adhesion")
    peeling = _section(config, "peeling")
    energy = _section(config, "energy_partition")
    overcharge = _section(config, "overcharge")
    monte_carlo = _section(config, "monte_carlo")

    radii = np.asarray(dust.get("size_bins", [1.0e-6]), dtype=np.float64)
    radius_edges = dust.get("radius_edges")
    radius_sampling = str(dust.get("radius_sampling", "bin_center"))
    size_bin = np.arange(radii.size, dtype=np.int64)
    face_id = np.arange(field.surface.nfaces, dtype=np.int64)
    j0 = float(source.get("J0", 1.0))
    j_emit = np.full((face_id.size, size_bin.size), j0, dtype=np.float64)
    source_weight = np.ones_like(j_emit)
    launch_height_factor = float(beach.get("launch_height_factor", launch.get("height_factor", 10.0)))
    launch_height = np.tile((launch_height_factor * radii)[None, :], (face_id.size, 1))
    speed = float(launch.get("speed", 0.0))
    charge = float(launch.get("charge", 0.0))
    adhesion_model = AdhesionModel.from_config(adhesion)
    diagnostics = adhesion_diagnostics(adhesion_model, radii, field.surface.nfaces)
    velocity = _scalar_distribution_from_launch(launch, prefix="speed", default=speed)
    charge_distribution = _scalar_distribution_from_launch(launch, prefix="charge", default=charge)
    direction = _direction_distribution_from_launch(launch)
    beach_result = _beach_diagnostics(
        beach_path,
        beach,
        radii=radii,
        nface=field.surface.nfaces,
        launch_height=launch_height,
        adhesion_model=adhesion_model,
        dust_density=float(dust.get("density", 3000.0)),
        energy_partition=float(energy.get("mean", 1.0)),
        peeling_config=peeling,
        energy_config=energy,
        overcharge_config=overcharge,
        monte_carlo_config=monte_carlo,
    )
    diagnostics.update(beach_result.diagnostics)
    if _use_beach_charging_time(source, beach_result, size_bin.size):
        j_emit *= beach_result.emission_rate_by_size[None, :]
    if charging_lut_path is not None:
        q_eq_release = _release_equilibrium_charge(field, charging_lut_path, face_id, radii, size_bin)
        diagnostics["Q_eq_release"] = q_eq_release
        if "Q_crit_mean" in diagnostics:
            release_allowed = _release_allowed_by_charging(q_eq_release, diagnostics["Q_crit_mean"])
            diagnostics["release_allowed_by_charging_lut"] = release_allowed.astype(np.float64)
            if _use_charging_lut_release_gate(source, beach):
                j_emit *= release_allowed
    if beach_result.velocity_samples.size and (("speed" not in launch) or speed <= 0.0):
        velocity = _velocity_distribution_from_samples(
            beach_result.velocity_samples,
            weights=beach_result.sample_weight,
            default=speed,
        )

    kernel = ReleaseKernel.from_arrays(
        face_id=face_id,
        size_bin=size_bin,
        j_emit=j_emit,
        source_weight=source_weight,
        launch_height=launch_height,
        radius=radii,
        radius_edges=radius_edges,
        radius_sampling=radius_sampling,
        velocity=velocity,
        direction=direction,
        charge=charge_distribution,
        diagnostics=diagnostics,
    )
    kernel.write(output_path)


def _beach_diagnostics(
    beach_path: Optional[str],
    config: dict[str, object],
    *,
    radii: np.ndarray,
    nface: int,
    launch_height: np.ndarray,
    adhesion_model: AdhesionModel,
    dust_density: float,
    energy_partition: float,
    peeling_config: dict[str, object],
    energy_config: dict[str, object],
    overcharge_config: dict[str, object],
    monte_carlo_config: dict[str, object],
) -> BeachReleaseDiagnostics:
    if beach_path is None:
        return BeachReleaseDiagnostics(diagnostics={}, velocity_samples=np.asarray([], dtype=np.float64))
    history = BeachChargeHistory.read(beach_path)
    object_id = config.get("target_object_id")
    object_name = config.get("target_object_name")
    return beach_release_diagnostics(
        history,
        radii=radii,
        nface=nface,
        launch_height=launch_height,
        adhesion_model=adhesion_model,
        dust_density=dust_density,
        object_id=None if object_id is None else int(object_id),
        object_name=None if object_name is None else str(object_name),
        z_sweep_points=int(config.get("z_sweep_points", 32)),
        energy_partition=energy_partition,
        peeling_config=peeling_config,
        energy_config=energy_config,
        overcharge_config=overcharge_config,
        monte_carlo_config=monte_carlo_config,
    )


def _use_beach_charging_time(
    source: dict[str, object],
    beach_result: BeachReleaseDiagnostics,
    nsize: int,
) -> bool:
    enabled = _as_bool(source.get("use_beach_charging_time", True))
    rate = np.asarray(beach_result.emission_rate_by_size, dtype=np.float64)
    return enabled and rate.shape == (int(nsize),) and np.any(rate > 0.0)


def _use_charging_lut_release_gate(source: dict[str, object], beach: dict[str, object]) -> bool:
    value = source.get("use_charging_lut_release_gate", beach.get("use_charging_lut_release_gate", False))
    return _as_bool(value)


def _release_equilibrium_charge(
    field: FieldSnapshot,
    charging_lut_path: str,
    face_id: np.ndarray,
    radii: np.ndarray,
    size_bin: np.ndarray,
) -> np.ndarray:
    lut = ChargingLUT.read(charging_lut_path)
    model = EquilibriumChargingModel(lut=lut, field=field, use_photoemission=False)
    q_eq = np.zeros((face_id.size, size_bin.size), dtype=np.float64)
    for face_slot, face in enumerate(face_id):
        position = field.surface.face_center[int(face)]
        for size_slot, size in enumerate(size_bin):
            q_eq[face_slot, size_slot], _ = model.charge_at(
                position,
                float(radii[size_slot]),
                size_bin=int(size),
                source_face=int(face),
            )
    return q_eq


def _release_allowed_by_charging(q_eq: np.ndarray, q_crit: object) -> np.ndarray:
    critical = np.asarray(q_crit, dtype=np.float64)
    if critical.shape != q_eq.shape:
        raise ValueError("Q_crit_mean must have the same shape as release Q_eq")
    return np.isfinite(critical) & (q_eq > critical)


def _as_bool(value: object) -> bool:
    if isinstance(value, str):
        return value.strip().lower() not in {"0", "false", "no", "off"}
    return bool(value)


def _velocity_distribution_from_samples(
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


def _scalar_distribution_from_launch(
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


def _direction_distribution_from_launch(launch: dict[str, object]) -> DistributionSpec:
    representation = str(launch.get("direction_distribution", launch.get("direction", "surface_normal")))
    if representation == "surface_normal":
        return DistributionSpec(representation="surface_normal", values={}, attrs={})
    if representation == "cone":
        theta = _angle_radians(
            launch,
            "direction_theta_rms",
            "direction_theta_rms_deg",
            "cone_theta_rms",
            "cone_theta_rms_deg",
            default=0.0,
        )
        return DistributionSpec(representation="cone", values={}, attrs={"theta_rms": theta})
    if representation == "histogram":
        theta_edges = _angle_array(
            launch,
            "theta_bin_edges",
            "theta_bin_edges_deg",
        )
        phi_edges = _angle_array(
            launch,
            "phi_bin_edges",
            "phi_bin_edges_deg",
        )
        if "direction_pdf" in launch:
            pdf = np.asarray(launch["direction_pdf"], dtype=np.float64)
        else:
            pdf = np.asarray(launch["pdf"], dtype=np.float64)
        return DistributionSpec(
            representation="histogram",
            values={
                "theta_bin_edges": theta_edges,
                "phi_bin_edges": phi_edges,
                "pdf": pdf,
            },
            attrs={},
        )
    raise ValueError(f"unsupported launch direction_distribution: {representation}")


def _angle_radians(section: dict[str, object], rad_key: str, deg_key: str, *aliases: str, default: float) -> float:
    if rad_key in section:
        return float(section[rad_key])
    if deg_key in section:
        return float(np.deg2rad(float(section[deg_key])))
    for key in aliases:
        if key.endswith("_deg") and key in section:
            return float(np.deg2rad(float(section[key])))
        if key in section:
            return float(section[key])
    return float(default)


def _angle_array(section: dict[str, object], rad_key: str, deg_key: str) -> np.ndarray:
    if rad_key in section:
        return np.asarray(section[rad_key], dtype=np.float64)
    if deg_key in section:
        return np.deg2rad(np.asarray(section[deg_key], dtype=np.float64))
    raise ValueError(f"launch direction histogram requires {rad_key} or {deg_key}")


def main(args: Any) -> int:
    build_simple_release_kernel(
        field_path=args.field,
        config_path=args.config,
        output_path=args.output,
        beach_path=args.beach,
        charging_lut_path=args.charging_lut,
    )
    print(f"wrote {args.output}")
    return 0


__all__ = ["build_simple_release_kernel", "main"]
