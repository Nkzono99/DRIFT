from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

import numpy as np
import h5py

from drift.charging.equilibrium import EquilibriumChargingModel
from drift.config import load_toml as _load_toml
from drift.config import section as _section
from drift.io.charging_lut import ChargingLUT, EPSILON_0
from drift.io.field_snapshot import FieldSnapshot
from drift.io.hdf5_schema import (
    validate_beach_charge_history_schema,
    validate_charging_lut_schema,
    validate_field_snapshot_schema,
)
from drift.io.release_launch_model import LaunchModelTable
from drift.io.release_kernel import ReleaseKernels
from drift.release.adhesion import AdhesionModel, adhesion_diagnostics

from .assignment import ReleaseAssignment, read_release_assignment
from .beach_results import build_beach_release_results
from .beach_results import empty_beach_release_diagnostics
from .beach_results import expand_beach_paths
from .beach_results import face_emission_rate_from_assignments
from .beach_results import representative_charge_values
from .beach_results import representative_velocity_values
from .beach_results import use_any_beach_charging_time
from .beach_results import use_beach_q_crit_charge
from .distributions import has_explicit_scalar_distribution
from .distributions import launch_direction_from_config
from .distributions import scalar_distribution_from_launch
from .distributions import velocity_distribution_from_samples
from .source_geometry import release_source_geometry

@dataclass(frozen=True)
class _ReleaseKernelInputs:
    config: dict[str, Any]
    field: FieldSnapshot
    beach_paths: list[str]


def build_simple_release_kernel(
    *,
    field_path: str,
    config_path: str,
    output_path: str,
    beach_path: Optional[str] = None,
    charging_lut_path: Optional[str] = None,
    assignment_path: Optional[str] = None,
    require_beach: bool = False,
) -> None:
    inputs = _load_release_kernel_inputs(
        field_path=field_path,
        config_path=config_path,
        beach_path=beach_path,
        charging_lut_path=charging_lut_path,
        assignment_path=assignment_path,
        require_beach=require_beach,
    )
    config = inputs.config
    field = inputs.field

    source = _section(config, "source")
    source_geometry_config = _section(config, "source_geometry")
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
    source_geometry = release_source_geometry(field, source_geometry_config)
    face_id = source_geometry.face_id
    j0 = float(source.get("flux", 1.0))
    j_emit = np.full((face_id.size, size_bin.size), j0, dtype=np.float64)
    source_weight = np.ones_like(j_emit)
    launch_height_factor = float(beach.get("launch_height_factor", 10.0))
    launch_height = np.tile((launch_height_factor * radii)[None, :], (face_id.size, 1))
    speed = float(launch.get("speed", 0.0))
    charge = float(launch.get("charge", 0.0))
    charge_model = _charge_model(launch)
    if charge_model == "surface_equilibrium" and charging_lut_path is None:
        raise ValueError("surface_equilibrium charge_model requires --charging-lut (surface LUT)")
    rate_factor = _source_rate_factor(source, field, face_id)
    if inputs.beach_paths and str(source.get("rate_model", "uniform")) != "uniform":
        raise ValueError("source rate_model other than uniform is supported only for model-only release")
    j_emit *= rate_factor[:, None]
    adhesion_model = AdhesionModel.from_config(adhesion)
    diagnostics = adhesion_diagnostics(adhesion_model, radii, face_id.size)
    velocity = scalar_distribution_from_launch(launch, prefix="speed", default=speed)
    charge_distribution = scalar_distribution_from_launch(
        launch if charge_model != "fixed" else {"charge": charge}, prefix="charge", default=charge)
    direction = launch_direction_from_config(launch)
    launch_model_id, launch_models = LaunchModelTable.from_config(
        launch,
        surface=field.surface,
        face_id=face_id,
        legacy_speed=speed,
    )
    beach_results = build_beach_release_results(
        inputs.beach_paths,
        beach,
        radii=radii,
        nface=face_id.size,
        launch_height=launch_height,
        adhesion_model=adhesion_model,
        dust_density=float(dust.get("density", 3000.0)),
        energy_partition=float(energy.get("mean", 1.0)),
        peeling_config=peeling,
        energy_config=energy,
        overcharge_config=overcharge,
        monte_carlo_config=monte_carlo,
    )
    beach_result = (
        beach_results[0]
        if beach_results
        else empty_beach_release_diagnostics()
    )
    diagnostics.update(beach_result.diagnostics)
    assignment = read_release_assignment(assignment_path, face_id)
    if charge_model == "surface_equilibrium":
        # Each source face needs its own equilibrium, independent of BEACH representatives.
        assignment = ReleaseAssignment(face_id.copy(), face_id.copy(), face_id.copy(), face_id.copy(),
                                       np.zeros(face_id.size, dtype=np.int64), np.ones(face_id.size), np.zeros(face_id.size))
    if use_any_beach_charging_time(source, beach_results, size_bin.size):
        j_emit *= face_emission_rate_from_assignments(
            assignment,
            beach_results,
            face_id=face_id,
            nsize=size_bin.size,
        )
    if charging_lut_path is not None:
        use_release_gate = _use_charging_lut_release_gate(source)
        q_eq_release = _release_equilibrium_charge(
            field, charging_lut_path, face_id, radii, size_bin,
            require_surface=charge_model == "surface_equilibrium" or use_release_gate,
        )
        diagnostics["Q_eq_release"] = q_eq_release
        if "Q_crit_mean" in diagnostics:
            release_allowed = _release_allowed_by_charging(q_eq_release, diagnostics["Q_crit_mean"])
            diagnostics["release_allowed_by_charging_lut"] = release_allowed.astype(np.float64)
            if use_release_gate:
                j_emit *= release_allowed
    use_beach_velocity_samples = (
        beach_result.velocity_samples.size
        and not has_explicit_scalar_distribution(launch, "speed")
        and (("speed" not in launch) or speed <= 0.0)
    )
    if use_beach_velocity_samples:
        velocity = velocity_distribution_from_samples(
            beach_result.velocity_samples,
            weights=beach_result.sample_weight,
            default=speed,
        )
    representative_velocity = representative_velocity_values(
        assignment.representative_id,
        beach_results,
        fallback=velocity,
        nsize=size_bin.size,
        use_beach_samples=use_beach_velocity_samples,
    )
    representative_charge = representative_charge_values(
        assignment.representative_id,
        assignment.representative_face,
        beach_results,
        fallback=charge_distribution,
        nsize=size_bin.size,
        use_beach_q_crit=charge_model == "beach_q_crit",
    )

    surface_potential = None
    if charge_model == "surface_equilibrium":
        representative_charge = q_eq_release
        surface_potential = q_eq_release / (4.0 * np.pi * EPSILON_0 * radii[None, :])

    kernel = ReleaseKernels.from_arrays(
        face_id=face_id,
        source_position=source_geometry.source_position,
        source_normal=source_geometry.source_normal,
        source_area=source_geometry.source_area,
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
        launch_model_id=launch_model_id,
        launch_models=launch_models,
        representative_id=assignment.representative_id,
        representative_face_id=assignment.representative_face,
        representative_velocity=representative_velocity,
        representative_charge=representative_charge,
        representative_surface_potential=surface_potential,
        assignment_face_id=assignment.face_id,
        assignment_representative_id=assignment.assignment_representative_id,
        assignment_rank=assignment.rank,
        assignment_weight=assignment.weight,
        assignment_distance=assignment.distance,
        diagnostics=diagnostics,
    )
    kernel.write(output_path)


def _load_release_kernel_inputs(
    *,
    field_path: str,
    config_path: str,
    beach_path: Optional[str],
    charging_lut_path: Optional[str],
    assignment_path: Optional[str],
    require_beach: bool,
) -> _ReleaseKernelInputs:
    config = _load_toml(config_path)
    validate_field_snapshot_schema(field_path)
    beach_paths = expand_beach_paths(beach_path, require=require_beach)
    for path in beach_paths:
        validate_beach_charge_history_schema(path)
    if len(beach_paths) > 1 and (assignment_path is None or not Path(assignment_path).exists()):
        raise ValueError("multiple BEACH histories require release_kernel_assignment.csv")
    if charging_lut_path is not None:
        validate_charging_lut_schema(charging_lut_path)
    field = FieldSnapshot.read(field_path)
    if field.surface.nfaces == 0:
        raise ValueError("field_snapshot surface is required to build a release kernel")
    return _ReleaseKernelInputs(config=config, field=field, beach_paths=beach_paths)


def _use_charging_lut_release_gate(source: dict[str, object]) -> bool:
    return _as_bool(source.get("use_charging_lut_release_gate", False))


def _release_equilibrium_charge(
    field: FieldSnapshot,
    charging_lut_path: str,
    face_id: np.ndarray,
    radii: np.ndarray,
    size_bin: np.ndarray,
    *, require_surface: bool = False,
) -> np.ndarray:
    lut = ChargingLUT.read(charging_lut_path)
    with h5py.File(charging_lut_path, "r") as handle:
        target = handle.attrs.get("target_kind")
    if require_surface and target in {"grid", b"grid"}:
        raise ValueError("release charging requires a surface charging LUT, not a grid LUT")
    legacy_surface = target is None and lut.node_count == field.surface.nfaces
    if require_surface or target in {"surface", b"surface"} or legacy_surface:
        if lut.node_count != field.surface.nfaces:
            raise ValueError("surface charging LUT node count must match the field surface face count")
        return np.asarray([
            [lut.equilibrium_charge(int(face), float(radius), size_bin=int(size))[0]
             for radius, size in zip(radii, size_bin)]
            for face in face_id
        ])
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


def _charge_model(launch: dict) -> str:
    explicit = launch.get("charge_model")
    model = explicit if explicit is not None else (
        "beach_q_crit" if use_beach_q_crit_charge(launch) else
        "distribution" if has_explicit_scalar_distribution(launch, "charge") else "fixed")
    if model not in {"fixed", "distribution", "beach_q_crit", "surface_equilibrium"}:
        raise ValueError("launch charge_model must be fixed, distribution, beach_q_crit, or surface_equilibrium")
    return model


def _source_rate_factor(source: dict, field: FieldSnapshot, faces: np.ndarray) -> np.ndarray:
    model = source.get("rate_model", "uniform")
    if model == "uniform":
        return np.ones(faces.size)
    if model == "illuminated":
        return (field.surface.illumination_flag[faces] == 1).astype(float)
    if model == "gaussian_xy":
        center = np.asarray(source.get("center_xy"), dtype=float)
        sigma = np.asarray(source.get("sigma_xy"), dtype=float)
        if center.shape != (2,) or not np.isfinite(center).all():
            raise ValueError("gaussian_xy requires two finite center_xy coordinates in metres")
        if sigma.shape != (2,) or not np.isfinite(sigma).all() or np.any(sigma <= 0):
            raise ValueError("gaussian_xy requires two finite positive sigma_xy widths in metres")
        delta = (field.surface.face_center[faces, :2] - center) / sigma
        return np.exp(-0.5 * np.sum(delta**2, axis=1))
    if model == "cos_incidence":
        angles = field.surface.solar_incidence_angle[faces]
        if np.any(~np.isfinite(angles)):
            raise ValueError("cos_incidence rate_model requires finite solar incidence angles")
        return np.maximum(np.cos(angles), 0.0)
    raise ValueError("source rate_model must be uniform, cos_incidence, illuminated, or gaussian_xy")


__all__ = ["build_simple_release_kernel"]
