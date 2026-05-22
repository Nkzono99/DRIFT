from __future__ import annotations

from dataclasses import dataclass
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
from drift.io.release_kernel import DistributionSpec, ReleaseKernels
from drift.prepare.csv_table import read_csv_rows
from drift.release.adhesion import AdhesionModel, adhesion_diagnostics
from drift.release.beach import BeachReleaseDiagnostics, beach_release_diagnostics
from drift.release.stochastic import weighted_histogram_distribution


@dataclass(frozen=True)
class _ReleaseSourceGeometry:
    face_id: np.ndarray
    source_position: np.ndarray
    source_normal: np.ndarray
    source_area: np.ndarray


@dataclass(frozen=True)
class _ReleaseAssignment:
    representative_id: np.ndarray
    representative_face: np.ndarray
    face_id: np.ndarray
    assignment_representative_id: np.ndarray
    rank: np.ndarray
    weight: np.ndarray
    distance: np.ndarray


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
    source_geometry = _release_source_geometry(field, source_geometry_config)
    face_id = source_geometry.face_id
    j0 = float(source.get("flux", 1.0))
    j_emit = np.full((face_id.size, size_bin.size), j0, dtype=np.float64)
    source_weight = np.ones_like(j_emit)
    launch_height_factor = float(beach.get("launch_height_factor", 10.0))
    launch_height = np.tile((launch_height_factor * radii)[None, :], (face_id.size, 1))
    speed = float(launch.get("speed", 0.0))
    charge = float(launch.get("charge", 0.0))
    adhesion_model = AdhesionModel.from_config(adhesion)
    diagnostics = adhesion_diagnostics(adhesion_model, radii, face_id.size)
    velocity = _scalar_distribution_from_launch(launch, prefix="speed", default=speed)
    charge_distribution = _scalar_distribution_from_launch(launch, prefix="charge", default=charge)
    direction = _launch_direction_from_config(launch)
    beach_results = _build_beach_release_results(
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
        else BeachReleaseDiagnostics(diagnostics={}, velocity_samples=np.asarray([], dtype=np.float64))
    )
    diagnostics.update(beach_result.diagnostics)
    assignment = _read_assignment(assignment_path, face_id)
    if _use_any_beach_charging_time(source, beach_results, size_bin.size):
        j_emit *= _face_emission_rate_from_assignments(
            assignment,
            beach_results,
            face_id=face_id,
            nsize=size_bin.size,
        )
    if charging_lut_path is not None:
        q_eq_release = _release_equilibrium_charge(field, charging_lut_path, face_id, radii, size_bin)
        diagnostics["Q_eq_release"] = q_eq_release
        if "Q_crit_mean" in diagnostics:
            release_allowed = _release_allowed_by_charging(q_eq_release, diagnostics["Q_crit_mean"])
            diagnostics["release_allowed_by_charging_lut"] = release_allowed.astype(np.float64)
            if _use_charging_lut_release_gate(source):
                j_emit *= release_allowed
    use_beach_velocity_samples = (
        beach_result.velocity_samples.size
        and not _has_explicit_scalar_distribution(launch, "speed")
        and (("speed" not in launch) or speed <= 0.0)
    )
    if use_beach_velocity_samples:
        velocity = _velocity_distribution_from_samples(
            beach_result.velocity_samples,
            weights=beach_result.sample_weight,
            default=speed,
        )
    representative_velocity = _representative_velocity_values(
        assignment.representative_id,
        beach_results,
        fallback=velocity,
        nsize=size_bin.size,
        use_beach_samples=use_beach_velocity_samples,
    )
    representative_charge = _representative_charge_values(
        assignment.representative_id,
        assignment.representative_face,
        beach_results,
        fallback=charge_distribution,
        nsize=size_bin.size,
        use_beach_q_crit=_use_beach_q_crit_charge(launch),
    )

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
        representative_id=assignment.representative_id,
        representative_face_id=assignment.representative_face,
        representative_velocity=representative_velocity,
        representative_charge=representative_charge,
        assignment_face_id=assignment.face_id,
        assignment_representative_id=assignment.assignment_representative_id,
        assignment_rank=assignment.rank,
        assignment_weight=assignment.weight,
        assignment_distance=assignment.distance,
        diagnostics=diagnostics,
    )
    kernel.write(output_path)


ASSIGNMENT_COLUMNS = ("face_id", "case_id", "representative_face", "rank", "distance", "weight")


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
    beach_paths = _expand_beach_paths(beach_path, require=require_beach)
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


def _read_assignment(assignment_path: Optional[str], face_id: np.ndarray) -> _ReleaseAssignment:
    if assignment_path is None:
        return _ReleaseAssignment(
            representative_id=np.asarray([0], dtype=np.int64),
            representative_face=np.asarray([int(face_id[0]) if face_id.size else 0], dtype=np.int64),
            face_id=np.asarray(face_id, dtype=np.int64),
            assignment_representative_id=np.zeros(face_id.size, dtype=np.int64),
            rank=np.zeros(face_id.size, dtype=np.int64),
            weight=np.ones(face_id.size, dtype=np.float64),
            distance=np.zeros(face_id.size, dtype=np.float64),
        )
    if not Path(assignment_path).exists():
        raise FileNotFoundError(f"release kernel assignment CSV not found: {assignment_path}")
    rows = read_csv_rows(
        assignment_path,
        label="release kernel assignment CSV",
        required=ASSIGNMENT_COLUMNS,
        allowed=ASSIGNMENT_COLUMNS,
    )
    all_rows = list(rows)
    selected_faces = {int(face) for face in face_id}
    rows = [
        row
        for row in rows
        if int(float(row["face_id"])) in selected_faces
    ]
    if not rows:
        raise ValueError("release kernel assignment CSV has no rows for selected source faces")
    case_ids = np.asarray([int(float(row["case_id"])) for row in rows], dtype=np.int64)
    representative_faces_by_case: dict[int, int] = {}
    for row in all_rows:
        case_id = int(float(row["case_id"]))
        representative_faces_by_case.setdefault(int(case_id), int(float(row["representative_face"])))
    representative_ids = np.asarray(sorted(representative_faces_by_case), dtype=np.int64)
    representative_faces = np.asarray(
        [representative_faces_by_case[int(case_id)] for case_id in representative_ids],
        dtype=np.int64,
    )
    return _ReleaseAssignment(
        representative_id=representative_ids,
        representative_face=representative_faces,
        face_id=np.asarray([int(float(row["face_id"])) for row in rows], dtype=np.int64),
        assignment_representative_id=case_ids,
        rank=np.asarray([int(float(row.get("rank", 0))) for row in rows], dtype=np.int64),
        weight=np.asarray([float(row.get("weight", 1.0)) for row in rows], dtype=np.float64),
        distance=np.asarray([float(row.get("distance", 0.0)) for row in rows], dtype=np.float64),
    )


def _expand_beach_paths(beach_path: Optional[object], *, require: bool = False) -> list[str]:
    if beach_path is None:
        if require:
            raise ValueError("BEACH charge history is required")
        return []
    if isinstance(beach_path, (list, tuple)):
        paths = [str(path) for path in beach_path]
        if require and not paths:
            raise ValueError("BEACH charge history is required")
        return paths
    path = Path(str(beach_path))
    case_dirs = sorted(path.glob("case_*")) if path.is_dir() else []
    if case_dirs:
        histories = [case_dir / "beach_charge_history.h5" for case_dir in case_dirs]
        candidates = [history for history in histories if history.exists()]
        if not candidates:
            raise ValueError(f"BEACH work directory contains no beach_charge_history.h5 files: {path}")
        return [str(candidate) for candidate in candidates]
    if path.is_dir():
        raise ValueError(f"BEACH path must be a beach_charge_history.h5 file or case_* work directory: {path}")
    return [str(path)]


def _release_source_geometry(field: FieldSnapshot, config: dict[str, object]) -> _ReleaseSourceGeometry:
    surface = field.surface
    method = str(config.get("method", "area_stratified"))
    max_sources = int(config.get("max_sources", 8192))
    if method != "area_stratified":
        raise ValueError("source_geometry.method must be 'area_stratified'")
    if max_sources <= 0:
        raise ValueError("source_geometry.max_sources must be positive")
    if surface.nfaces <= max_sources:
        source_face = np.arange(surface.nfaces, dtype=np.int64)
        source_area = np.asarray(surface.face_area, dtype=np.float64)
    else:
        source_face, source_area = _area_stratified_source_faces(surface.face_area, max_sources)
    return _ReleaseSourceGeometry(
        face_id=np.ascontiguousarray(source_face, dtype=np.int64),
        source_position=np.ascontiguousarray(surface.face_center[source_face], dtype=np.float64),
        source_normal=np.ascontiguousarray(surface.face_normal[source_face], dtype=np.float64),
        source_area=np.ascontiguousarray(source_area, dtype=np.float64),
    )


def _area_stratified_source_faces(face_area: np.ndarray, max_sources: int) -> tuple[np.ndarray, np.ndarray]:
    nface = int(np.asarray(face_area).size)
    if nface == 0:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.float64)
    requested = max(1, min(int(max_sources), nface))
    area = np.maximum(np.asarray(face_area, dtype=np.float64), 0.0)
    total_area = float(np.sum(area))
    if total_area <= 0.0:
        selected = np.linspace(0, nface - 1, requested, dtype=np.int64)
        return selected, np.zeros(selected.size, dtype=np.float64)

    cumulative = np.cumsum(area)
    represented = np.full(requested, total_area / float(requested), dtype=np.float64)
    target = (np.arange(requested, dtype=np.float64) + 0.5) * represented
    selected = np.searchsorted(cumulative, target, side="left")
    selected = np.minimum(selected, nface - 1).astype(np.int64, copy=False)

    unique, inverse = np.unique(selected, return_inverse=True)
    source_area = np.zeros(unique.size, dtype=np.float64)
    np.add.at(source_area, inverse, represented)
    return unique.astype(np.int64, copy=False), source_area


def _use_any_beach_charging_time(
    source: dict[str, object],
    beach_results: list[BeachReleaseDiagnostics],
    nsize: int,
) -> bool:
    return any(_use_beach_charging_time(source, result, nsize) for result in beach_results)


def _face_emission_rate_from_assignments(
    assignment: _ReleaseAssignment,
    beach_results: list[BeachReleaseDiagnostics],
    *,
    face_id: np.ndarray,
    nsize: int,
) -> np.ndarray:
    nface = int(face_id.size)
    if not beach_results:
        return np.ones((nface, nsize), dtype=np.float64)
    face_slot = {int(face): slot for slot, face in enumerate(face_id)}
    by_rep = {
        int(rep): result
        for rep, result in zip(assignment.representative_id, beach_results)
    }
    rate = np.zeros((nface, nsize), dtype=np.float64)
    weight_sum = np.zeros(nface, dtype=np.float64)
    for face, rep, weight in zip(
        assignment.face_id,
        assignment.assignment_representative_id,
        assignment.weight,
    ):
        result = by_rep.get(int(rep), beach_results[0])
        emission = np.asarray(result.emission_rate_by_size, dtype=np.float64)
        if emission.shape != (nsize,):
            emission = np.ones(nsize, dtype=np.float64)
        if int(face) in face_slot:
            face_index = face_slot[int(face)]
            w = max(float(weight), 0.0)
            rate[face_index] += w * emission
            weight_sum[face_index] += w
    valid = weight_sum > 0.0
    rate[valid] /= weight_sum[valid, None]
    fallback = np.asarray(beach_results[0].emission_rate_by_size, dtype=np.float64)
    if fallback.shape != (nsize,):
        fallback = np.ones(nsize, dtype=np.float64)
    rate[~valid] = fallback
    return rate


def _build_beach_release_results(
    beach_paths: list[str],
    beach_config: dict[str, object],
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
) -> list[BeachReleaseDiagnostics]:
    return [
        _beach_diagnostics(
            path,
            beach_config,
            radii=radii,
            nface=nface,
            launch_height=launch_height,
            adhesion_model=adhesion_model,
            dust_density=dust_density,
            energy_partition=energy_partition,
            peeling_config=peeling_config,
            energy_config=energy_config,
            overcharge_config=overcharge_config,
            monte_carlo_config=monte_carlo_config,
        )
        for path in beach_paths
    ]


def _representative_velocity_values(
    representative_ids: np.ndarray,
    beach_results: list[BeachReleaseDiagnostics],
    *,
    fallback: DistributionSpec,
    nsize: int,
    use_beach_samples: bool,
) -> np.ndarray:
    if not use_beach_samples or not beach_results:
        return _representative_values_from_distribution(
            fallback,
            count=representative_ids.size,
            nsize=nsize,
            positive=True,
        )
    values = np.zeros((representative_ids.size, nsize), dtype=np.float64)
    fallback_values = _representative_values_from_distribution(
        fallback,
        count=1,
        nsize=nsize,
        positive=True,
    )[0]
    for slot in range(representative_ids.size):
        result = beach_results[min(slot, len(beach_results) - 1)]
        samples = np.asarray(result.velocity_samples, dtype=np.float64)
        weights = np.asarray(result.sample_weight, dtype=np.float64)
        if samples.ndim == 2 and samples.shape[1] == nsize and np.any(samples > 0.0):
            if weights.shape == samples.shape:
                numerator = np.sum(samples * weights, axis=0)
                denominator = np.sum(weights, axis=0)
                values[slot] = np.divide(
                    numerator,
                    denominator,
                    out=np.zeros(nsize, dtype=np.float64),
                    where=denominator > 0.0,
                )
            else:
                values[slot] = np.mean(samples, axis=0)
        else:
            values[slot] = fallback_values
    return values


def _representative_charge_values(
    representative_ids: np.ndarray,
    representative_faces: np.ndarray,
    beach_results: list[BeachReleaseDiagnostics],
    *,
    fallback: DistributionSpec,
    nsize: int,
    use_beach_q_crit: bool,
) -> np.ndarray:
    fallback_values = _representative_values_from_distribution(
        fallback,
        count=max(1, representative_ids.size),
        nsize=nsize,
        positive=False,
    )
    if not use_beach_q_crit or not beach_results:
        return fallback_values[: representative_ids.size]

    values = fallback_values[: representative_ids.size].copy()
    for slot, face in enumerate(representative_faces):
        result = beach_results[min(slot, len(beach_results) - 1)]
        q_crit = np.asarray(result.diagnostics.get("Q_crit_mean", []), dtype=np.float64)
        if q_crit.ndim == 2 and q_crit.shape[1] == nsize and q_crit.shape[0] > 0:
            face_slot = int(face)
            if not 0 <= face_slot < q_crit.shape[0]:
                face_slot = 0
            candidate = q_crit[face_slot]
        elif q_crit.ndim == 1 and q_crit.shape[0] == nsize:
            candidate = q_crit
        else:
            continue
        finite = np.isfinite(candidate)
        values[slot, finite] = candidate[finite]
    return values


def _representative_values_from_distribution(
    spec: DistributionSpec,
    *,
    count: int,
    nsize: int,
    positive: bool,
) -> np.ndarray:
    value = spec.scalar_mean(positive=positive)
    return np.full((int(count), int(nsize)), value, dtype=np.float64)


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


def _use_charging_lut_release_gate(source: dict[str, object]) -> bool:
    return _as_bool(source.get("use_charging_lut_release_gate", False))


def _use_beach_q_crit_charge(launch: dict[str, object]) -> bool:
    return _as_bool(launch.get("use_beach_q_crit_charge", True))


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


def _has_explicit_scalar_distribution(launch: dict[str, object], prefix: str) -> bool:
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


def _launch_direction_from_config(launch: dict[str, object]) -> DistributionSpec:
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
            raise ValueError("launch direction histogram requires direction_theta_bin_edges and direction_phi_bin_edges")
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


__all__ = ["build_simple_release_kernel"]
