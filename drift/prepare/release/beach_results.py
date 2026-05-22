from __future__ import annotations

from pathlib import Path
from typing import Optional

import numpy as np

from drift.io.beach_history import BeachChargeHistory
from drift.io.distribution_spec import DistributionSpec
from drift.prepare.release.assignment import ReleaseAssignment
from drift.release.adhesion import AdhesionModel
from drift.release.beach import BeachReleaseDiagnostics, beach_release_diagnostics


def empty_beach_release_diagnostics() -> BeachReleaseDiagnostics:
    return BeachReleaseDiagnostics(diagnostics={}, velocity_samples=np.asarray([], dtype=np.float64))


def expand_beach_paths(beach_path: Optional[object], *, require: bool = False) -> list[str]:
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


def use_any_beach_charging_time(
    source: dict[str, object],
    beach_results: list[BeachReleaseDiagnostics],
    nsize: int,
) -> bool:
    return any(_use_beach_charging_time(source, result, nsize) for result in beach_results)


def face_emission_rate_from_assignments(
    assignment: ReleaseAssignment,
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


def build_beach_release_results(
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


def representative_velocity_values(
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


def representative_charge_values(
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


def use_beach_q_crit_charge(launch: dict[str, object]) -> bool:
    return _as_bool(launch.get("use_beach_q_crit_charge", True))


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
        return empty_beach_release_diagnostics()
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


def _as_bool(value: object) -> bool:
    if isinstance(value, str):
        return value.strip().lower() not in {"0", "false", "no", "off"}
    return bool(value)


__all__ = [
    "build_beach_release_results",
    "empty_beach_release_diagnostics",
    "expand_beach_paths",
    "face_emission_rate_from_assignments",
    "representative_charge_values",
    "representative_velocity_values",
    "use_any_beach_charging_time",
    "use_beach_q_crit_charge",
]
