from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np
from typing import Any, Optional

from drift.io.beach_history import BeachChargeHistory
from drift.launch.adhesion import AdhesionModel
from drift.launch.stochastic_velocity import propagate_release_uncertainty


EPSILON_0 = 8.8541878128e-12
MOON_GRAVITY = 1.62
_TRAPEZOID = getattr(np, "trapezoid", None)
if _TRAPEZOID is None:
    _TRAPEZOID = np.trapz


def target_charge(
    history: BeachChargeHistory,
    *,
    object_id: Optional[int] = None,
    object_name: Optional[str] = None,
) -> tuple[np.ndarray, np.ndarray]:
    return history.time, history.target_charge(object_id=object_id, object_name=object_name)


@dataclass(frozen=True)
class BeachReleaseDiagnostics:
    diagnostics: dict[str, np.ndarray]
    velocity_samples: np.ndarray
    sample_weight: np.ndarray = field(default_factory=lambda: np.asarray([], dtype=np.float64))
    emission_rate_by_size: np.ndarray = field(default_factory=lambda: np.asarray([], dtype=np.float64))


def beach_release_diagnostics(
    history: BeachChargeHistory,
    *,
    radii: np.ndarray,
    nface: int,
    launch_height: np.ndarray,
    adhesion_model: AdhesionModel,
    dust_density: float = 3000.0,
    object_id: Optional[int] = None,
    object_name: Optional[str] = None,
    z_sweep_points: int = 32,
    gravity: float = MOON_GRAVITY,
    energy_partition: float = 1.0,
    peeling_config: Optional[dict[str, Any]] = None,
    energy_config: Optional[dict[str, Any]] = None,
    overcharge_config: Optional[dict[str, Any]] = None,
    monte_carlo_config: Optional[dict[str, Any]] = None,
) -> BeachReleaseDiagnostics:
    radius = np.asarray(radii, dtype=np.float64)
    q_target = history.target_charge(object_id=object_id, object_name=object_name)
    mask = _target_mask(history, object_id, object_name)
    center, normal = _target_center_normal(history, mask)
    z_h = _launch_height_by_size(launch_height, radius)
    w_elec = _electrostatic_work(history, mask, q_target, center, normal, z_h, int(z_sweep_points))
    w_adh = adhesion_model.adhesion_work(radius)
    mass = (4.0 / 3.0) * np.pi * radius**3 * float(dust_density)
    w_gravity = mass * float(gravity) * z_h
    barrier = w_adh + w_gravity
    q_crit, t_charge, launch_probability = _release_thresholds(history.time, q_target, w_elec, barrier)
    w_release = np.maximum(np.max(w_elec, axis=0) - barrier, 0.0)
    velocity_samples = _velocity_samples(w_elec, barrier, mass, float(energy_partition))
    sample_weight = np.ones_like(velocity_samples, dtype=np.float64)
    emission_rate_by_size = _charging_time_weight(history.time, t_charge)

    diagnostics = {
        "t": history.time,
        "Q_target": q_target,
        "W_elec_time": w_elec,
        "W_elec_mean": _tile_faces(np.max(w_elec, axis=0), nface),
        "W_barrier_mean": _tile_faces(barrier, nface),
        "W_gravity_mean": _tile_faces(w_gravity, nface),
        "W_release_mean": _tile_faces(w_release, nface),
        "Q_crit_mean": _tile_faces(q_crit, nface),
        "t_charge_mean": _tile_faces(t_charge, nface),
        "launch_probability": _tile_faces(launch_probability, nface),
        "J_emit_charging_weight": _tile_faces(emission_rate_by_size, nface),
        "release_margin": _tile_faces(np.max(w_elec, axis=0) - barrier, nface),
        "v0_mean": _tile_faces(
            np.divide(
                np.sum(velocity_samples, axis=0),
                np.count_nonzero(velocity_samples > 0.0, axis=0),
                out=np.zeros(radius.size, dtype=np.float64),
                where=np.count_nonzero(velocity_samples > 0.0, axis=0) > 0,
            ),
            nface,
        ),
    }
    mc = monte_carlo_config or {}
    n_samples = int(mc.get("n_samples", 0))
    if n_samples > 0:
        default_peel = float(adhesion_model.peel_factor)
        adhesion_work_for_mc = w_adh
        if peeling_config:
            adhesion_work_for_mc = w_adh / max(default_peel, np.finfo(np.float64).tiny)
        stochastic = propagate_release_uncertainty(
            time=history.time,
            q_target=q_target,
            w_elec=w_elec,
            adhesion_work=adhesion_work_for_mc,
            gravity_work=w_gravity,
            mass=mass,
            adhesion_sigma_ln=float(adhesion_model.sigma_ln),
            default_peel_factor=default_peel,
            peeling_config=peeling_config,
            energy_config=energy_config,
            overcharge_config=overcharge_config,
            n_samples=n_samples,
            seed=None if "seed" not in mc else int(mc["seed"]),
        )
        velocity_samples = stochastic.velocity_samples
        sample_weight = stochastic.sample_weight
        emission_rate_by_size = stochastic.emission_rate_by_size
        diagnostics.update(
            {
                "v0_samples": stochastic.velocity_samples,
                "release_sample_weight": stochastic.sample_weight,
                "t_charge_samples": stochastic.t_charge,
                "Q_crit_samples": stochastic.q_crit,
                "W_barrier_samples": stochastic.w_barrier,
                "W_release_samples": stochastic.w_release,
                "J_emit_charging_weight": _tile_faces(stochastic.emission_rate_by_size, nface),
                "launch_probability_mc": _tile_faces(stochastic.launch_probability_by_size, nface),
                "t_charge_mc_mean": _tile_faces(_weighted_mean(stochastic.t_charge, stochastic.sample_weight), nface),
                "Q_crit_mc_mean": _tile_faces(_weighted_mean(stochastic.q_crit, stochastic.sample_weight), nface),
                "W_barrier_mc_mean": _tile_faces(np.mean(stochastic.w_barrier, axis=0), nface),
                "W_release_mc_mean": _tile_faces(_weighted_mean(stochastic.w_release, stochastic.sample_weight), nface),
            }
        )
    return BeachReleaseDiagnostics(
        diagnostics=diagnostics,
        velocity_samples=velocity_samples,
        sample_weight=sample_weight,
        emission_rate_by_size=emission_rate_by_size,
    )


def _target_mask(
    history: BeachChargeHistory,
    object_id: Optional[int],
    object_name: Optional[str],
) -> np.ndarray:
    return history.target_mask(object_id=object_id, object_name=object_name)


def _element_connectivity(history: BeachChargeHistory) -> np.ndarray:
    conn = np.asarray(history.element_connectivity, dtype=np.int64).copy()
    if conn.size and np.min(conn) == 1 and np.max(conn) == history.node_position.shape[0]:
        conn -= 1
    return conn


def _element_centers_normals(history: BeachChargeHistory) -> tuple[np.ndarray, np.ndarray]:
    conn = _element_connectivity(history)
    vertices = np.asarray(history.node_position, dtype=np.float64)[conn]
    centers = np.mean(vertices, axis=1)
    normals = np.zeros_like(centers)
    if vertices.shape[1] >= 3:
        raw = np.cross(vertices[:, 1] - vertices[:, 0], vertices[:, 2] - vertices[:, 0])
        norm = np.linalg.norm(raw, axis=1)
        normals = np.divide(raw, norm[:, None], out=np.zeros_like(raw), where=norm[:, None] > 0.0)
    return centers, normals


def _target_center_normal(history: BeachChargeHistory, mask: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    centers, normals = _element_centers_normals(history)
    weights = np.asarray(history.element_area, dtype=np.float64)[mask]
    if not np.any(mask):
        raise ValueError("target object has no BEACH mesh elements")
    if float(np.sum(weights)) <= 0.0:
        weights = np.ones(np.count_nonzero(mask), dtype=np.float64)
    center = np.average(centers[mask], axis=0, weights=weights)
    normal = np.average(normals[mask], axis=0, weights=weights)
    norm = float(np.linalg.norm(normal))
    if norm <= 0.0:
        normal = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    else:
        normal = normal / norm
    return center, normal


def _launch_height_by_size(launch_height: np.ndarray, radius: np.ndarray) -> np.ndarray:
    height = np.asarray(launch_height, dtype=np.float64)
    if height.ndim == 2 and height.shape[1] == radius.size:
        return np.max(height, axis=0)
    if height.ndim == 1 and height.shape == radius.shape:
        return height
    return 10.0 * radius


def _electrostatic_work(
    history: BeachChargeHistory,
    target_mask: np.ndarray,
    q_target: np.ndarray,
    target_center: np.ndarray,
    normal: np.ndarray,
    z_h: np.ndarray,
    z_sweep_points: int,
) -> np.ndarray:
    centers, _ = _element_centers_normals(history)
    source_centers = centers[~target_mask]
    source_charge = history.q_mesh[:, ~target_mask]
    zeta = np.linspace(0.0, 1.0, max(2, int(z_sweep_points)), dtype=np.float64)
    work = np.zeros((history.time.size, z_h.size), dtype=np.float64)
    if source_centers.size == 0:
        return work
    for isize, height in enumerate(z_h):
        z = zeta * float(height)
        force = np.zeros((history.time.size, z.size), dtype=np.float64)
        for iz, distance in enumerate(z):
            position = target_center + normal * distance
            electric_normal = _normal_electric_field(position, normal, source_centers, source_charge)
            force[:, iz] = q_target * electric_normal
        work[:, isize] = _TRAPEZOID(force, z, axis=1)
    return work


def _normal_electric_field(
    position: np.ndarray,
    normal: np.ndarray,
    source_centers: np.ndarray,
    source_charge: np.ndarray,
) -> np.ndarray:
    r = position[None, :] - source_centers
    distance = np.linalg.norm(r, axis=1)
    valid = distance > 0.0
    projection = np.zeros(source_centers.shape[0], dtype=np.float64)
    projection[valid] = np.dot(r[valid], normal) / distance[valid] ** 3
    return (1.0 / (4.0 * np.pi * EPSILON_0)) * np.sum(source_charge * projection[None, :], axis=1)


def _release_thresholds(
    time: np.ndarray,
    q_target: np.ndarray,
    w_elec: np.ndarray,
    barrier: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    q_crit = np.full(barrier.size, np.nan, dtype=np.float64)
    t_charge = np.full(barrier.size, np.nan, dtype=np.float64)
    launch_probability = np.zeros(barrier.size, dtype=np.float64)
    for isize, threshold in enumerate(barrier):
        margin = w_elec[:, isize] - threshold
        launch_probability[isize] = float(np.mean(margin >= 0.0))
        crossing = np.where(margin >= 0.0)[0]
        if crossing.size == 0:
            continue
        i = int(crossing[0])
        if i == 0:
            t_charge[isize] = float(time[0])
            q_crit[isize] = float(q_target[0])
            continue
        t_charge[isize] = _linear_crossing(time[i - 1], time[i], margin[i - 1], margin[i])
        q_crit[isize] = np.interp(t_charge[isize], time, q_target)
    return q_crit, t_charge, launch_probability


def _linear_crossing(x0: float, x1: float, y0: float, y1: float) -> float:
    if y1 == y0:
        return float(x1)
    return float(x0 - y0 * (x1 - x0) / (y1 - y0))


def _velocity_samples(w_elec: np.ndarray, barrier: np.ndarray, mass: np.ndarray, energy_partition: float) -> np.ndarray:
    kinetic = np.maximum(w_elec - barrier[None, :], 0.0) * max(0.0, float(energy_partition))
    return np.sqrt(np.divide(2.0 * kinetic, mass[None, :], out=np.zeros_like(kinetic), where=mass[None, :] > 0.0))


def _tile_faces(values: np.ndarray, nface: int) -> np.ndarray:
    return np.tile(np.asarray(values, dtype=np.float64)[None, :], (int(nface), 1))


def _weighted_mean(values: np.ndarray, weights: np.ndarray) -> np.ndarray:
    array = np.asarray(values, dtype=np.float64)
    weight = np.asarray(weights, dtype=np.float64)
    mask = np.isfinite(array) & np.isfinite(weight) & (weight > 0.0)
    numerator = np.sum(np.where(mask, array * weight, 0.0), axis=0)
    denominator = np.sum(np.where(mask, weight, 0.0), axis=0)
    return np.divide(
        numerator,
        denominator,
        out=np.full(array.shape[1], np.nan, dtype=np.float64),
        where=denominator > 0.0,
    )


def _charging_time_weight(time: np.ndarray, t_charge: np.ndarray) -> np.ndarray:
    charge_time = np.asarray(t_charge, dtype=np.float64)
    positive_time = np.asarray(time, dtype=np.float64)
    positive_time = positive_time[positive_time > 0.0]
    floor = float(np.min(positive_time)) if positive_time.size else 1.0
    valid = np.isfinite(charge_time)
    return np.divide(
        1.0,
        np.maximum(charge_time, floor),
        out=np.zeros_like(charge_time, dtype=np.float64),
        where=valid,
    )


__all__ = ["BeachReleaseDiagnostics", "beach_release_diagnostics", "target_charge"]
