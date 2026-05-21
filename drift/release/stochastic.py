from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np


@dataclass(frozen=True)
class StochasticReleaseResult:
    velocity_samples: np.ndarray
    sample_weight: np.ndarray
    t_charge: np.ndarray
    q_crit: np.ndarray
    w_barrier: np.ndarray
    w_release: np.ndarray
    emission_rate_by_size: np.ndarray
    launch_probability_by_size: np.ndarray


def propagate_release_uncertainty(
    *,
    time: np.ndarray,
    q_target: np.ndarray,
    w_elec: np.ndarray,
    adhesion_work: np.ndarray,
    gravity_work: np.ndarray,
    mass: np.ndarray,
    adhesion_sigma_ln: float = 0.0,
    default_peel_factor: float = 1.0,
    peeling_config: dict[str, Any] | None = None,
    energy_config: dict[str, Any] | None = None,
    overcharge_config: dict[str, Any] | None = None,
    n_samples: int = 0,
    seed: int | None = None,
) -> StochasticReleaseResult:
    """Propagate unresolved BEACH release uncertainty into velocity samples."""

    t = np.asarray(time, dtype=np.float64)
    q = np.asarray(q_target, dtype=np.float64)
    work = np.asarray(w_elec, dtype=np.float64)
    w_adh = np.asarray(adhesion_work, dtype=np.float64)
    w_g = np.asarray(gravity_work, dtype=np.float64)
    particle_mass = np.asarray(mass, dtype=np.float64)
    nsample = max(0, int(n_samples))
    nsize = w_adh.size
    empty = np.empty((0, nsize), dtype=np.float64)
    if nsample <= 0:
        return StochasticReleaseResult(
            velocity_samples=empty,
            sample_weight=empty,
            t_charge=empty,
            q_crit=empty,
            w_barrier=empty,
            w_release=empty,
            emission_rate_by_size=np.zeros(nsize, dtype=np.float64),
            launch_probability_by_size=np.zeros(nsize, dtype=np.float64),
        )
    _validate_inputs(t, q, work, w_adh, w_g, particle_mass)

    rng = np.random.default_rng(seed)
    adhesion_factor = _lognormal_factor(rng, nsample, nsize, float(adhesion_sigma_ln))
    peel = _sample_unit_factor(
        rng,
        nsample,
        nsize,
        peeling_config,
        default=float(default_peel_factor),
    )
    eta_energy = _sample_unit_factor(
        rng,
        nsample,
        nsize,
        energy_config,
        default=float((energy_config or {}).get("mean", 1.0)),
    )
    f_over = _sample_unit_factor(
        rng,
        nsample,
        nsize,
        overcharge_config,
        default=float((overcharge_config or {}).get("f_over", 1.0)),
    )

    barrier = w_adh[None, :] * adhesion_factor * peel + w_g[None, :]
    t_charge = np.full((nsample, nsize), np.nan, dtype=np.float64)
    q_crit = np.full((nsample, nsize), np.nan, dtype=np.float64)
    w_release = np.zeros((nsample, nsize), dtype=np.float64)

    _propagate_crossings_by_size(t, q, work, barrier, f_over, t_charge, q_crit, w_release)

    positive_time = _minimum_positive_time(t)
    valid = np.isfinite(t_charge)
    sample_weight = np.zeros((nsample, nsize), dtype=np.float64)
    sample_weight[valid] = 1.0 / np.maximum(t_charge[valid], positive_time)
    kinetic = np.maximum(w_release, 0.0) * np.maximum(eta_energy, 0.0)
    velocity = np.sqrt(
        np.divide(
            2.0 * kinetic,
            particle_mass[None, :],
            out=np.zeros_like(kinetic),
            where=particle_mass[None, :] > 0.0,
        )
    )
    return StochasticReleaseResult(
        velocity_samples=velocity,
        sample_weight=sample_weight,
        t_charge=t_charge,
        q_crit=q_crit,
        w_barrier=barrier,
        w_release=w_release,
        emission_rate_by_size=np.mean(sample_weight, axis=0),
        launch_probability_by_size=np.mean(valid, axis=0),
    )


def weighted_histogram_distribution(
    samples: np.ndarray,
    weights: np.ndarray | None = None,
    *,
    bins: int = 32,
    default: float = 0.0,
) -> tuple[str, dict[str, np.ndarray]]:
    values = np.asarray(samples, dtype=np.float64).reshape(-1)
    if weights is None:
        sample_weight = np.ones(values.size, dtype=np.float64)
    else:
        sample_weight = np.asarray(weights, dtype=np.float64).reshape(-1)
    mask = np.isfinite(values) & np.isfinite(sample_weight) & (values > 0.0) & (sample_weight > 0.0)
    values = values[mask]
    sample_weight = sample_weight[mask]
    if values.size == 0:
        return "constant", {"value": np.asarray(default, dtype=np.float64)}
    if values.size == 1 or float(np.max(values)) == float(np.min(values)):
        return "constant", {"value": np.asarray(float(values[0]), dtype=np.float64)}
    edge_count = max(2, min(int(bins), values.size) + 1)
    edges = np.linspace(float(np.min(values)), float(np.max(values)), edge_count)
    pdf, edges = np.histogram(values, bins=edges, weights=sample_weight)
    if float(np.sum(pdf)) <= 0.0:
        return "constant", {"value": np.asarray(default, dtype=np.float64)}
    return "histogram", {
        "bin_edges": np.asarray(edges, dtype=np.float64),
        "pdf": np.asarray(pdf, dtype=np.float64),
    }


def _validate_inputs(
    time: np.ndarray,
    q_target: np.ndarray,
    w_elec: np.ndarray,
    adhesion_work: np.ndarray,
    gravity_work: np.ndarray,
    mass: np.ndarray,
) -> None:
    if time.ndim != 1 or q_target.shape != time.shape:
        raise ValueError("time and q_target must be one-dimensional arrays with the same shape")
    if time.size < 2:
        raise ValueError("at least two BEACH charge snapshots are required for stochastic release")
    if np.any(np.diff(time) < 0.0):
        raise ValueError("BEACH charge history time must be monotonic")
    if w_elec.shape != (time.size, adhesion_work.size):
        raise ValueError("w_elec must have shape (n_time, n_size)")
    if gravity_work.shape != adhesion_work.shape or mass.shape != adhesion_work.shape:
        raise ValueError("adhesion_work, gravity_work, and mass must have shape (n_size,)")


def _lognormal_factor(
    rng: np.random.Generator,
    nsample: int,
    nsize: int,
    sigma_ln: float,
) -> np.ndarray:
    if sigma_ln <= 0.0:
        return np.ones((nsample, nsize), dtype=np.float64)
    mu = -0.5 * sigma_ln**2
    return rng.lognormal(mean=mu, sigma=sigma_ln, size=(nsample, nsize))


def _sample_unit_factor(
    rng: np.random.Generator,
    nsample: int,
    nsize: int,
    config: dict[str, Any] | None,
    *,
    default: float,
) -> np.ndarray:
    cfg = config or {}
    model = str(cfg.get("model", "constant")).lower()
    if model in {"constant", "none"}:
        value = float(cfg.get("value", cfg.get("mean", default)))
        if "f_over" in cfg:
            value = float(cfg["f_over"])
        return np.full((nsample, nsize), value, dtype=np.float64)
    if model == "beta":
        alpha = float(cfg.get("alpha", 1.0))
        beta = float(cfg.get("beta", 1.0))
        lower = float(cfg.get("min", 0.0))
        upper = float(cfg.get("max", 1.0))
        if alpha <= 0.0 or beta <= 0.0:
            raise ValueError("beta distribution alpha and beta must be positive")
        if upper < lower:
            raise ValueError("beta distribution max must be >= min")
        samples = rng.beta(alpha, beta, size=(nsample, nsize))
        return lower + (upper - lower) * samples
    raise ValueError(f"unsupported stochastic release factor model: {model}")


def _first_crossing(
    time: np.ndarray,
    q_target: np.ndarray,
    w_elec: np.ndarray,
    barrier: float,
) -> tuple[float, float] | None:
    margin = w_elec - float(barrier)
    crossing = np.where(margin >= 0.0)[0]
    if crossing.size == 0:
        return None
    i = int(crossing[0])
    if i == 0:
        return float(time[0]), float(q_target[0])
    t_cross = _linear_crossing(time[i - 1], time[i], margin[i - 1], margin[i])
    q_cross = float(np.interp(t_cross, time, q_target))
    return t_cross, q_cross


def _propagate_crossings_by_size(
    time: np.ndarray,
    q_target: np.ndarray,
    w_elec: np.ndarray,
    barrier: np.ndarray,
    f_over: np.ndarray,
    t_charge: np.ndarray,
    q_crit: np.ndarray,
    w_release: np.ndarray,
) -> None:
    nsample, nsize = barrier.shape
    for isize in range(nsize):
        work = w_elec[:, isize]
        margin = work[None, :] - barrier[:, isize, None]
        crossed = margin >= 0.0
        valid = np.any(crossed, axis=1)
        if not np.any(valid):
            continue
        sample_index = np.nonzero(valid)[0]
        crossing_index = np.argmax(crossed[valid], axis=1)
        t_cross = time[crossing_index].astype(np.float64, copy=True)
        previous = crossing_index > 0
        if np.any(previous):
            rows = np.nonzero(previous)[0]
            i1 = crossing_index[rows]
            i0 = i1 - 1
            y0 = margin[sample_index[rows], i0]
            y1 = margin[sample_index[rows], i1]
            denom = y1 - y0
            t_cross[rows] = np.where(
                denom == 0.0,
                time[i1],
                time[i0] - y0 * (time[i1] - time[i0]) / denom,
            )
        q_cross = np.interp(t_cross, time, q_target)
        t_charge[sample_index, isize] = t_cross
        q_crit[sample_index, isize] = q_cross
        t_rel = t_cross + f_over[sample_index, isize] * (time[-1] - t_cross)
        t_rel = np.clip(t_rel, time[0], time[-1])
        released = np.interp(t_rel, time, work) - barrier[sample_index, isize]
        w_release[sample_index, isize] = np.maximum(released, 0.0)


def _linear_crossing(x0: float, x1: float, y0: float, y1: float) -> float:
    if y1 == y0:
        return float(x1)
    return float(x0 - y0 * (x1 - x0) / (y1 - y0))


def _minimum_positive_time(time: np.ndarray) -> float:
    positive = time[time > 0.0]
    if positive.size:
        return float(np.min(positive))
    delta = np.diff(time)
    positive_delta = delta[delta > 0.0]
    if positive_delta.size:
        return float(np.min(positive_delta))
    return 1.0


__all__ = [
    "StochasticReleaseResult",
    "propagate_release_uncertainty",
    "weighted_histogram_distribution",
]
