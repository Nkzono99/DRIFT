"""Equilibrium roots shared by analytical and vdist current products."""
from __future__ import annotations

import numpy as np

# equilibrium_status codes stored in charging_lut.h5 (/charging_lut/equilibrium_status).
EQUILIBRIUM_ROOT = 0
EQUILIBRIUM_ABOVE_GRID = 1
EQUILIBRIUM_MULTIPLE = 2
EQUILIBRIUM_BELOW_GRID = 3
EQUILIBRIUM_NO_CURRENT = 4

EQUILIBRIUM_STATUS_NAMES = {
    EQUILIBRIUM_ROOT: "root",
    EQUILIBRIUM_ABOVE_GRID: "above_grid",
    EQUILIBRIUM_MULTIPLE: "multiple",
    EQUILIBRIUM_BELOW_GRID: "below_grid",
    EQUILIBRIUM_NO_CURRENT: "no_current",
}

AUTO_PSI_EXTENT_KT = 12.0
AUTO_PSI_POINTS = 257


def auto_psi_grid(temperatures_ev) -> np.ndarray:
    """Default psi grid: +/- 12 kT/e of the hottest species, 257 points (volts)."""
    temperatures = np.asarray(list(temperatures_ev), dtype=np.float64)
    if temperatures.size == 0 or not np.all(np.isfinite(temperatures)) or np.any(temperatures <= 0):
        raise ValueError("automatic psi_grid requires positive finite species temperatures")
    extent = AUTO_PSI_EXTENT_KT * float(np.max(temperatures))
    return np.linspace(-extent, extent, AUTO_PSI_POINTS)


def equilibrium_from_current_density(psi_grid: np.ndarray, current_density: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Equilibrium psi and status per node from J(psi) = j_e + j_i + j_photo on psi_grid.

    OML collection and escape-limited photoemission make J non-increasing in psi for any
    velocity distribution, so at most one root exists. Status:

    - 0 root: first exact zero, otherwise the first stable sign change (linear interpolation)
    - 1 above_grid: J > 0 on the whole grid; the root lies above psi_max or does not exist.
      psi_eq = grid point with the smallest |J| (psi_max for monotone J).
    - 2 multiple: more than one sign change (non-monotone J, e.g. noisy or external tables)
    - 3 below_grid: J < 0 on the whole grid; the root lies below psi_min or does not exist.
    - 4 no_current: J == 0 everywhere (nothing reaches the node and no photoemission);
      the charge is undetermined, psi_eq = 0 clipped to the grid.
    """
    psi = np.asarray(psi_grid, dtype=np.float64)
    values = np.asarray(current_density, dtype=np.float64)
    if psi.ndim != 1 or psi.size < 2 or np.any(~np.isfinite(psi)) or np.any(np.diff(psi) <= 0):
        raise ValueError("psi_grid must be finite, strictly increasing, and have at least two points")
    if values.ndim != 2 or values.shape[1] != psi.size or np.any(~np.isfinite(values)):
        raise ValueError("current_density must be finite with shape (node, psi)")
    roots = np.empty(values.shape[0])
    status = np.empty(values.shape[0], dtype=np.int32)
    neutral = float(np.clip(0.0, psi[0], psi[-1]))
    for start in range(0, values.shape[0], 8192):
        current = values[start:start + 8192]
        exact = current == 0
        all_zero = exact.all(axis=1)
        crossing = np.sign(current[:, :-1]) * np.sign(current[:, 1:]) < 0
        stable = crossing & (np.diff(current, axis=1) < 0)
        has_root = crossing.any(axis=1)
        slot = np.where(stable.any(axis=1), stable.argmax(axis=1), crossing.argmax(axis=1))
        row = np.arange(current.shape[0])
        y0, y1 = current[row, slot], current[row, slot + 1]
        denominator = np.where(has_root, y1 - y0, 1.0)
        root = psi[slot] - y0 * (psi[slot + 1] - psi[slot]) / denominator
        root = np.where(has_root, root, psi[np.abs(current).argmin(axis=1)])
        root = np.where(exact.any(axis=1), psi[exact.argmax(axis=1)], root)
        roots[start:start + len(current)] = np.where(all_zero, neutral, root)
        one_signed = np.where(np.all(current >= 0, axis=1), EQUILIBRIUM_ABOVE_GRID, EQUILIBRIUM_BELOW_GRID)
        code = np.where(has_root, np.where(crossing.sum(axis=1) > 1, EQUILIBRIUM_MULTIPLE, EQUILIBRIUM_ROOT),
                        one_signed)
        code = np.where(exact.any(axis=1), EQUILIBRIUM_ROOT, code)
        status[start:start + len(current)] = np.where(all_zero, EQUILIBRIUM_NO_CURRENT, code)
    return roots, status


def equilibrium_summary(status) -> dict[str, int]:
    """Node counts per equilibrium status name (unknown codes are reported as code_<n>)."""
    values, counts = np.unique(np.asarray(status, dtype=np.int64).reshape(-1), return_counts=True)
    summary = {name: 0 for name in EQUILIBRIUM_STATUS_NAMES.values()}
    for value, count in zip(values, counts):
        summary[EQUILIBRIUM_STATUS_NAMES.get(int(value), f"code_{int(value)}")] = int(count)
    return summary


def equilibrium_warning(summary: dict[str, int], *, label: str = "charging LUT",
                        charging_mode: str | None = None) -> str | None:
    """One-line warning when some nodes have no equilibrium inside psi_grid, else None."""
    total = sum(summary.values())
    bad = total - summary.get("root", 0)
    if total == 0 or bad == 0:
        return None
    parts = [f"{name}={count}" for name, count in summary.items() if name != "root" and count]
    hint = []
    if summary.get("above_grid") or summary.get("below_grid"):
        hint.append("widen psi_grid (or drop it to use the automatic +/-12 kT/e grid)")
    transient = charging_mode in {"current_balance", "stochastic"}
    if not transient and (summary.get("above_grid") or summary.get("below_grid") or summary.get("no_current")):
        hint.append('use [charging] mode = "current_balance" so charge follows the currents where no equilibrium exists')
    return (f"{label}: {bad}/{total} nodes ({100.0 * bad / total:.1f}%) have no equilibrium inside psi_grid "
            f"({', '.join(parts)}); " + "; ".join(hint))
