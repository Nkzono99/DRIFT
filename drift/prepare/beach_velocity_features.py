from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np


def read_axisymmetric_velocity_features(
    path: str | None,
    *,
    face_count: int,
    radial_bins: int | None,
) -> np.ndarray | None:
    if path is None or str(path).strip() == "":
        return None
    velocity_path = Path(path)
    if not velocity_path.exists():
        raise FileNotFoundError(f"surface velocity distribution not found: {velocity_path}")

    with h5py.File(velocity_path, "r") as handle:
        group = handle["surface_velocity_distribution"] if "surface_velocity_distribution" in handle else handle
        if "axisymmetric_pdf" in group:
            pdf = np.asarray(group["axisymmetric_pdf"], dtype=np.float64)
        elif "pdf" in group:
            pdf = _axisymmetrize_pdf(np.asarray(group["pdf"], dtype=np.float64), group, radial_bins)
        else:
            raise KeyError("surface velocity distribution requires pdf or axisymmetric_pdf")
        face_id = (
            np.asarray(group["face_id"], dtype=np.int64)
            if "face_id" in group
            else np.arange(pdf.shape[0], dtype=np.int64)
        )
    if pdf.shape[0] != face_id.size:
        raise ValueError("surface velocity distribution face_id length must match pdf first dimension")
    if np.any(face_id < 0) or np.any(face_id >= face_count):
        raise ValueError("surface velocity distribution face_id is outside the field surface face range")
    features = np.zeros((face_count, int(np.prod(pdf.shape[1:]))), dtype=np.float64)
    seen = np.zeros(face_count, dtype=bool)
    flat = pdf.reshape(pdf.shape[0], -1)
    for row, face in enumerate(face_id):
        features[int(face)] = flat[row]
        seen[int(face)] = True
    if not np.all(seen):
        missing = np.where(~seen)[0]
        raise ValueError(f"surface velocity distribution is missing {missing.size} face(s), first={int(missing[0])}")
    return _normalize_pdf_rows(features)


def _axisymmetrize_pdf(pdf: np.ndarray, group: object, radial_bins: int | None) -> np.ndarray:
    if pdf.ndim == 2:
        return pdf
    if pdf.ndim == 3:
        return pdf
    if pdf.ndim != 4:
        raise ValueError("velocity pdf must have shape (face, bin...), with 2 to 4 dimensions")
    coordinate = str(group.attrs.get("coordinate_system", "")).lower()
    has_phi_axis = any(name in group for name in ("phi_bin_edges", "azimuth_bin_edges"))
    if "polar" in coordinate or "phi" in coordinate or has_phi_axis:
        return np.sum(pdf, axis=-1)
    return _cartesian_tangent_pdf_to_axisymmetric(pdf, group, radial_bins)


def _cartesian_tangent_pdf_to_axisymmetric(pdf: np.ndarray, group: object, radial_bins: int | None) -> np.ndarray:
    _, _, n_t1, n_t2 = pdf.shape
    t1 = _bin_centers_from_group(group, ("vt1_bin_edges", "v_t1_bin_edges", "tangent1_bin_edges"), n_t1)
    t2 = _bin_centers_from_group(group, ("vt2_bin_edges", "v_t2_bin_edges", "tangent2_bin_edges"), n_t2)
    radius = np.sqrt(t1[:, None] ** 2 + t2[None, :] ** 2)
    bin_count = int(radial_bins) if radial_bins is not None and int(radial_bins) > 0 else max(1, min(n_t1, n_t2))
    upper = float(np.max(radius))
    if upper <= 0.0:
        edges = np.linspace(0.0, 1.0, bin_count + 1)
    else:
        edges = np.linspace(0.0, np.nextafter(upper, np.inf), bin_count + 1)
    output = np.zeros((pdf.shape[0], pdf.shape[1], bin_count), dtype=np.float64)
    flat_pdf = pdf.reshape(pdf.shape[0], pdf.shape[1], n_t1 * n_t2)
    flat_radius = radius.reshape(n_t1 * n_t2)
    for bin_index in range(bin_count):
        mask = (flat_radius >= edges[bin_index]) & (flat_radius < edges[bin_index + 1])
        if np.any(mask):
            output[:, :, bin_index] = np.sum(flat_pdf[:, :, mask], axis=2)
    return output


def _bin_centers_from_group(group: object, names: tuple[str, ...], count: int) -> np.ndarray:
    for name in names:
        if name in group:
            edges = np.asarray(group[name], dtype=np.float64)
            if edges.shape == (count + 1,):
                return 0.5 * (edges[:-1] + edges[1:])
            if edges.shape == (count,):
                return edges
            raise ValueError(f"{name} must have length {count} or {count + 1}")
    return np.arange(count, dtype=np.float64) - 0.5 * (count - 1)


def _normalize_pdf_rows(values: np.ndarray) -> np.ndarray:
    clean = np.nan_to_num(values, nan=0.0, posinf=0.0, neginf=0.0)
    clean = np.maximum(clean, 0.0)
    total = np.sum(clean, axis=1)
    if np.any(total <= 0.0):
        bad = int(np.where(total <= 0.0)[0][0])
        raise ValueError(f"velocity distribution for face {bad} has zero probability mass")
    return clean / total[:, None]


__all__ = ["read_axisymmetric_velocity_features"]
