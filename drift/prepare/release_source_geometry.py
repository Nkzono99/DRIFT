from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from drift.io.field_snapshot import FieldSnapshot


@dataclass(frozen=True)
class ReleaseSourceGeometry:
    face_id: np.ndarray
    source_position: np.ndarray
    source_normal: np.ndarray
    source_area: np.ndarray


def release_source_geometry(field: FieldSnapshot, config: dict[str, object]) -> ReleaseSourceGeometry:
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
        source_face, source_area = area_stratified_source_faces(surface.face_area, max_sources)
    return ReleaseSourceGeometry(
        face_id=np.ascontiguousarray(source_face, dtype=np.int64),
        source_position=np.ascontiguousarray(surface.face_center[source_face], dtype=np.float64),
        source_normal=np.ascontiguousarray(surface.face_normal[source_face], dtype=np.float64),
        source_area=np.ascontiguousarray(source_area, dtype=np.float64),
    )


def area_stratified_source_faces(face_area: np.ndarray, max_sources: int) -> tuple[np.ndarray, np.ndarray]:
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


__all__ = [
    "ReleaseSourceGeometry",
    "area_stratified_source_faces",
    "release_source_geometry",
]
