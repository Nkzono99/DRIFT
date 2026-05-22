from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from drift.prepare.csv_table import read_csv_rows


ASSIGNMENT_COLUMNS = ("face_id", "case_id", "representative_face", "rank", "distance", "weight")


@dataclass(frozen=True)
class ReleaseAssignment:
    representative_id: np.ndarray
    representative_face: np.ndarray
    face_id: np.ndarray
    assignment_representative_id: np.ndarray
    rank: np.ndarray
    weight: np.ndarray
    distance: np.ndarray


def read_release_assignment(assignment_path: str | None, face_id: np.ndarray) -> ReleaseAssignment:
    if assignment_path is None:
        return _default_assignment(face_id)
    path = Path(assignment_path)
    if not path.exists():
        raise FileNotFoundError(f"release kernel assignment CSV not found: {assignment_path}")
    rows = read_csv_rows(
        path,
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
    return ReleaseAssignment(
        representative_id=representative_ids,
        representative_face=representative_faces,
        face_id=np.asarray([int(float(row["face_id"])) for row in rows], dtype=np.int64),
        assignment_representative_id=case_ids,
        rank=np.asarray([int(float(row.get("rank", 0))) for row in rows], dtype=np.int64),
        weight=np.asarray([float(row.get("weight", 1.0)) for row in rows], dtype=np.float64),
        distance=np.asarray([float(row.get("distance", 0.0)) for row in rows], dtype=np.float64),
    )


def _default_assignment(face_id: np.ndarray) -> ReleaseAssignment:
    return ReleaseAssignment(
        representative_id=np.asarray([0], dtype=np.int64),
        representative_face=np.asarray([int(face_id[0]) if face_id.size else 0], dtype=np.int64),
        face_id=np.asarray(face_id, dtype=np.int64),
        assignment_representative_id=np.zeros(face_id.size, dtype=np.int64),
        rank=np.zeros(face_id.size, dtype=np.int64),
        weight=np.ones(face_id.size, dtype=np.float64),
        distance=np.zeros(face_id.size, dtype=np.float64),
    )


__all__ = ["ASSIGNMENT_COLUMNS", "ReleaseAssignment", "read_release_assignment"]
