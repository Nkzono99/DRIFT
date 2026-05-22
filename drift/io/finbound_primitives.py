from __future__ import annotations

from dataclasses import dataclass

import numpy as np


FINBOUND_KIND_CODES: dict[str, int] = {
    "plane_x": 1,
    "plane_y": 2,
    "plane_z": 3,
    "rectangle_x": 4,
    "rectangle_y": 5,
    "rectangle_z": 6,
    "circle_x": 7,
    "circle_y": 8,
    "circle_z": 9,
    "cylinder_x": 10,
    "cylinder_y": 11,
    "cylinder_z": 12,
    "donut_x": 13,
    "donut_y": 14,
    "donut_z": 15,
    "plane_circle_hole_x": 16,
    "plane_circle_hole_y": 17,
    "plane_circle_hole_z": 18,
    "sphere": 19,
    "hyperboloid_z": 20,
    "ellipsoid_z": 21,
    "triangle": 22,
}
FINBOUND_KIND_NAMES: dict[int, str] = {code: name for name, code in FINBOUND_KIND_CODES.items()}


@dataclass(frozen=True)
class FinboundPrimitive:
    kind: str
    tag: int
    params: tuple[float, ...]

    @property
    def kind_code(self) -> int:
        try:
            return FINBOUND_KIND_CODES[self.kind]
        except KeyError as exc:
            raise ValueError(f"unsupported finbound primitive kind: {self.kind!r}") from exc

    def padded_params(self) -> np.ndarray:
        values = list(self.params[:12])
        values.extend([0.0] * (12 - len(values)))
        return np.asarray(values, dtype=np.float64)


def read_finbound_primitives(handle: object) -> tuple[FinboundPrimitive, ...]:
    if "geometry" not in handle:
        return ()
    geometry = handle["geometry"]
    if "finbound" not in geometry:
        return ()
    finbound = geometry["finbound"]
    missing = [name for name in ["kind", "tag", "params"] if name not in finbound]
    if missing:
        raise ValueError(f"/geometry/finbound missing required dataset(s): {', '.join(missing)}")
    kinds = np.asarray(finbound["kind"], dtype=np.int64)
    tags = np.asarray(finbound["tag"], dtype=np.int64)
    params = np.asarray(finbound["params"], dtype=np.float64)
    if params.ndim != 2 or params.shape[1] != 12:
        raise ValueError("/geometry/finbound/params must have shape (primitive, 12)")
    if kinds.shape != tags.shape or kinds.shape != (params.shape[0],):
        raise ValueError("/geometry/finbound kind/tag/params shape mismatch")
    primitives = []
    for kind_code, tag, values in zip(kinds, tags, params):
        try:
            kind = FINBOUND_KIND_NAMES[int(kind_code)]
        except KeyError as exc:
            raise ValueError(f"unsupported finbound primitive kind code: {int(kind_code)}") from exc
        primitives.append(FinboundPrimitive(kind=kind, tag=int(tag), params=tuple(float(value) for value in values)))
    return tuple(primitives)


def write_finbound_primitives(handle: object, primitives: tuple[FinboundPrimitive, ...]) -> None:
    if not primitives:
        return
    geometry = handle.create_group("geometry")
    finbound = geometry.create_group("finbound")
    finbound.create_dataset("primitive_id", data=np.arange(len(primitives), dtype=np.int32))
    finbound.create_dataset(
        "kind",
        data=np.asarray([primitive.kind_code for primitive in primitives], dtype=np.int32),
    )
    finbound.create_dataset(
        "tag",
        data=np.asarray([primitive.tag for primitive in primitives], dtype=np.int32),
    )
    finbound.create_dataset(
        "params",
        data=np.vstack([primitive.padded_params() for primitive in primitives]),
    )


__all__ = [
    "FINBOUND_KIND_CODES",
    "FINBOUND_KIND_NAMES",
    "FinboundPrimitive",
    "read_finbound_primitives",
    "write_finbound_primitives",
]
