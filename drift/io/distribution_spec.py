from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def decode_hdf5_attr(value: object, default: str) -> str:
    if value is None:
        return default
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


@dataclass(frozen=True)
class DistributionSpec:
    representation: str
    values: dict[str, np.ndarray]
    attrs: dict[str, object]

    @classmethod
    def read(cls, group: object, default: str) -> "DistributionSpec":
        representation = decode_hdf5_attr(group.attrs.get("representation"), default)
        values = {name: np.asarray(group[name]) for name in group.keys()}
        attrs = {name: group.attrs[name] for name in group.attrs.keys()}
        return cls(representation=representation, values=values, attrs=attrs)

    def write(self, group: object) -> None:
        group.attrs["representation"] = self.representation
        for name, value in self.attrs.items():
            if name != "representation":
                group.attrs[name] = value
        for name, value in self.values.items():
            group.create_dataset(name, data=value)

    @classmethod
    def constant(cls, value: float) -> "DistributionSpec":
        return cls(
            representation="constant",
            values={"value": np.asarray(value, dtype=np.float64)},
            attrs={},
        )

    def scalar_mean(self, *, positive: bool = False, default: float = 0.0) -> float:
        if self.representation == "constant":
            value = float(np.asarray(self.values.get("value", default)))
        elif self.representation == "histogram":
            edges = np.asarray(self.values["bin_edges"], dtype=np.float64)
            pdf = np.asarray(self.values["pdf"], dtype=np.float64)
            centers = 0.5 * (edges[:-1] + edges[1:])
            value = float(np.sum(centers * pdf) / max(np.sum(pdf), np.finfo(np.float64).tiny))
        elif self.representation in {"normal", "lognormal"}:
            value = float(self.attrs.get("mean", default))
        else:
            value = float(default)
        return max(0.0, value) if positive else value


__all__ = ["DistributionSpec", "decode_hdf5_attr"]
