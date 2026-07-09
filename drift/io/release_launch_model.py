from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import h5py
import numpy as np

from drift.io.distribution_spec import decode_hdf5_attr

SPEED_DISTRIBUTION_CODES = {
    "constant": 0,
    "lognormal": 1,
    "energy_exponential": 2,
    "maxwell_speed": 3,
    "maxwell_flux": 4,
    "histogram": 5,
}
SPEED_DISTRIBUTION_NAMES = {value: key for key, value in SPEED_DISTRIBUTION_CODES.items()}

ANGLE_DISTRIBUTION_CODES = {
    "surface_normal": 0,
    "cone": 1,
    "cosine_power": 2,
    "histogram": 3,
}
ANGLE_DISTRIBUTION_NAMES = {value: key for key, value in ANGLE_DISTRIBUTION_CODES.items()}


@dataclass(frozen=True)
class LaunchModelTable:
    model_id: np.ndarray
    model_name: tuple[str, ...]
    selector_kind: str
    speed_distribution: tuple[str, ...]
    speed_param1: np.ndarray
    speed_param2: np.ndarray
    speed_param3: np.ndarray
    speed_histogram_start: np.ndarray
    speed_histogram_count: np.ndarray
    speed_histogram_bin_edges: np.ndarray
    speed_histogram_cdf: np.ndarray
    angle_distribution: tuple[str, ...]
    angle_param1: np.ndarray
    angle_param2: np.ndarray
    angle_histogram_start: np.ndarray
    angle_histogram_count: np.ndarray
    angle_theta_edges: np.ndarray
    angle_phi_edges: np.ndarray
    angle_histogram_cdf: np.ndarray

    @classmethod
    def from_config(
        cls,
        launch: dict[str, object],
        *,
        surface: object,
        face_id: np.ndarray,
        legacy_speed: float,
    ) -> tuple[np.ndarray | None, "LaunchModelTable | None"]:
        if not _has_nested_launch_models(launch):
            return None, None
        names = _model_names(launch)
        model_id = np.arange(len(names), dtype=np.int64)
        speed_specs = [_speed_spec(_model_table(launch, name).get("speed", {}), launch, name, legacy_speed) for name in names]
        angle_specs = [_angle_spec(_model_table(launch, name).get("angle", {}), launch, name) for name in names]
        _assign_histogram_starts(speed_specs)
        _assign_histogram_starts(angle_specs)
        table = cls(
            model_id=model_id,
            model_name=tuple(names),
            selector_kind=str(_table(launch.get("local_selector", {})).get("kind", "none")),
            speed_distribution=tuple(spec["distribution"] for spec in speed_specs),
            speed_param1=np.asarray([spec["param1"] for spec in speed_specs], dtype=np.float64),
            speed_param2=np.asarray([spec["param2"] for spec in speed_specs], dtype=np.float64),
            speed_param3=np.asarray([spec["param3"] for spec in speed_specs], dtype=np.float64),
            speed_histogram_start=np.asarray([spec["hist_start"] for spec in speed_specs], dtype=np.int64),
            speed_histogram_count=np.asarray([spec["hist_count"] for spec in speed_specs], dtype=np.int64),
            speed_histogram_bin_edges=_concat([spec["hist_edges"] for spec in speed_specs]),
            speed_histogram_cdf=_concat([spec["hist_cdf"] for spec in speed_specs]),
            angle_distribution=tuple(spec["distribution"] for spec in angle_specs),
            angle_param1=np.asarray([spec["param1"] for spec in angle_specs], dtype=np.float64),
            angle_param2=np.asarray([spec["param2"] for spec in angle_specs], dtype=np.float64),
            angle_histogram_start=np.asarray([spec["hist_start"] for spec in angle_specs], dtype=np.int64),
            angle_histogram_count=np.asarray([spec["hist_count"] for spec in angle_specs], dtype=np.int64),
            angle_theta_edges=_concat([spec["theta_edges"] for spec in angle_specs]),
            angle_phi_edges=_concat([spec["phi_edges"] for spec in angle_specs]),
            angle_histogram_cdf=_concat([spec["hist_cdf"] for spec in angle_specs]),
        )
        return launch_model_ids_for_faces(launch, table, surface=surface, face_id=face_id), table

    @classmethod
    def from_hdf5(cls, group: h5py.Group) -> "LaunchModelTable":
        speed = group["speed"]
        angle = group["angle"]
        speed_codes = np.asarray(speed["distribution_code"], dtype=np.int64)
        angle_codes = np.asarray(angle["distribution_code"], dtype=np.int64)
        return cls(
            model_id=np.asarray(group["model_id"], dtype=np.int64),
            model_name=tuple(_decode_strings(np.asarray(group["name"]))),
            selector_kind=decode_hdf5_attr(group.attrs.get("selector_kind"), "none"),
            speed_distribution=tuple(_name_from_code(SPEED_DISTRIBUTION_NAMES, code, "speed") for code in speed_codes),
            speed_param1=np.asarray(speed["param1"], dtype=np.float64),
            speed_param2=np.asarray(speed["param2"], dtype=np.float64),
            speed_param3=np.asarray(speed["param3"], dtype=np.float64),
            speed_histogram_start=np.asarray(speed["histogram_start"], dtype=np.int64),
            speed_histogram_count=np.asarray(speed["histogram_count"], dtype=np.int64),
            speed_histogram_bin_edges=np.asarray(speed["histogram_bin_edges"], dtype=np.float64),
            speed_histogram_cdf=np.asarray(speed["histogram_cdf"], dtype=np.float64),
            angle_distribution=tuple(_name_from_code(ANGLE_DISTRIBUTION_NAMES, code, "angle") for code in angle_codes),
            angle_param1=np.asarray(angle["param1"], dtype=np.float64),
            angle_param2=np.asarray(angle["param2"], dtype=np.float64),
            angle_histogram_start=np.asarray(angle["histogram_start"], dtype=np.int64),
            angle_histogram_count=np.asarray(angle["histogram_count"], dtype=np.int64),
            angle_theta_edges=np.asarray(angle["theta_bin_edges"], dtype=np.float64),
            angle_phi_edges=np.asarray(angle["phi_bin_edges"], dtype=np.float64),
            angle_histogram_cdf=np.asarray(angle["histogram_cdf"], dtype=np.float64),
        )

    def write_hdf5(self, group: h5py.Group) -> None:
        group.attrs["selector_kind"] = self.selector_kind
        group.create_dataset("model_id", data=self.model_id)
        string_dtype = h5py.string_dtype(encoding="utf-8")
        group.create_dataset("name", data=np.asarray(self.model_name, dtype=object), dtype=string_dtype)
        speed = group.create_group("speed")
        speed.create_dataset(
            "distribution_code",
            data=np.asarray([SPEED_DISTRIBUTION_CODES[name] for name in self.speed_distribution], dtype=np.int64),
        )
        speed.create_dataset("param1", data=self.speed_param1)
        speed.create_dataset("param2", data=self.speed_param2)
        speed.create_dataset("param3", data=self.speed_param3)
        speed.create_dataset("histogram_start", data=self.speed_histogram_start)
        speed.create_dataset("histogram_count", data=self.speed_histogram_count)
        speed.create_dataset("histogram_bin_edges", data=self.speed_histogram_bin_edges)
        speed.create_dataset("histogram_cdf", data=self.speed_histogram_cdf)
        angle = group.create_group("angle")
        angle.create_dataset(
            "distribution_code",
            data=np.asarray([ANGLE_DISTRIBUTION_CODES[name] for name in self.angle_distribution], dtype=np.int64),
        )
        angle.create_dataset("param1", data=self.angle_param1)
        angle.create_dataset("param2", data=self.angle_param2)
        angle.create_dataset("histogram_start", data=self.angle_histogram_start)
        angle.create_dataset("histogram_count", data=self.angle_histogram_count)
        angle.create_dataset("theta_bin_edges", data=self.angle_theta_edges)
        angle.create_dataset("phi_bin_edges", data=self.angle_phi_edges)
        angle.create_dataset("histogram_cdf", data=self.angle_histogram_cdf)

    def sample_speed(
        self,
        model_slot: int,
        *,
        mass: float,
        rng: np.random.Generator,
    ) -> float:
        slot = int(model_slot)
        distribution = self.speed_distribution[slot]
        p1 = float(self.speed_param1[slot])
        p2 = float(self.speed_param2[slot])
        if distribution == "constant":
            return max(0.0, p1)
        if distribution == "lognormal":
            return float(np.exp(p1 + p2 * rng.normal()))
        if distribution == "energy_exponential":
            u = max(float(rng.random()), np.finfo(np.float64).tiny)
            if p2 > 0.0:
                if mass <= 0.0:
                    return 0.0
                return float(np.sqrt(max(0.0, 2.0 * p2 * -np.log1p(-u) / mass)))
            alpha = 2.0 * max(p1, 0.0) / np.sqrt(np.pi)
            return float(alpha * np.sqrt(-np.log1p(-u)))
        if distribution == "maxwell_speed":
            sigma = p2 if p2 > 0.0 else p1 / (2.0 * np.sqrt(2.0 / np.pi))
            if sigma <= 0.0:
                return 0.0
            return float(sigma * np.linalg.norm(rng.normal(size=3)))
        if distribution == "maxwell_flux":
            sigma = p2 if p2 > 0.0 else p1 / (np.sqrt(2.0) * 3.0 * np.sqrt(np.pi) / 4.0)
            if sigma <= 0.0:
                return 0.0
            u1 = max(float(rng.random()), np.finfo(np.float64).tiny)
            u2 = max(float(rng.random()), np.finfo(np.float64).tiny)
            gamma_shape_2 = -np.log(u1 * u2)
            return float(sigma * np.sqrt(2.0 * gamma_shape_2))
        if distribution == "histogram":
            return _sample_histogram_1d(
                self.speed_histogram_bin_edges,
                self.speed_histogram_cdf,
                int(self.speed_histogram_start[slot]),
                int(self.speed_histogram_count[slot]),
                rng,
            )
        raise ValueError(f"unsupported launch speed distribution: {distribution}")

    def sample_direction(
        self,
        model_slot: int,
        normal: np.ndarray,
        *,
        rng: np.random.Generator,
    ) -> np.ndarray:
        slot = int(model_slot)
        distribution = self.angle_distribution[slot]
        n = _unit_vector(np.asarray(normal, dtype=np.float64))
        if distribution == "surface_normal":
            return n
        if distribution == "cone":
            theta_rms = float(self.angle_param1[slot])
            if theta_rms <= 0.0:
                return n
            theta = min(float(rng.rayleigh(theta_rms / np.sqrt(2.0))), 0.5 * np.pi)
            phi = float(rng.uniform(0.0, 2.0 * np.pi))
            return _direction_from_angles(n, theta, phi)
        if distribution == "cosine_power":
            power = max(float(self.angle_param1[slot]), 0.0)
            mu = float(rng.random()) ** (1.0 / (power + 1.0))
            theta = float(np.arccos(np.clip(mu, 0.0, 1.0)))
            phi = float(rng.uniform(0.0, 2.0 * np.pi))
            return _direction_from_angles(n, theta, phi)
        if distribution == "histogram":
            theta, phi = _sample_angle_histogram(self, slot, rng)
            return _direction_from_angles(n, theta, phi)
        raise ValueError(f"unsupported launch angle distribution: {distribution}")


def launch_model_ids_for_faces(
    launch: dict[str, object],
    table: LaunchModelTable,
    *,
    surface: object,
    face_id: np.ndarray,
) -> np.ndarray:
    selector = _table(launch.get("local_selector", {}))
    kind = str(selector.get("kind", "none"))
    name_to_id = {name: index for index, name in enumerate(table.model_name)}
    ids = np.full(face_id.size, name_to_id.get("default", 0), dtype=np.int64)
    if kind == "none":
        return ids
    if kind == "illumination_flag":
        illuminated_values = {int(value) for value in selector.get("illuminated_values", [1])}
        shadow_values = {int(value) for value in selector.get("shadow_values", [0])}
        flags = np.asarray(getattr(surface, "illumination_flag"), dtype=np.int64)
        for slot, face in enumerate(face_id):
            flag = int(flags[int(face)])
            if flag in illuminated_values and "illuminated" in name_to_id:
                ids[slot] = name_to_id["illuminated"]
            elif flag in shadow_values and "shadow" in name_to_id:
                ids[slot] = name_to_id["shadow"]
        return ids
    if kind == "solar_incidence_angle":
        angles = np.asarray(getattr(surface, "solar_incidence_angle"), dtype=np.float64)
        bins = selector.get("angle_bins", [])
        if not isinstance(bins, list):
            raise ValueError("launch.local_selector angle_bins must be a list")
        normalized = sorted((_table(item) for item in bins), key=lambda item: float(item["max_angle_deg"]))
        for slot, face in enumerate(face_id):
            angle = float(np.rad2deg(angles[int(face)]))
            if not np.isfinite(angle):
                continue
            for item in normalized:
                if angle <= float(item["max_angle_deg"]):
                    ids[slot] = name_to_id.get(str(item["model"]), ids[slot])
                    break
        return ids
    raise ValueError(f"unsupported launch.local_selector kind: {kind}")


def _has_nested_launch_models(launch: dict[str, object]) -> bool:
    return any(isinstance(launch.get(name), dict) for name in launch if name not in {"local_selector"})


def _model_names(launch: dict[str, object]) -> list[str]:
    names = ["default"]
    for preferred in ("illuminated", "shadow"):
        if isinstance(launch.get(preferred), dict):
            names.append(preferred)
    for name, value in launch.items():
        if name in set(names) | {"local_selector"}:
            continue
        if isinstance(value, dict):
            names.append(str(name))
    return names


def _model_table(launch: dict[str, object], name: str) -> dict[str, object]:
    value = launch.get(name, {})
    if value == {} and name == "default":
        return {}
    return _table(value)


def _speed_spec(value: object, legacy: dict[str, object], model_name: str, legacy_speed: float) -> dict[str, Any]:
    table = _table(value)
    if not table and model_name == "default":
        table = legacy
    distribution = str(table.get("distribution", table.get("speed_distribution", "constant")))
    if distribution == "constant":
        constant = float(table.get("value", table.get("speed", legacy_speed)))
        return _spec(distribution, constant, 0.0, constant)
    if distribution == "lognormal":
        mean = float(table.get("mean", table.get("speed_mean", max(legacy_speed, 0.0))))
        sigma = float(table.get("sigma_ln", table.get("speed_sigma_ln", 0.0)))
        if mean <= 0.0:
            raise ValueError("lognormal launch speed mean must be positive")
        if sigma < 0.0:
            raise ValueError("lognormal launch speed sigma_ln must be non-negative")
        mu_ln = float(np.log(mean) - 0.5 * sigma * sigma)
        return _spec(distribution, mu_ln, sigma, mean)
    if distribution == "energy_exponential":
        mean_speed = float(table.get("mean_speed", table.get("speed_mean", legacy_speed)))
        energy_scale = float(table.get("energy_scale", 0.0))
        if mean_speed <= 0.0 and energy_scale <= 0.0:
            raise ValueError("energy_exponential launch speed requires positive mean_speed or energy_scale")
        return _spec(distribution, mean_speed, energy_scale, mean_speed)
    if distribution in {"maxwell_speed", "maxwell_flux"}:
        mean_speed = float(table.get("mean_speed", table.get("speed_mean", legacy_speed)))
        v_th = float(table.get("v_th", table.get("thermal_speed", 0.0)))
        if mean_speed <= 0.0 and v_th <= 0.0:
            raise ValueError(f"{distribution} launch speed requires positive mean_speed or v_th")
        return _spec(distribution, mean_speed, v_th, mean_speed)
    if distribution == "histogram":
        edges = np.asarray(table.get("bin_edges", table.get("speed_bin_edges")), dtype=np.float64)
        pdf = np.asarray(table.get("pdf", table.get("speed_pdf")), dtype=np.float64)
        if edges.ndim != 1 or pdf.ndim != 1 or edges.size != pdf.size + 1:
            raise ValueError("launch speed histogram requires 1D bin_edges with pdf length one less")
        if np.any(np.diff(edges) <= 0.0) or np.any(pdf < 0.0) or float(np.sum(pdf)) <= 0.0:
            raise ValueError("launch speed histogram requires increasing edges and positive non-negative pdf")
        cdf = np.cumsum(pdf, dtype=np.float64)
        cdf /= cdf[-1]
        mean = float(np.sum(0.5 * (edges[:-1] + edges[1:]) * pdf) / np.sum(pdf))
        return _spec(distribution, mean, 0.0, mean, hist_edges=edges, hist_cdf=cdf)
    raise ValueError(f"unsupported launch speed distribution: {distribution}")


def _angle_spec(value: object, legacy: dict[str, object], model_name: str) -> dict[str, Any]:
    table = _table(value)
    if not table and model_name == "default":
        table = legacy
    distribution = str(table.get("distribution", table.get("direction", "surface_normal")))
    if distribution == "surface_normal":
        return _angle(distribution, 0.0, 0.0)
    if distribution == "cone":
        theta = float(
            np.deg2rad(
                float(
                    table.get(
                        "direction_theta_rms_deg",
                        table.get("theta_rms_deg", table.get("theta_rms", 0.0)),
                    )
                )
            )
        )
        if theta < 0.0:
            raise ValueError("launch cone theta_rms must be non-negative")
        return _angle(distribution, theta, 0.0)
    if distribution == "cosine_power":
        power = float(table.get("power", 1.0))
        if power < 0.0:
            raise ValueError("launch cosine_power angle power must be non-negative")
        return _angle(distribution, power, 0.0)
    if distribution == "histogram":
        theta = np.asarray(table.get("theta_bin_edges", table.get("direction_theta_bin_edges")), dtype=np.float64)
        phi = np.asarray(table.get("phi_bin_edges", table.get("direction_phi_bin_edges")), dtype=np.float64)
        pdf = np.asarray(table.get("pdf", table.get("direction_pdf")), dtype=np.float64)
        if theta.ndim != 1 or phi.ndim != 1 or pdf.shape != (theta.size - 1, phi.size - 1):
            raise ValueError("launch angle histogram pdf must match theta and phi bins")
        if np.any(np.diff(theta) <= 0.0) or np.any(np.diff(phi) <= 0.0):
            raise ValueError("launch angle histogram edges must be strictly increasing")
        if np.any(pdf < 0.0) or float(np.sum(pdf)) <= 0.0:
            raise ValueError("launch angle histogram pdf must be non-negative with positive sum")
        cdf = np.cumsum(np.ravel(pdf), dtype=np.float64)
        cdf /= cdf[-1]
        return _angle(distribution, 0.0, 0.0, theta_edges=theta, phi_edges=phi, hist_cdf=cdf)
    raise ValueError(f"unsupported launch angle distribution: {distribution}")


def _spec(
    distribution: str,
    param1: float,
    param2: float,
    param3: float,
    *,
    hist_edges: np.ndarray | None = None,
    hist_cdf: np.ndarray | None = None,
) -> dict[str, Any]:
    cdf = np.asarray([] if hist_cdf is None else hist_cdf, dtype=np.float64)
    if hist_edges is None or cdf.size == 0:
        edges = np.asarray([], dtype=np.float64)
    else:
        raw_edges = np.asarray(hist_edges, dtype=np.float64)
        edges = np.column_stack((raw_edges[:-1], raw_edges[1:])).ravel()
    return {
        "distribution": distribution,
        "param1": float(param1),
        "param2": float(param2),
        "param3": float(param3),
        "hist_start": 0,
        "hist_count": int(cdf.size),
        "hist_edges": edges,
        "hist_cdf": cdf,
    }


def _angle(
    distribution: str,
    param1: float,
    param2: float,
    *,
    theta_edges: np.ndarray | None = None,
    phi_edges: np.ndarray | None = None,
    hist_cdf: np.ndarray | None = None,
) -> dict[str, Any]:
    cdf = np.asarray([] if hist_cdf is None else hist_cdf, dtype=np.float64)
    if theta_edges is None or phi_edges is None or cdf.size == 0:
        theta = np.asarray([], dtype=np.float64)
        phi = np.asarray([], dtype=np.float64)
    else:
        theta_raw = np.asarray(theta_edges, dtype=np.float64)
        phi_raw = np.asarray(phi_edges, dtype=np.float64)
        nphi = phi_raw.size - 1
        theta_low = np.repeat(theta_raw[:-1], nphi)
        theta_high = np.repeat(theta_raw[1:], nphi)
        phi_low = np.tile(phi_raw[:-1], theta_raw.size - 1)
        phi_high = np.tile(phi_raw[1:], theta_raw.size - 1)
        theta = np.column_stack((theta_low, theta_high)).ravel()
        phi = np.column_stack((phi_low, phi_high)).ravel()
    return {
        "distribution": distribution,
        "param1": float(param1),
        "param2": float(param2),
        "hist_start": 0,
        "hist_count": int(cdf.size),
        "theta_edges": theta,
        "phi_edges": phi,
        "hist_cdf": cdf,
    }


def _table(value: object) -> dict[str, object]:
    if value is None:
        return {}
    if not isinstance(value, dict):
        raise ValueError("launch model configuration entries must be tables")
    return value


def _assign_histogram_starts(specs: list[dict[str, Any]]) -> None:
    start = 0
    for spec in specs:
        spec["hist_start"] = start
        start += int(spec["hist_count"])


def _concat(values: list[np.ndarray]) -> np.ndarray:
    if not values:
        return np.asarray([], dtype=np.float64)
    nonempty = [np.asarray(value, dtype=np.float64) for value in values if np.asarray(value).size]
    if not nonempty:
        return np.asarray([], dtype=np.float64)
    return np.concatenate(nonempty).astype(np.float64, copy=False)


def _sample_histogram_1d(
    edges: np.ndarray,
    cdf: np.ndarray,
    start: int,
    count: int,
    rng: np.random.Generator,
) -> float:
    if count <= 0:
        return 0.0
    local_cdf = cdf[start : start + count]
    index = int(np.searchsorted(local_cdf, float(rng.random()), side="left"))
    index = min(max(index, 0), count - 1)
    edge_start = 2 * (start + index)
    return float(rng.uniform(edges[edge_start], edges[edge_start + 1]))


def _sample_angle_histogram(
    table: LaunchModelTable,
    slot: int,
    rng: np.random.Generator,
) -> tuple[float, float]:
    count = int(table.angle_histogram_count[slot])
    if count <= 0:
        return 0.0, 0.0
    start = int(table.angle_histogram_start[slot])
    local_cdf = table.angle_histogram_cdf[start : start + count]
    flat = int(np.searchsorted(local_cdf, float(rng.random()), side="left"))
    flat = min(max(flat, 0), count - 1)
    edge_start = 2 * (start + flat)
    return (
        float(rng.uniform(table.angle_theta_edges[edge_start], table.angle_theta_edges[edge_start + 1])),
        float(rng.uniform(table.angle_phi_edges[edge_start], table.angle_phi_edges[edge_start + 1])),
    )


def _unit_vector(vector: np.ndarray) -> np.ndarray:
    norm = float(np.linalg.norm(vector))
    if norm <= 0.0:
        return np.asarray([0.0, 0.0, 1.0], dtype=np.float64)
    return np.ascontiguousarray(vector / norm, dtype=np.float64)


def _direction_from_angles(normal: np.ndarray, theta: float, phi: float) -> np.ndarray:
    u, v = _tangent_basis(normal)
    direction = np.cos(theta) * normal + np.sin(theta) * np.cos(phi) * u + np.sin(theta) * np.sin(phi) * v
    return _unit_vector(direction)


def _tangent_basis(normal: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    reference = np.asarray([1.0, 0.0, 0.0], dtype=np.float64)
    if abs(float(np.dot(normal, reference))) > 0.9:
        reference = np.asarray([0.0, 1.0, 0.0], dtype=np.float64)
    u = _unit_vector(np.cross(normal, reference))
    v = _unit_vector(np.cross(normal, u))
    return u, v


def _decode_strings(values: np.ndarray) -> list[str]:
    return [value.decode("utf-8") if isinstance(value, bytes) else str(value) for value in values]


def _name_from_code(mapping: dict[int, str], code: object, label: str) -> str:
    try:
        return mapping[int(code)]
    except KeyError as exc:
        raise ValueError(f"unsupported {label} launch model distribution code: {int(code)}") from exc


__all__ = [
    "ANGLE_DISTRIBUTION_CODES",
    "ANGLE_DISTRIBUTION_NAMES",
    "LaunchModelTable",
    "SPEED_DISTRIBUTION_CODES",
    "SPEED_DISTRIBUTION_NAMES",
]
