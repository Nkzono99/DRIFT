"""Sweep declarations, dotted keys, and deterministic TOML case serialization."""
from __future__ import annotations

import itertools
import json
import math
import re
import sysconfig
from functools import lru_cache
from pathlib import Path

from drift.config import section
from .state import config_fingerprint


def sweep_settings(config: dict) -> dict:
    settings = section(config, "sweep")
    if settings.keys() - {"name", "mode", "parameters"}:
        raise ValueError("[sweep] accepts only name, mode, parameters")
    name = settings.get("name", "")
    if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", name):
        raise ValueError("[sweep] name must be a single directory name using letters, digits, _ or -")
    mode = settings.get("mode", "grid")
    parameters = settings.get("parameters")
    expand_parameters(parameters, mode)
    return {"name": name, "mode": mode, "parameters": parameters}


def expand_parameters(parameters: dict, mode: str = "grid") -> list[dict]:
    if mode not in {"grid", "zip"}:
        raise ValueError("[sweep] mode must be grid or zip")
    if not isinstance(parameters, dict) or not parameters:
        raise ValueError("[sweep.parameters] requires at least one parameter list")
    for key, values in parameters.items():
        if not isinstance(values, list) or not values:
            raise ValueError(f"sweep key {key}: requires a nonempty list")
        try:
            config_fingerprint(values)
        except (ValueError, TypeError) as exc:
            raise ValueError(f"sweep key {key}: values must be finite TOML values") from exc
    keys = sorted(parameters)
    lists = [parameters[key] for key in keys]
    if mode == "zip" and len({len(values) for values in lists}) != 1:
        raise ValueError("[sweep] zip requires equal-length lists: " +
                         ", ".join(f"{key}={len(parameters[key])}" for key in keys))
    combinations = itertools.product(*lists) if mode == "grid" else zip(*lists)
    # Identical combinations describe one case, including repeated values in lists.
    unique = {}
    for values in combinations:
        row = dict(zip(keys, values))
        unique.setdefault(config_fingerprint(row), row)
    return list(unique.values())


@lru_cache(maxsize=1)
def runtime_schema() -> dict:
    source = Path(__file__).resolve().parents[2] / "schemas/drift_config.schema.json"
    installed = Path(sysconfig.get_path("data")) / "share/drift/schemas/drift_config.schema.json"
    path = source if source.is_file() else installed
    return json.loads(path.read_text(encoding="utf-8"))


# Optional release keys accepted by the existing builder/launch-model readers.
# Existing paths (including custom model names and BEACH postprocess options)
# are also accepted; tables themselves cannot be replaced by a sweep value.
_RELEASE_KEYS = {
    "dust": "size_bins density radius_sampling radius_edges",
    "source": "flux rate_model center_xy sigma_xy use_charging_lut_release_gate use_beach_charging_time",
    "source_geometry": "method max_sources",
    "launch": "speed charge charge_model use_beach_q_crit_charge speed_distribution speed_bin_edges speed_pdf "
              "speed_mean speed_sigma_ln speed_std charge_distribution charge_bin_edges charge_pdf charge_mean "
              "charge_sigma_ln charge_std direction direction_theta_rms_deg direction_theta_bin_edges "
              "direction_phi_bin_edges direction_pdf",
    "beach_postprocess": "target_object_id target_object_name launch_height_factor z_sweep_points",
    "adhesion": "model hamaker_constant contact_distance cutoff_distance roughness_factor contact_geometry "
                "contact_count peel_factor sigma_ln",
    "peeling": "model alpha beta min max mean",
    "energy_partition": "model alpha beta min max mean",
    "overcharge": "mode model f_over",
    "monte_carlo": "n_samples seed",
}
_MODEL_KEYS = {
    "speed": "distribution value speed mean speed_mean sigma_ln speed_sigma_ln mean_speed v_th thermal_speed "
             "energy_scale bin_edges speed_bin_edges pdf speed_pdf speed_distribution",
    "angle": "distribution direction power theta_rms_deg direction_theta_rms_deg theta_rms theta_bin_edges "
             "direction_theta_bin_edges phi_bin_edges direction_phi_bin_edges pdf direction_pdf",
    "local_selector": "kind illuminated_values shadow_values angle_bins",
}


def get_path(config: dict, parts: list[str]):
    value = config
    for part in parts:
        if not isinstance(value, dict) or part not in value:
            return None
        value = value[part]
    return value


def set_path(config: dict, parts: list[str], value) -> None:
    parent = config
    for part in parts[:-1]:
        if part not in parent:
            parent[part] = {}
        if not isinstance(parent[part], dict):
            raise ValueError(f"cannot traverse scalar key {'.'.join(parts)}")
        parent = parent[part]
    parent[parts[-1]] = value


def validate_key(key: str, values: list, runtime: dict, release: dict) -> None:
    if not isinstance(key, str) or not re.fullmatch(r"(?:[A-Za-z_][A-Za-z0-9_-]*\.){2,}[A-Za-z_][A-Za-z0-9_-]*", key):
        raise ValueError(f"sweep key {key}: expected release.<section>.<key> or drift.<section>.<key>")
    prefix, *parts = key.split(".")
    if prefix not in {"release", "drift"}:
        raise ValueError(f"sweep key {key}: prefix must be release. or drift.")
    base = runtime if prefix == "drift" else release
    existing = get_path(base, parts)
    node = None
    if prefix == "drift":
        # domain changes alter the uniform snapshot; photoemission changes OML/vdist LUTs.
        if (parts[0] in {"fields", "charging", "pipeline", "oml", "sweep", "domain", "photoemission", "beach_cases"}
                or parts[0].startswith(("vdist", "jobs"))):
            raise ValueError(f"sweep key {key}: section changes shared products or workflow controls")
        if parts in (["source", "release_kernels"], ["output", "directory"], ["output", "hdf5"]):
            raise ValueError(f"sweep key {key}: path is managed by the sweep")
        schema = runtime_schema()
        node = schema
        for part in parts:
            node = node.get("properties", {}).get(part) if isinstance(node, dict) else None
        known = isinstance(node, dict)
    else:
        known = len(parts) == 2 and parts[1] in _RELEASE_KEYS.get(parts[0], "").split()
        if len(parts) == 4 and parts[0] == "launch" and parts[1] != "local_selector":
            known = parts[3] in _MODEL_KEYS.get(parts[2], "").split()
        if len(parts) == 3 and parts[:2] == ["launch", "local_selector"]:
            known = parts[2] in _MODEL_KEYS["local_selector"].split()
    if isinstance(existing, dict) or (isinstance(node, dict) and node.get("type") == "object"):
        raise ValueError(f"sweep key {key}: parameters must address a value, not a table")
    if existing is None and not known:
        raise ValueError(f"sweep key {key}: unknown key")
    for value in values:
        if isinstance(value, dict):
            raise ValueError(f"sweep key {key}: table replacement is unsupported")
        if node is not None:
            _validate_value(value, node, runtime_schema(), key)
        elif existing is not None:
            expected = {"type": "boolean" if isinstance(existing, bool) else
                        "number" if isinstance(existing, (int, float)) else
                        "array" if isinstance(existing, list) else "string"}
            _validate_value(value, expected, {}, key)
        # Check traversal even for absent optional keys.
        parent = base
        for part in parts[:-1]:
            parent = parent.get(part, {})
            if not isinstance(parent, dict):
                raise ValueError(f"sweep key {key}: path traverses a scalar")


def _validate_value(value, node: dict, schema: dict, key: str) -> None:
    if "$ref" in node:
        node = schema["definitions"][node["$ref"].rsplit("/", 1)[-1]]
    kind = node.get("type")
    valid = {"number": isinstance(value, (int, float)) and not isinstance(value, bool),
             "integer": type(value) is int, "boolean": type(value) is bool,
             "string": isinstance(value, str), "array": isinstance(value, list)}
    if kind in valid and not valid[kind]:
        raise ValueError(f"sweep key {key}: expected {kind}, got {value!r}")
    if "enum" in node and value not in node["enum"]:
        raise ValueError(f"sweep key {key}: expected one of {node['enum']}")
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        if not math.isfinite(value):
            raise ValueError(f"sweep key {key}: value must be finite")
        for bound, strict, lower in (("minimum", False, True), ("maximum", False, False),
                                     ("exclusiveMinimum", True, True), ("exclusiveMaximum", True, False)):
            if bound in node:
                limit = node[bound]
                bad = (value <= limit if strict else value < limit) if lower else (value >= limit if strict else value > limit)
                if bad:
                    raise ValueError(f"sweep key {key}: violates {bound}={limit}")
    if isinstance(value, list):
        if len(value) < node.get("minItems", 0) or len(value) > node.get("maxItems", math.inf):
            raise ValueError(f"sweep key {key}: invalid array length")
        for item in value:
            _validate_value(item, node.get("items", {}), schema, key)


def write_toml(path: Path, config: dict) -> None:
    """Serialize TOML tables, quoted dotted parameter names, and array tables."""
    lines = []

    def quote(key):
        return key if re.fullmatch(r"[A-Za-z0-9_-]+", key) else json.dumps(key)

    def scalar(value):
        if isinstance(value, list):
            return "[" + ", ".join(scalar(item) for item in value) + "]"
        if isinstance(value, dict):
            return "{ " + ", ".join(quote(k) + " = " + scalar(v) for k, v in value.items()) + " }"
        return json.dumps(value, ensure_ascii=False, allow_nan=False)

    def table(values, parts):
        for key, value in values.items():
            if not isinstance(value, dict):
                lines.append(quote(key) + " = " + scalar(value))
        for key, value in values.items():
            if isinstance(value, dict):
                child = [*parts, key]
                lines.extend(["", "[" + ".".join(quote(part) for part in child) + "]"])
                table(value, child)

    table(config, [])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
