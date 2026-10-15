from __future__ import annotations

from pathlib import Path
from typing import Union

import h5py
import numpy as np

from drift.io.release_launch_model import ANGLE_DISTRIBUTION_NAMES
from drift.io.release_launch_model import SPEED_DISTRIBUTION_NAMES
from drift.io.hdf5_schema_common import decode_attr as _decode_attr
from drift.io.hdf5_schema_common import require_dataset as _require_dataset
from drift.io.hdf5_schema_common import require_group as _require_group
from drift.io.hdf5_schema_common import require_rank as _require_rank
from drift.io.hdf5_schema_common import validate_product_metadata as _validate_product_metadata


def validate_release_kernels_schema(path: Union[str, Path]) -> None:
    with h5py.File(path, "r") as handle:
        _validate_product_metadata(handle, "drift.release_kernels", "release_kernels.h5")
        _require_group(handle, "release")
        release = handle["release"]
        for name in [
            "face_id",
            "source_position",
            "source_normal",
            "source_area",
            "size_bin",
            "J_emit",
            "source_weight",
            "launch_height",
            "radius",
        ]:
            _require_dataset(release, name)
        face = release["face_id"]
        source_position = release["source_position"]
        source_normal = release["source_normal"]
        source_area = release["source_area"]
        size = release["size_bin"]
        radius = release["radius"]
        _require_rank(face, 1, "/release/face_id")
        _require_rank(source_position, 2, "/release/source_position")
        _require_rank(source_normal, 2, "/release/source_normal")
        _require_rank(source_area, 1, "/release/source_area")
        _require_rank(size, 1, "/release/size_bin")
        _require_rank(radius, 1, "/release/radius")
        nface = face.shape[0]
        nsize = size.shape[0]
        if source_position.shape != (nface, 3):
            raise ValueError(f"/release/source_position must have shape ({nface}, 3); got {source_position.shape}")
        if source_normal.shape != (nface, 3):
            raise ValueError(f"/release/source_normal must have shape ({nface}, 3); got {source_normal.shape}")
        if source_area.shape != (nface,):
            raise ValueError(f"/release/source_area must have shape ({nface},); got {source_area.shape}")
        source_area_values = np.asarray(source_area, dtype=np.float64)
        if np.any(~np.isfinite(source_area_values)) or np.any(source_area_values < 0.0):
            raise ValueError("/release/source_area must be finite and non-negative")
        if radius.shape != (nsize,):
            raise ValueError(f"/release/radius must have shape ({nsize},); got {radius.shape}")
        for name in ["J_emit", "source_weight", "launch_height"]:
            if release[name].shape != (nface, nsize):
                raise ValueError(f"/release/{name} must have shape ({nface}, {nsize}); got {release[name].shape}")
        if "radius_edges" in release and release["radius_edges"].shape != (nsize + 1,):
            raise ValueError(f"/release/radius_edges must have shape ({nsize + 1},)")
        sampling = _decode_attr(release.attrs.get("radius_sampling"), "bin_center")
        if sampling not in {"bin_center", "uniform", "log_uniform"}:
            raise ValueError(f"unsupported /release radius_sampling: {sampling}")

        _require_group(handle, "representatives")
        representatives = handle["representatives"]
        for name in ["representative_id", "face_id"]:
            _require_dataset(representatives, name)
        _require_rank(representatives["representative_id"], 1, "/representatives/representative_id")
        _require_rank(representatives["face_id"], 1, "/representatives/face_id")
        nrep = representatives["representative_id"].shape[0]
        if representatives["face_id"].shape != (nrep,):
            raise ValueError(f"/representatives/face_id must have shape ({nrep},)")
        for group_name in ["velocity", "charge"]:
            _require_group(representatives, group_name)
            group = representatives[group_name]
            _require_dataset(group, "value")
            if group["value"].shape != (nrep, nsize):
                raise ValueError(f"/representatives/{group_name}/value must have shape ({nrep}, {nsize})")
        if "surface_potential" in representatives["charge"]:
            potential = np.asarray(representatives["charge/surface_potential"])
            if potential.shape != (nrep, nsize) or np.any(~np.isfinite(potential)):
                raise ValueError("/representatives/charge/surface_potential must be finite with shape (nrep, nsize)")
        _require_group(representatives, "direction")
        _validate_direction_distribution(representatives["direction"], "/representatives/direction")

        _require_group(handle, "assignment")
        assignment = handle["assignment"]
        for name in ["face_id", "representative_id", "rank", "weight", "distance"]:
            _require_dataset(assignment, name)
            _require_rank(assignment[name], 1, f"/assignment/{name}")
        nassign = assignment["face_id"].shape[0]
        for name in ["representative_id", "rank", "weight", "distance"]:
            if assignment[name].shape != (nassign,):
                raise ValueError(f"/assignment/{name} must have shape ({nassign},)")

        if "diagnostics" in release:
            _validate_release_diagnostics(release["diagnostics"], nface, nsize)
        if "launch_model_id" in release or "launch_models" in handle:
            _validate_launch_models(handle, release, nface)


def _validate_direction_distribution(group: object, path: str) -> None:
    representation = _decode_attr(group.attrs.get("representation"), "")
    if representation not in {"surface_normal", "cone", "histogram"}:
        raise ValueError(f"{path} has unsupported distribution representation: {representation}")
    if representation == "surface_normal":
        return
    if representation == "cone":
        if "theta_rms" not in group.attrs:
            raise ValueError(f"{path} cone distribution requires theta_rms attr")
        if float(group.attrs["theta_rms"]) < 0.0:
            raise ValueError(f"{path} cone theta_rms must be non-negative")
        return
    _require_dataset(group, "theta_bin_edges")
    _require_dataset(group, "phi_bin_edges")
    _require_dataset(group, "pdf")
    theta = group["theta_bin_edges"]
    phi = group["phi_bin_edges"]
    pdf = group["pdf"]
    _require_rank(theta, 1, f"{path}/theta_bin_edges")
    _require_rank(phi, 1, f"{path}/phi_bin_edges")
    if theta.shape[0] < 2 or phi.shape[0] < 2:
        raise ValueError(f"{path} histogram requires at least one theta and phi bin")
    theta_values = np.asarray(theta, dtype=np.float64)
    phi_values = np.asarray(phi, dtype=np.float64)
    pdf_values = np.asarray(pdf, dtype=np.float64)
    if np.any(np.diff(theta_values) <= 0.0) or np.any(np.diff(phi_values) <= 0.0):
        raise ValueError(f"{path} histogram edges must be strictly increasing")
    if pdf.shape != (theta.shape[0] - 1, phi.shape[0] - 1):
        raise ValueError(f"{path}/pdf must match theta and phi bin edges")
    if np.any(pdf_values < 0.0) or float(np.sum(pdf_values)) <= 0.0:
        raise ValueError(f"{path}/pdf must be non-negative with positive sum")


def _validate_release_diagnostics(group: object, nface: int, nsize: int) -> None:
    face_size = {
        "F_adh_mean",
        "W_adh_mean",
        "R_star_adh",
        "adhesion_contact_count",
        "adhesion_peel_factor",
        "W_elec_mean",
        "W_barrier_mean",
        "W_gravity_mean",
        "W_release_mean",
        "Q_crit_mean",
        "t_charge_mean",
        "launch_probability",
        "J_emit_charging_weight",
        "release_margin",
        "v0_mean",
        "launch_probability_mc",
        "t_charge_mc_mean",
        "Q_crit_mc_mean",
        "W_barrier_mc_mean",
        "W_release_mc_mean",
    }
    sample_size = {
        "v0_samples",
        "release_sample_weight",
        "t_charge_samples",
        "Q_crit_samples",
        "W_barrier_samples",
        "W_release_samples",
    }
    for name in group.keys():
        dataset = group[name]
        if name in face_size and dataset.shape != (nface, nsize):
            raise ValueError(f"/release/diagnostics/{name} must have shape ({nface}, {nsize})")
        if name in sample_size:
            _require_rank(dataset, 2, f"/release/diagnostics/{name}")
            if dataset.shape[1] != nsize:
                raise ValueError(f"/release/diagnostics/{name} second dimension must be {nsize}")


def _validate_launch_models(handle: h5py.File, release: h5py.Group, nface: int) -> None:
    _require_dataset(release, "launch_model_id")
    _require_rank(release["launch_model_id"], 1, "/release/launch_model_id")
    if release["launch_model_id"].shape != (nface,):
        raise ValueError(f"/release/launch_model_id must have shape ({nface},)")
    _require_group(handle, "launch_models")
    launch_models = handle["launch_models"]
    for name in ["model_id", "name"]:
        _require_dataset(launch_models, name)
        _require_rank(launch_models[name], 1, f"/launch_models/{name}")
    nmodel = launch_models["model_id"].shape[0]
    if launch_models["name"].shape != (nmodel,):
        raise ValueError(f"/launch_models/name must have shape ({nmodel},)")
    model_ids = np.asarray(launch_models["model_id"], dtype=np.int64)
    launch_model_id = np.asarray(release["launch_model_id"], dtype=np.int64)
    if np.any(launch_model_id < 0) or np.any(launch_model_id >= nmodel):
        raise ValueError("/release/launch_model_id contains model ids outside /launch_models/model_id")
    if not np.array_equal(model_ids, np.arange(nmodel, dtype=np.int64)):
        raise ValueError("/launch_models/model_id must be contiguous zero-based ids")

    _validate_launch_model_kind_group(
        launch_models,
        "speed",
        nmodel,
        set(SPEED_DISTRIBUTION_NAMES),
        required_real=("param1", "param2", "param3"),
        required_int=("histogram_start", "histogram_count"),
        flattened=("histogram_bin_edges", "histogram_cdf"),
    )
    _validate_launch_model_kind_group(
        launch_models,
        "angle",
        nmodel,
        set(ANGLE_DISTRIBUTION_NAMES),
        required_real=("param1", "param2"),
        required_int=("histogram_start", "histogram_count"),
        flattened=("theta_bin_edges", "phi_bin_edges", "histogram_cdf"),
    )


def _validate_launch_model_kind_group(
    launch_models: h5py.Group,
    group_name: str,
    nmodel: int,
    supported_codes: set[int],
    *,
    required_real: tuple[str, ...],
    required_int: tuple[str, ...],
    flattened: tuple[str, ...],
) -> None:
    _require_group(launch_models, group_name)
    group = launch_models[group_name]
    _require_dataset(group, "distribution_code")
    _require_rank(group["distribution_code"], 1, f"/launch_models/{group_name}/distribution_code")
    if group["distribution_code"].shape != (nmodel,):
        raise ValueError(f"/launch_models/{group_name}/distribution_code must have shape ({nmodel},)")
    codes = np.asarray(group["distribution_code"], dtype=np.int64)
    missing = sorted(set(int(code) for code in codes) - supported_codes)
    if missing:
        raise ValueError(f"/launch_models/{group_name}/distribution_code has unsupported code: {missing[0]}")
    for name in required_real:
        _require_dataset(group, name)
        _require_rank(group[name], 1, f"/launch_models/{group_name}/{name}")
        if group[name].shape != (nmodel,):
            raise ValueError(f"/launch_models/{group_name}/{name} must have shape ({nmodel},)")
        values = np.asarray(group[name], dtype=np.float64)
        if np.any(~np.isfinite(values)):
            raise ValueError(f"/launch_models/{group_name}/{name} must be finite")
    for name in required_int:
        _require_dataset(group, name)
        _require_rank(group[name], 1, f"/launch_models/{group_name}/{name}")
        if group[name].shape != (nmodel,):
            raise ValueError(f"/launch_models/{group_name}/{name} must have shape ({nmodel},)")
    for name in flattened:
        _require_dataset(group, name)
        _require_rank(group[name], 1, f"/launch_models/{group_name}/{name}")
    starts = np.asarray(group["histogram_start"], dtype=np.int64)
    counts = np.asarray(group["histogram_count"], dtype=np.int64)
    if np.any(starts < 0) or np.any(counts < 0):
        raise ValueError(f"/launch_models/{group_name}/histogram_start/count must be non-negative")
    total_count = int(np.sum(counts))
    expected_start = 0
    for start, count in zip(starts, counts):
        if int(start) != expected_start:
            raise ValueError(f"/launch_models/{group_name}/histogram_start/count must define contiguous ranges")
        expected_start += int(count)
    if group_name == "speed":
        if group["histogram_bin_edges"].shape != (2 * total_count,):
            raise ValueError("/launch_models/speed/histogram_bin_edges must store paired bin edges")
        if group["histogram_cdf"].shape != (total_count,):
            raise ValueError("/launch_models/speed/histogram_cdf must have one value per histogram bin")
    if group_name == "angle":
        if group["theta_bin_edges"].shape != (2 * total_count,):
            raise ValueError("/launch_models/angle/theta_bin_edges must store paired bin edges")
        if group["phi_bin_edges"].shape != (2 * total_count,):
            raise ValueError("/launch_models/angle/phi_bin_edges must store paired bin edges")
        if group["histogram_cdf"].shape != (total_count,):
            raise ValueError("/launch_models/angle/histogram_cdf must have one value per histogram bin")


__all__ = ["validate_release_kernels_schema"]
