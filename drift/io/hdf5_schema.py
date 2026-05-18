from __future__ import annotations

from pathlib import Path
from typing import Union

import numpy as np


def _require_h5py():
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required for DRIFT HDF5 products") from exc
    return h5py


def validate_field_snapshot_schema(path: Union[str, Path]) -> None:
    h5py = _require_h5py()
    with h5py.File(path, "r") as handle:
        _require_group(handle, "grid")
        grid = handle["grid"]
        for name in ["x", "y", "z", "phi", "Ex", "Ey", "Ez"]:
            _require_dataset(grid, name)
        shape = (grid["x"].shape[0], grid["y"].shape[0], grid["z"].shape[0])
        for name in ["phi", "Ex", "Ey", "Ez"]:
            if grid[name].shape != shape:
                raise ValueError(f"/grid/{name} must have shape {shape}; got {grid[name].shape}")
        for name in ["Ex_offset", "Ey_offset", "Ez_offset", "periodic_axes"]:
            if name in grid.attrs and np.asarray(grid.attrs[name]).shape != (3,):
                raise ValueError(f"/grid attr {name} must have shape (3,)")
        for name in ["field_boundary_mode", "particle_boundary_mode", "potential_boundary_mode"]:
            if name in grid.attrs and np.asarray(grid.attrs[name]).shape != (3,):
                raise ValueError(f"/grid attr {name} must have shape (3,)")

        _require_group(handle, "surface")
        surface = handle["surface"]
        for name in [
            "vertices",
            "faces",
            "face_center",
            "face_area",
            "face_normal",
            "surface_phi",
            "surface_charge_density",
            "illumination_flag",
            "solar_incidence_angle",
        ]:
            _require_dataset(surface, name)
        nface = surface["faces"].shape[0]
        _require_rank(surface["vertices"], 2, "/surface/vertices")
        _require_rank(surface["faces"], 2, "/surface/faces")
        for name in ["face_center", "face_normal"]:
            if surface[name].shape != (nface, 3):
                raise ValueError(f"/surface/{name} must have shape ({nface}, 3); got {surface[name].shape}")
        for name in ["face_area", "surface_phi", "surface_charge_density", "illumination_flag", "solar_incidence_angle"]:
            if surface[name].shape != (nface,):
                raise ValueError(f"/surface/{name} must have shape ({nface},); got {surface[name].shape}")

        if "charge" in handle:
            charge = handle["charge"]
            for name in ["space_charge_density", "accumulated_charge_density"]:
                if name in charge and charge[name].shape != shape:
                    raise ValueError(f"/charge/{name} must have shape {shape}; got {charge[name].shape}")


def validate_charging_lut_schema(path: Union[str, Path]) -> None:
    h5py = _require_h5py()
    with h5py.File(path, "r") as handle:
        _require_group(handle, "charging_lut")
        group = handle["charging_lut"]
        for name in ["psi_grid", "j_e", "j_i"]:
            _require_dataset(group, name)
        psi = group["psi_grid"]
        j_e = group["j_e"]
        j_i = group["j_i"]
        if psi.ndim != 1:
            raise ValueError("/charging_lut/psi_grid must be 1D")
        if j_e.ndim != 2 or j_e.shape[1] != psi.shape[0]:
            raise ValueError("/charging_lut/j_e must have shape (node, psi)")
        if j_i.shape != j_e.shape:
            raise ValueError("/charging_lut/j_i must have the same shape as /charging_lut/j_e")
        node_count = j_e.shape[0]
        for name in ["tau_Q", "psi_eq"]:
            if name in group:
                _require_node_or_node_size(group[name], node_count, f"/charging_lut/{name}")
        if "statistical_error" in group and group["statistical_error"].shape != j_e.shape:
            raise ValueError("/charging_lut/statistical_error must have the same shape as /charging_lut/j_e")


def validate_release_kernel_schema(path: Union[str, Path]) -> None:
    h5py = _require_h5py()
    with h5py.File(path, "r") as handle:
        _require_group(handle, "release")
        release = handle["release"]
        for name in ["face_id", "size_bin", "J_emit", "source_weight", "launch_height", "radius"]:
            _require_dataset(release, name)
        face = release["face_id"]
        size = release["size_bin"]
        radius = release["radius"]
        _require_rank(face, 1, "/release/face_id")
        _require_rank(size, 1, "/release/size_bin")
        _require_rank(radius, 1, "/release/radius")
        nface = face.shape[0]
        nsize = size.shape[0]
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

        for name, allowed in [
            ("velocity", {"constant", "histogram", "lognormal", "normal"}),
            ("direction", {"surface_normal", "cone", "histogram"}),
            ("charge", {"constant", "histogram", "normal", "lognormal"}),
        ]:
            _require_group(release, name)
            _validate_distribution(release[name], f"/release/{name}", allowed)

        if "diagnostics" in release:
            _validate_release_diagnostics(release["diagnostics"], nface, nsize)


def _require_group(handle: object, name: str) -> None:
    if name not in handle:
        raise KeyError(f"missing required group: /{name}")


def _require_dataset(group: object, name: str) -> None:
    if name not in group:
        raise KeyError(f"missing required dataset: {group.name}/{name}")


def _require_rank(dataset: object, rank: int, path: str) -> None:
    if dataset.ndim != rank:
        raise ValueError(f"{path} must be rank {rank}; got rank {dataset.ndim}")


def _require_node_or_node_size(dataset: object, node_count: int, path: str) -> None:
    if dataset.ndim == 1 and dataset.shape[0] == node_count:
        return
    if dataset.ndim == 2 and dataset.shape[0] == node_count:
        return
    raise ValueError(f"{path} must have shape (node,) or (node, size_bin)")


def _decode_attr(value: object, default: str) -> str:
    if value is None:
        return default
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


def _validate_distribution(group: object, path: str, allowed: set[str]) -> None:
    representation = _decode_attr(group.attrs.get("representation"), "")
    if representation not in allowed:
        raise ValueError(f"{path} has unsupported distribution representation: {representation}")
    if representation == "constant":
        _require_dataset(group, "value")
    elif representation == "histogram":
        if path.endswith("/direction"):
            _require_dataset(group, "theta_bin_edges")
            _require_dataset(group, "phi_bin_edges")
            _require_dataset(group, "pdf")
            theta = group["theta_bin_edges"]
            phi = group["phi_bin_edges"]
            pdf = group["pdf"]
            _require_rank(theta, 1, f"{path}/theta_bin_edges")
            _require_rank(phi, 1, f"{path}/phi_bin_edges")
            if pdf.shape != (theta.shape[0] - 1, phi.shape[0] - 1):
                raise ValueError(f"{path}/pdf must match theta and phi bin edges")
            return
        _require_dataset(group, "bin_edges")
        _require_dataset(group, "pdf")
        edges = group["bin_edges"]
        pdf = group["pdf"]
        _require_rank(edges, 1, f"{path}/bin_edges")
        _require_rank(pdf, 1, f"{path}/pdf")
        if edges.shape[0] != pdf.shape[0] + 1:
            raise ValueError(f"{path} histogram bin_edges must have one more item than pdf")
    elif representation == "surface_normal":
        return
    elif representation == "cone":
        if "theta_rms" not in group.attrs:
            raise ValueError(f"{path} cone distribution requires theta_rms attr")
    elif representation in {"lognormal", "normal"}:
        return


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


__all__ = [
    "validate_charging_lut_schema",
    "validate_field_snapshot_schema",
    "validate_release_kernel_schema",
]
