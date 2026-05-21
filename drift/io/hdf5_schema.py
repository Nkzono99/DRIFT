from __future__ import annotations

from pathlib import Path
from typing import Union

import h5py
import numpy as np

from drift.io.metadata import SCHEMA_STATUS, SCHEMA_VERSION, UNIT_SYSTEM

PARTICLE_STATUS_VALUES = {"active", "escaped", "impacted", "stuck", "terminated", "failed"}
GRID_ACCUMULATION_DATASETS = [
    "generated_count",
    "generated_charge",
    "generated_volume",
    "impact_count",
    "impact_charge",
    "impact_volume",
    "impact_speed_moment",
]


def validate_field_snapshot_schema(path: Union[str, Path]) -> None:
    with h5py.File(path, "r") as handle:
        _validate_product_metadata(handle, "drift.field_snapshot", "field_snapshot.h5")
        _require_group(handle, "grid")
        grid = handle["grid"]
        for name in ["x", "y", "z", "phi", "Ex", "Ey", "Ez"]:
            _require_dataset(grid, name)
        shape = (grid["x"].shape[0], grid["y"].shape[0], grid["z"].shape[0])
        for name in ["phi", "Ex", "Ey", "Ez"]:
            if grid[name].shape != shape:
                raise ValueError(f"/grid/{name} must have shape {shape}; got {grid[name].shape}")
        magnetic_names = ["Bx", "By", "Bz"]
        present_magnetic = [name in grid for name in magnetic_names]
        if any(present_magnetic) and not all(present_magnetic):
            raise ValueError("/grid/Bx, /grid/By, and /grid/Bz must be present together")
        for name in magnetic_names:
            if name in grid and grid[name].shape != shape:
                raise ValueError(f"/grid/{name} must have shape {shape}; got {grid[name].shape}")
        for name in ["Ex_offset", "Ey_offset", "Ez_offset", "Bx_offset", "By_offset", "Bz_offset", "periodic_axes"]:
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

        if "geometry" in handle and "finbound" in handle["geometry"]:
            finbound = handle["geometry/finbound"]
            for name in ["kind", "tag", "params"]:
                _require_dataset(finbound, name)
            nprimitive = finbound["kind"].shape[0]
            if finbound["tag"].shape != (nprimitive,):
                raise ValueError("/geometry/finbound/tag must match kind shape")
            if finbound["params"].shape != (nprimitive, 12):
                raise ValueError(
                    f"/geometry/finbound/params must have shape ({nprimitive}, 12); got {finbound['params'].shape}"
                )
            if "primitive_id" in finbound and finbound["primitive_id"].shape != (nprimitive,):
                raise ValueError("/geometry/finbound/primitive_id must match kind shape")


def validate_charging_lut_schema(path: Union[str, Path]) -> None:
    with h5py.File(path, "r") as handle:
        _validate_product_metadata(handle, "drift.charging_lut", "charging_lut.h5")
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
        for name in ["j_photo", "j_total"]:
            if name in group and group[name].shape != j_e.shape:
                raise ValueError(f"/charging_lut/{name} must have the same shape as /charging_lut/j_e")
        for name in ["tau_Q", "psi_eq"]:
            if name in group:
                _require_node_or_node_size(group[name], node_count, f"/charging_lut/{name}")
        if "equilibrium_status" in group and group["equilibrium_status"].shape != (node_count,):
            raise ValueError(f"/charging_lut/equilibrium_status must have shape ({node_count},)")
        if "statistical_error" in group and group["statistical_error"].shape != j_e.shape:
            raise ValueError("/charging_lut/statistical_error must have the same shape as /charging_lut/j_e")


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
        _require_group(representatives, "direction")
        _validate_distribution(
            representatives["direction"],
            "/representatives/direction",
            {"surface_normal", "cone", "histogram"},
        )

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


def validate_beach_charge_history_schema(path: Union[str, Path]) -> None:
    with h5py.File(path, "r") as handle:
        _validate_product_metadata(handle, "drift.beach_charge_history", "beach_charge_history.h5")
        _require_group(handle, "time")
        _require_group(handle, "mesh")
        _require_group(handle, "charge_history")

        time = handle["time"]
        mesh = handle["mesh"]
        charge = handle["charge_history"]
        _require_dataset(time, "t")
        for name in ["node_position", "element_connectivity", "element_area", "object_id"]:
            _require_dataset(mesh, name)
        for name in ["q_mesh", "phi_mesh"]:
            _require_dataset(charge, name)

        _require_rank(time["t"], 1, "/time/t")
        _require_rank(mesh["node_position"], 2, "/mesh/node_position")
        _require_rank(mesh["element_connectivity"], 2, "/mesh/element_connectivity")
        _require_rank(mesh["element_area"], 1, "/mesh/element_area")
        _require_rank(mesh["object_id"], 1, "/mesh/object_id")
        if mesh["node_position"].shape[1] != 3:
            raise ValueError("/mesh/node_position must have shape (node, 3)")
        nelem = mesh["element_area"].shape[0]
        if mesh["element_connectivity"].shape[0] != nelem:
            raise ValueError("/mesh/element_connectivity first dimension must match /mesh/element_area")
        if mesh["object_id"].shape != (nelem,):
            raise ValueError(f"/mesh/object_id must have shape ({nelem},); got {mesh['object_id'].shape}")
        expected_charge_shape = (time["t"].shape[0], nelem)
        for name in ["q_mesh", "phi_mesh"]:
            if charge[name].shape != expected_charge_shape:
                raise ValueError(
                    f"/charge_history/{name} must have shape {expected_charge_shape}; got {charge[name].shape}"
                )

        if "object" in handle:
            _validate_beach_object_metadata(handle["object"], nelem)
        if "snapshots" in handle:
            snapshots = handle["snapshots"]
            _require_dataset(snapshots, "selected_snapshot_ids")
            _require_rank(snapshots["selected_snapshot_ids"], 1, "/snapshots/selected_snapshot_ids")


def validate_dust_output_schema(path: Union[str, Path]) -> None:
    path = Path(path)
    if path.is_dir():
        with h5py.File(path / "dust_trajectories.h5", "r") as handle:
            _validate_product_metadata(handle, "drift.dust_output", "dust_trajectories.h5")
            _validate_particles_and_trajectory(handle)
        with h5py.File(path / "dust_flux.h5", "r") as handle:
            _validate_product_metadata(handle, "drift.dust_output", "dust_flux.h5")
            _validate_flux_groups(handle)
            _validate_record_groups(handle, flux=True)
        with h5py.File(path / "accumulation_map.h5", "r") as handle:
            _validate_product_metadata(handle, "drift.dust_output", "accumulation_map.h5")
            _validate_grid_accumulation(handle)
            _validate_record_groups(handle, flux=False)
        with h5py.File(path / "drift_diagnostics.h5", "r") as handle:
            _validate_product_metadata(handle, "drift.dust_output", "drift_diagnostics.h5")
            _validate_diagnostics(handle)
        return
    with h5py.File(path, "r") as handle:
        _validate_product_metadata(handle, "drift.dust_output", "dust_output.h5")
        _validate_particles_and_trajectory(handle)
        _validate_flux_groups(handle)
        _validate_grid_accumulation(handle)
        _validate_output_grid(handle)
        _validate_record_groups(handle, flux=True)
        _validate_diagnostics(handle)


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


def _validate_beach_object_metadata(group: object, nelem: int) -> None:
    for name in ["object_id", "object_name", "object_type", "target_flag"]:
        if name not in group:
            continue
        _require_rank(group[name], 1, f"/object/{name}")
    if "target_flag" in group:
        allowed_target_shapes = {(nelem,)}
        if "object_id" in group:
            allowed_target_shapes.add(group["object_id"].shape)
        if group["target_flag"].shape not in allowed_target_shapes:
            raise ValueError("/object/target_flag must be per element or match /object/object_id")


def _validate_particles_and_trajectory(handle: object) -> None:
    _require_group(handle, "particles")
    _require_group(handle, "trajectory")
    particles = handle["particles"]
    trajectory = handle["trajectory"]
    particle_fields = ["particle_id", "weight", "size", "mass", "source_face", "source_time", "status"]
    for name in particle_fields:
        _require_dataset(particles, name)
    nparticle = particles["particle_id"].shape[0]
    for name in particle_fields:
        if particles[name].shape != (nparticle,):
            raise ValueError(f"/particles/{name} must have shape ({nparticle},)")
    _validate_particle_statuses(particles["status"])

    trajectory_fields = ["record_count", "t", "x", "y", "z", "vx", "vy", "vz", "Q", "psi", "cell_id"]
    for name in trajectory_fields:
        _require_dataset(trajectory, name)
    if trajectory["record_count"].shape != (nparticle,):
        raise ValueError(f"/trajectory/record_count must have shape ({nparticle},)")
    record_shape = trajectory["t"].shape
    if len(record_shape) != 2 or record_shape[0] != nparticle:
        raise ValueError(f"/trajectory/t must have shape ({nparticle}, n_record)")
    for name in ["x", "y", "z", "vx", "vy", "vz", "Q", "psi", "cell_id"]:
        if trajectory[name].shape != record_shape:
            raise ValueError(f"/trajectory/{name} must have shape {record_shape}")


def _validate_particle_statuses(dataset: object) -> None:
    statuses = _decode_string_array(dataset[()])
    invalid = sorted({status for status in statuses if status not in PARTICLE_STATUS_VALUES})
    if invalid:
        allowed = ", ".join(sorted(PARTICLE_STATUS_VALUES))
        found = ", ".join(invalid)
        raise ValueError(f"/particles/status has unsupported value(s): {found}; allowed: {allowed}")


def _validate_flux_groups(handle: object) -> None:
    for name in ["dust_density", "dust_flux", "dust_charge_flux", "dust_volume_flux"]:
        _require_group(handle, name)
    density = handle["dust_density"]
    flux = handle["dust_flux"]
    charge_flux = handle["dust_charge_flux"]
    volume_flux = handle["dust_volume_flux"]
    for name in ["n_d", "rho_q", "solid_volume_fraction"]:
        _require_dataset(density, name)
    shape = density["n_d"].shape
    if len(shape) < 2:
        raise ValueError("/dust_density/n_d must have at least two dimensions")
    for name in ["rho_q", "solid_volume_fraction"]:
        if density[name].shape != shape:
            raise ValueError(f"/dust_density/{name} must have shape {shape}")
    for group, names in [
        (flux, ["Gamma_x", "Gamma_y", "Gamma_z"]),
        (charge_flux, ["Jx", "Jy", "Jz"]),
        (volume_flux, ["Vx", "Vy", "Vz"]),
    ]:
        for name in names:
            _require_dataset(group, name)
            if group[name].shape != shape:
                raise ValueError(f"{group.name}/{name} must have shape {shape}")


def _validate_grid_accumulation(handle: object) -> None:
    _require_group(handle, "grid_accumulation")
    group = handle["grid_accumulation"]
    base_shape = _grid_accumulation_base_shape(handle)
    for name in GRID_ACCUMULATION_DATASETS:
        _require_dataset(group, name)
        if group[name].shape != base_shape:
            raise ValueError(f"/grid_accumulation/{name} must have shape {base_shape}")


def _validate_output_grid(handle: object) -> None:
    if "grid" not in handle:
        return
    grid = handle["grid"]
    base_shape = _grid_accumulation_base_shape(handle)
    for axis, expected in zip(["x", "y", "z"], base_shape[:3], strict=True):
        _require_dataset(grid, axis)
        if grid[axis].shape != (expected,):
            raise ValueError(f"/grid/{axis} must have shape ({expected},)")


def _grid_accumulation_base_shape(handle: object) -> tuple[int, ...]:
    if "dust_density" in handle:
        _require_dataset(handle["dust_density"], "n_d")
        return handle["dust_density"]["n_d"].shape
    _require_group(handle, "grid_accumulation")
    group = handle["grid_accumulation"]
    first_name = GRID_ACCUMULATION_DATASETS[0]
    _require_dataset(group, first_name)
    return group[first_name].shape


def _validate_record_groups(handle: object, *, flux: bool) -> None:
    if "records" not in handle:
        return
    records = handle["records"]
    _validate_streamed_record_groups(handle, records, flux=flux)


def _validate_streamed_record_groups(handle: object, records: object, *, flux: bool) -> None:
    record_names = sorted(name for name in records if name.startswith("record_"))
    if not record_names:
        raise KeyError("missing required streamed record group: /records/record_######")
    flux_shape = None
    if flux:
        _require_group(handle, "dust_density")
        _require_dataset(handle["dust_density"], "n_d")
        flux_shape = handle["dust_density"]["n_d"].shape
    grid_shape = _grid_accumulation_base_shape(handle) if "grid_accumulation" in handle else None
    for record_name in record_names:
        record = records[record_name]
        _require_dataset(record, "step")
        if record["step"].shape != (1,):
            raise ValueError(f"/records/{record_name}/step must have shape (1,)")
        if flux:
            for group_name, names in [
                ("dust_density", ["n_d", "rho_q", "solid_volume_fraction"]),
                ("dust_flux", ["Gamma_x", "Gamma_y", "Gamma_z"]),
                ("dust_charge_flux", ["Jx", "Jy", "Jz"]),
                ("dust_volume_flux", ["Vx", "Vy", "Vz"]),
            ]:
                _require_group(record, group_name)
                group = record[group_name]
                for name in names:
                    _require_dataset(group, name)
                    if group[name].shape != flux_shape:
                        raise ValueError(f"/records/{record_name}/{group_name}/{name} must have shape {flux_shape}")
        if grid_shape is not None:
            _require_group(record, "grid_accumulation")
            grid = record["grid_accumulation"]
            for name in GRID_ACCUMULATION_DATASETS:
                _require_dataset(grid, name)
                if grid[name].shape != grid_shape:
                    raise ValueError(f"/records/{record_name}/grid_accumulation/{name} must have shape {grid_shape}")


def _validate_diagnostics(handle: object) -> None:
    _require_group(handle, "diagnostics")
    group = handle["diagnostics"]
    for name in [
        "total_emission_rate",
        "total_impact_rate",
        "total_escape_rate",
        "active_rate",
        "particle_conservation_error",
        "mean_flight_time",
        "mean_flight_distance",
        "mean_charge",
        "mean_velocity",
        "escape_boundary_name",
        "escape_boundary_count",
        "escape_boundary_charge",
    ]:
        _require_dataset(group, name)
    boundary_shape = group["escape_boundary_name"].shape
    if group["escape_boundary_count"].shape != boundary_shape:
        raise ValueError("/diagnostics/escape_boundary_count must match escape_boundary_name shape")
    if group["escape_boundary_charge"].shape != boundary_shape:
        raise ValueError("/diagnostics/escape_boundary_charge must match escape_boundary_name shape")


def _decode_attr(value: object, default: str) -> str:
    if value is None:
        return default
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


def _decode_string_array(value: object) -> list[str]:
    array = np.asarray(value).reshape(-1)
    return [
        item.decode("utf-8") if isinstance(item, bytes) else str(item)
        for item in array
    ]


def _validate_product_metadata(handle: object, schema: str, product: str) -> None:
    names = {"schema", "schema_version", "schema_status", "product", "unit_system"}
    for name in names:
        if name not in handle.attrs:
            raise ValueError(f"/ attr {name} is required")
    expected = {
        "schema": schema,
        "schema_version": SCHEMA_VERSION,
        "schema_status": SCHEMA_STATUS,
        "product": product,
        "unit_system": UNIT_SYSTEM,
    }
    for name, value in expected.items():
        observed = _decode_attr(handle.attrs[name], "")
        if observed != value:
            raise ValueError(f"/ attr {name} must be {value!r}; got {observed!r}")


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
        if float(group.attrs["theta_rms"]) < 0.0:
            raise ValueError(f"{path} cone theta_rms must be non-negative")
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
    "validate_beach_charge_history_schema",
    "validate_charging_lut_schema",
    "validate_dust_output_schema",
    "validate_field_snapshot_schema",
    "validate_release_kernels_schema",
]
