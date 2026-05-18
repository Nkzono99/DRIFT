from __future__ import annotations

from pathlib import Path
from typing import Any, Optional

import numpy as np

from drift.accumulation.flux_grid import accumulate_flux_grid
from drift.accumulation.surface_map import accumulate_surface_impacts
from drift.analysis.diagnostics import compute_diagnostics
from drift.charging.equilibrium import EquilibriumChargingModel
from drift.charging.raycast_photoemission import PhotoelectronRaycastModel
from drift.io.charging_lut import ChargingLUT
from drift.io.field_snapshot import FieldSnapshot
from drift.io.hdf5_schema import (
    validate_charging_lut_schema,
    validate_field_snapshot_schema,
    validate_release_kernel_schema,
)
from drift.io.output import write_dust_output, write_split_outputs
from drift.io.release_kernel import ReleaseKernel
from drift.trajectory.integrator import TrajectoryRunConfig, run_batch


def _load_toml(path: str) -> dict[str, Any]:
    try:
        import tomllib
    except ImportError:
        import tomli as tomllib
    with open(path, "rb") as handle:
        return tomllib.load(handle)


def _section(config: dict[str, Any], name: str) -> dict[str, Any]:
    value = config.get(name, {})
    if not isinstance(value, dict):
        raise ValueError(f"[{name}] must be a table")
    return value


def _gravity(config: dict[str, Any]) -> np.ndarray:
    forces = _section(config, "forces")
    if not bool(forces.get("gravity", True)):
        return np.zeros(3, dtype=np.float64)
    gravity = _section(config, "gravity")
    return np.asarray(gravity.get("acceleration", [0.0, 0.0, -1.62]), dtype=np.float64)


def _force_options(config: dict[str, Any]) -> dict[str, Any]:
    forces = _section(config, "forces")
    step = forces.get("polarization_step")
    ion_drag_config = _section(config, "ion_drag")
    ion_drag = bool(forces.get("ion_drag", ion_drag_config.get("enabled", False)))
    ion_drag_density = _option_float(
        forces,
        ion_drag_config,
        ("ion_drag_density", "ion_density", "density", "n_i"),
        default=0.0,
    )
    if ion_drag and ion_drag_density <= 0.0:
        raise ValueError("[ion_drag].ion_density must be positive when [forces].ion_drag is true")
    ion_drag_ion_mass = _option_float_or_none(
        forces,
        ion_drag_config,
        ("ion_drag_ion_mass", "ion_mass", "mass"),
    )
    if ion_drag_ion_mass is None:
        ion_drag_ion_mass = _ion_mass_from_amu(forces, ion_drag_config)
    if ion_drag and ion_drag_ion_mass <= 0.0:
        raise ValueError("[ion_drag].ion_mass must be positive when [forces].ion_drag is true")
    near_surface_config = _section(config, "near_surface")
    near_surface = bool(
        forces.get(
            "near_surface",
            forces.get("near_surface_correction", near_surface_config.get("enabled", False)),
        )
    )
    near_surface_debye_length = _option_float(
        forces,
        near_surface_config,
        ("near_surface_debye_length", "debye_length"),
        default=0.0,
    )
    near_surface_cutoff_distance = _option_float(
        forces,
        near_surface_config,
        ("near_surface_cutoff_distance", "cutoff_distance"),
        default=0.0,
    )
    if near_surface and near_surface_debye_length <= 0.0 and near_surface_cutoff_distance <= 0.0:
        raise ValueError(
            "[near_surface].debye_length or [near_surface].cutoff_distance must be positive "
            "when [forces].near_surface is true"
        )
    return {
        "electrostatic": bool(forces.get("electrostatic", True)),
        "polarization": bool(forces.get("polarization", False)),
        "polarization_factor": float(forces.get("polarization_factor", 1.0)),
        "polarization_step": None if step is None else float(step),
        "image_force": bool(forces.get("image_force", False)),
        "image_force_factor": float(forces.get("image_force_factor", 1.0)),
        "image_force_min_distance": float(forces.get("image_force_min_distance", 0.0)),
        "ion_drag": ion_drag,
        "ion_drag_density": ion_drag_density,
        "ion_drag_ion_mass": ion_drag_ion_mass,
        "ion_drag_velocity": _option_vector3(
            forces,
            ion_drag_config,
            ("ion_drag_velocity", "ion_velocity", "velocity"),
            default=[0.0, 0.0, 0.0],
        ),
        "ion_drag_coefficient": _option_float(
            forces,
            ion_drag_config,
            ("ion_drag_coefficient", "coefficient", "factor"),
            default=1.0,
        ),
        "ion_drag_thermal_speed": _option_float(
            forces,
            ion_drag_config,
            ("ion_drag_thermal_speed", "thermal_speed"),
            default=0.0,
        ),
        "near_surface": near_surface,
        "near_surface_factor": _option_float(
            forces,
            near_surface_config,
            ("near_surface_factor", "factor"),
            default=1.0,
        ),
        "near_surface_debye_length": near_surface_debye_length,
        "near_surface_cutoff_distance": near_surface_cutoff_distance,
    }


def _option_float(
    primary: dict[str, Any],
    secondary: dict[str, Any],
    names: tuple[str, ...],
    *,
    default: float,
) -> float:
    for name in names:
        if name in primary:
            return float(primary[name])
        if name in secondary:
            return float(secondary[name])
    return float(default)


def _option_float_or_none(
    primary: dict[str, Any],
    secondary: dict[str, Any],
    names: tuple[str, ...],
) -> float | None:
    for name in names:
        if name in primary:
            return float(primary[name])
        if name in secondary:
            return float(secondary[name])
    return None


def _option_vector3(
    primary: dict[str, Any],
    secondary: dict[str, Any],
    names: tuple[str, ...],
    *,
    default: list[float],
) -> np.ndarray:
    for name in names:
        if name in primary:
            return _as_vector3(primary[name], f"[forces].{name}")
        if name in secondary:
            return _as_vector3(secondary[name], f"[ion_drag].{name}")
    return np.asarray(default, dtype=np.float64)


def _as_vector3(value: Any, label: str) -> np.ndarray:
    vector = np.asarray(value, dtype=np.float64)
    if vector.shape != (3,):
        raise ValueError(f"{label} must be a 3-vector")
    return vector


def _ion_mass_from_amu(primary: dict[str, Any], secondary: dict[str, Any]) -> float:
    amu = _option_float(
        primary,
        secondary,
        ("ion_drag_ion_mass_amu", "ion_mass_amu", "mass_amu"),
        default=1.007276466621,
    )
    return amu * 1.66053906660e-27


def run_simulation(
    *,
    field_path: str,
    charging_lut_path: str,
    release_kernel_path: str,
    config_path: str,
    output_path: str,
    n_particles_override: Optional[int] = None,
) -> None:
    config = _load_toml(config_path)
    run_config = _section(config, "run")
    time_config = _section(config, "time")
    dust_config = _section(config, "dust")
    charging_config = _section(config, "charging")
    photo_config = _section(config, "photoemission")
    fields_config = _section(config, "fields")
    source_config = _section(config, "source")
    output_config = _section(config, "output")
    collision_config = _section(config, "collision")
    force_options = _force_options(config)

    n_particles = int(n_particles_override or run_config.get("n_particles", 1))
    seed = int(run_config.get("random_seed", 0))
    rng = np.random.default_rng(seed)

    dt = float(time_config.get("dt", 1.0e-4))
    max_steps = int(time_config.get("max_steps", 1000))
    max_time = float(time_config.get("max_time", dt * max_steps))
    record_interval = int(time_config.get("output_interval", 1))
    surface_detection_substep = _option_float_or_none(
        time_config,
        collision_config,
        ("surface_detection_substep",),
    )
    density = float(dust_config.get("density", 3000.0))

    validate_field_snapshot_schema(field_path)
    validate_charging_lut_schema(charging_lut_path)
    validate_release_kernel_schema(release_kernel_path)
    field = FieldSnapshot.read(field_path)
    charging_lut = ChargingLUT.read(charging_lut_path)
    release_kernel = ReleaseKernel.read(release_kernel_path)
    launch_batch = release_kernel.sample_launches(
        field,
        n_particles=n_particles,
        rng=rng,
        dust_density=density,
        source_scale=float(source_config.get("J0", 1.0)),
    )

    charging_model = EquilibriumChargingModel(
        lut=charging_lut,
        field=field,
        use_photoemission=bool(charging_config.get("use_photoemission", False)),
        jph0=float(photo_config.get("Jph0", 0.0)),
        electron_volt_energy=float(photo_config.get("Eph", 2.0)),
        raycast_photoemission=_raycast_photoemission_model(
            photo_config,
            base_dir=Path(config_path).parent,
        ),
    )
    trajectory_config = TrajectoryRunConfig(
        dt=dt,
        max_steps=max_steps,
        max_time=max_time,
        gravity=_gravity(config),
        magnetic_field=_as_vector3(
            fields_config.get("magnetic", fields_config.get("magnetic_field", [0.0, 0.0, 0.0])),
            "[fields].magnetic",
        ),
        record_interval=record_interval,
        charging_mode=str(charging_config.get("mode", "equilibrium")),
        collision_mode=str(collision_config.get("mode", "stick")),
        explicit_photoelectron_charging=bool(photo_config.get("explicit_charging", False)),
        surface_detection_substep=surface_detection_substep,
        **force_options,
    )
    trajectories = run_batch(
        launch_batch,
        field=field,
        charging_model=charging_model,
        config=trajectory_config,
    )
    accumulation = accumulate_surface_impacts(
        trajectories,
        surface=field.surface,
        size_bins=release_kernel.size_bin,
    )
    diagnostics = compute_diagnostics(trajectories, field=field)
    flux_grid = accumulate_flux_grid(trajectories, field=field, size_bins=release_kernel.size_bin)
    layout = str(output_config.get("layout", "auto")).lower()
    output = Path(output_path)
    if layout == "split" or output.suffix == "":
        write_split_outputs(
            output,
            trajectories=trajectories,
            accumulation=accumulation,
            diagnostics=diagnostics,
            flux_grid=flux_grid,
        )
    elif layout in {"auto", "combined"}:
        write_dust_output(
            output,
            trajectories=trajectories,
            accumulation=accumulation,
            diagnostics=diagnostics,
            flux_grid=flux_grid,
        )
    else:
        raise ValueError("[output].layout must be 'auto', 'combined', or 'split'")


def main(args: Any) -> int:
    run_simulation(
        field_path=args.field,
        charging_lut_path=args.charging_lut,
        release_kernel_path=args.release_kernel,
        config_path=args.config,
        output_path=args.output,
        n_particles_override=args.n_particles,
    )
    print(f"wrote {args.output}")
    return 0


def _raycast_photoemission_model(photo_config: dict[str, Any], *, base_dir: Path):
    plasma_toml = photo_config.get("plasma_toml")
    if plasma_toml:
        plasma_path = Path(plasma_toml)
        if not plasma_path.is_absolute():
            plasma_path = base_dir / plasma_path
        return PhotoelectronRaycastModel.from_plasma_toml(
            plasma_path,
            current_density=(
                float(photo_config["current_density"])
                if "current_density" in photo_config
                else None
            ),
        )
    if "current_density" not in photo_config:
        return None
    zenith = float(photo_config.get("ray_zenith_angle_deg", 0.0))
    azimuth = float(photo_config.get("ray_azimuth_angle_deg", 0.0))
    from drift.charging.raycast_photoemission import sun_direction_from_angles

    return PhotoelectronRaycastModel(
        current_density=float(photo_config["current_density"]),
        sun_direction=sun_direction_from_angles(zenith, azimuth),
        decrease_current_according_to_incident_angle=bool(
            photo_config.get("decrease_current_according_to_incident_angle", True)
        ),
    )


__all__ = ["main", "run_simulation"]
