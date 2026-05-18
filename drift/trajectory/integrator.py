from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

from drift.charging.equilibrium import EquilibriumChargingModel, isolated_sphere_psi
from drift.io.field_snapshot import FieldSnapshot
from drift.io.release_kernel import LaunchBatch
from drift.surface.geometry import SurfaceMesh
from drift.surface.impact import ImpactEvent
from drift.surface.signed_distance import SurfaceIntersection, first_surface_intersection
from drift.trajectory.forces import (
    acceleration,
    image_force_acceleration,
    ion_drag_acceleration,
    near_surface_acceleration,
    polarization_acceleration,
)


STATUS_ACTIVE = "active"
STATUS_ESCAPED = "escaped"
STATUS_STUCK = "stuck"
STATUS_TERMINATED = "terminated"
STATUS_FAILED = "failed"


@dataclass(frozen=True)
class TrajectoryRunConfig:
    dt: float
    max_steps: int
    max_time: float
    gravity: np.ndarray
    record_interval: int = 1
    escape_on_domain_exit: bool = True
    charging_mode: str = "equilibrium"
    collision_mode: str = "stick"
    explicit_photoelectron_charging: bool = False
    electrostatic: bool = True
    magnetic_field: Optional[np.ndarray] = None
    polarization: bool = False
    polarization_factor: float = 1.0
    polarization_step: Optional[float] = None
    image_force: bool = False
    image_force_factor: float = 1.0
    image_force_min_distance: float = 0.0
    ion_drag: bool = False
    ion_drag_density: float = 0.0
    ion_drag_ion_mass: float = 1.67262192369e-27
    ion_drag_velocity: Optional[np.ndarray] = None
    ion_drag_coefficient: float = 1.0
    ion_drag_thermal_speed: float = 0.0
    near_surface: bool = False
    near_surface_factor: float = 1.0
    near_surface_debye_length: float = 0.0
    near_surface_cutoff_distance: float = 0.0
    surface_detection_substep: Optional[float] = None


@dataclass(frozen=True)
class TrajectoryResult:
    particle_id: int
    weight: float
    radius: float
    mass: float
    source_face: int
    size_bin: int
    status: str
    time: np.ndarray
    position: np.ndarray
    velocity: np.ndarray
    charge: np.ndarray
    psi: np.ndarray
    cell_id: np.ndarray
    impact: Optional[ImpactEvent] = None

    @property
    def flight_time(self) -> float:
        return float(self.time[-1]) if self.time.size else 0.0

    @property
    def flight_distance(self) -> float:
        if self.position.shape[0] < 2:
            return 0.0
        return float(np.sum(np.linalg.norm(np.diff(self.position, axis=0), axis=1)))


def run_batch(
    launches: LaunchBatch,
    *,
    field: FieldSnapshot,
    charging_model: EquilibriumChargingModel,
    config: TrajectoryRunConfig,
) -> list[TrajectoryResult]:
    results: list[TrajectoryResult] = []
    for particle_id in range(launches.position.shape[0]):
        results.append(
            run_particle(
                particle_id=particle_id,
                position=launches.position[particle_id],
                velocity=launches.velocity[particle_id],
                initial_charge=float(launches.charge[particle_id]),
                radius=float(launches.radius[particle_id]),
                mass=float(launches.mass[particle_id]),
                weight=float(launches.weight[particle_id]),
                source_face=int(launches.source_face[particle_id]),
                size_bin=int(launches.size_bin[particle_id]),
                field=field,
                charging_model=charging_model,
                config=config,
            )
        )
    return results


def run_particle(
    *,
    particle_id: int,
    position: np.ndarray,
    velocity: np.ndarray,
    initial_charge: float,
    radius: float,
    mass: float,
    weight: float,
    source_face: int,
    size_bin: int,
    field: FieldSnapshot,
    charging_model: EquilibriumChargingModel,
    config: TrajectoryRunConfig,
) -> TrajectoryResult:
    dt = float(config.dt)
    max_steps = int(config.max_steps)
    max_time = float(config.max_time)
    record_interval = max(1, int(config.record_interval))
    x = field.wrap_periodic(np.asarray(position, dtype=np.float64))
    v = np.asarray(velocity, dtype=np.float64).copy()
    q = float(initial_charge)
    psi = 0.0
    charging_mode = str(config.charging_mode).lower()
    if charging_mode not in {"equilibrium", "relaxation", "explicit"}:
        raise ValueError("charging_mode must be 'equilibrium', 'relaxation', or 'explicit'")
    collision_mode = str(config.collision_mode).lower()
    if collision_mode != "stick":
        raise ValueError("only collision_mode='stick' is implemented")

    times: list[float] = []
    positions: list[np.ndarray] = []
    velocities: list[np.ndarray] = []
    charges: list[float] = []
    psis: list[float] = []
    cell_ids: list[int] = []

    def record(t: float, cell_id: int) -> None:
        times.append(float(t))
        positions.append(x.copy())
        velocities.append(v.copy())
        charges.append(float(q))
        psis.append(float(psi))
        cell_ids.append(int(cell_id))

    status = STATUS_ACTIVE
    impact: Optional[ImpactEvent] = None
    t = 0.0
    try:
        node = field.nearest_grid_node_index(x)
        if charging_mode == "equilibrium":
            q, psi = charging_model.charge_at(x, radius, size_bin=size_bin, source_face=source_face)
        else:
            psi = isolated_sphere_psi(q, radius)
        record(t, node)
        for step in range(1, max_steps + 1):
            e0 = field.electric_field_at(x)
            b0 = _magnetic_field(field, x, config)
            a0 = _particle_acceleration(
                field=field,
                position=x,
                electric_field=e0,
                magnetic_field=b0,
                velocity=v,
                charge=q,
                mass=mass,
                radius=radius,
                config=config,
            )
            old_x = x.copy()
            old_v = v.copy()
            new_x = x + v * dt + 0.5 * a0 * dt * dt

            ignored_face = source_face if step == 1 else None
            hit = _surface_intersection_during_step(
                field.surface,
                old_x,
                old_v,
                a0,
                dt,
                config,
                ignore_face=ignored_face,
            )
            if hit is not None and hit.fraction > 1.0e-10:
                x = hit.position.copy()
                v = old_v + hit.fraction * dt * a0
                t = t + hit.fraction * dt
                q, psi = _advance_charge(
                    current_charge=q,
                    position=x,
                    radius=radius,
                    size_bin=size_bin,
                    source_face=source_face,
                    elapsed=hit.fraction * dt,
                    charging_model=charging_model,
                    mode=charging_mode,
                    explicit_photoelectron_charging=config.explicit_photoelectron_charging,
                )
                impact = ImpactEvent(face=hit.face, position=x.copy(), velocity=v.copy(), charge=q)
                status = STATUS_STUCK
                record(t, field.nearest_grid_node_index(x))
                break

            t = step * dt
            if config.escape_on_domain_exit and not field.contains_nonperiodic(new_x):
                x = new_x
                v = old_v + a0 * dt
                status = STATUS_ESCAPED
                record(t, -1)
                break
            x = field.wrap_periodic(new_x)

            q, psi = _advance_charge(
                current_charge=q,
                position=x,
                radius=radius,
                size_bin=size_bin,
                source_face=source_face,
                elapsed=dt,
                charging_model=charging_model,
                mode=charging_mode,
                explicit_photoelectron_charging=config.explicit_photoelectron_charging,
            )
            e1 = field.electric_field_at(x)
            b1 = _magnetic_field(field, x, config)
            a1 = _particle_acceleration(
                field=field,
                position=x,
                electric_field=e1,
                magnetic_field=b1,
                velocity=old_v + a0 * dt,
                charge=q,
                mass=mass,
                radius=radius,
                config=config,
            )
            v = old_v + 0.5 * (a0 + a1) * dt

            if step % record_interval == 0:
                record(t, field.nearest_grid_node_index(x))
            if t >= max_time:
                status = STATUS_TERMINATED
                if step % record_interval != 0:
                    record(t, field.nearest_grid_node_index(x))
                break
        else:
            status = STATUS_TERMINATED
    except Exception:
        status = STATUS_FAILED
        if not times:
            record(t, -1)

    return TrajectoryResult(
        particle_id=particle_id,
        weight=weight,
        radius=radius,
        mass=mass,
        source_face=source_face,
        size_bin=size_bin,
        status=status,
        time=np.asarray(times, dtype=np.float64),
        position=np.asarray(positions, dtype=np.float64),
        velocity=np.asarray(velocities, dtype=np.float64),
        charge=np.asarray(charges, dtype=np.float64),
        psi=np.asarray(psis, dtype=np.float64),
        cell_id=np.asarray(cell_ids, dtype=np.int64),
        impact=impact,
    )


def _particle_acceleration(
    *,
    field: FieldSnapshot,
    position: np.ndarray,
    electric_field: np.ndarray,
    magnetic_field: np.ndarray,
    velocity: np.ndarray,
    charge: float,
    mass: float,
    radius: float,
    config: TrajectoryRunConfig,
) -> np.ndarray:
    extra = np.zeros(3, dtype=np.float64)
    if config.polarization:
        extra = extra + polarization_acceleration(
            field=field,
            position=position,
            radius=radius,
            mass=mass,
            factor=config.polarization_factor,
            step=config.polarization_step,
        )
    if config.image_force:
        extra = extra + image_force_acceleration(
            surface=field.surface,
            position=position,
            charge=charge,
            mass=mass,
            factor=config.image_force_factor,
            min_distance=config.image_force_min_distance,
        )
    if config.ion_drag:
        ion_velocity = (
            np.zeros(3, dtype=np.float64)
            if config.ion_drag_velocity is None
            else np.asarray(config.ion_drag_velocity, dtype=np.float64)
        )
        extra = extra + ion_drag_acceleration(
            particle_velocity=velocity,
            radius=radius,
            mass=mass,
            ion_velocity=ion_velocity,
            ion_density=config.ion_drag_density,
            ion_mass=config.ion_drag_ion_mass,
            coefficient=config.ion_drag_coefficient,
            thermal_speed=config.ion_drag_thermal_speed,
        )
    if config.near_surface:
        extra = extra + near_surface_acceleration(
            surface=field.surface,
            position=position,
            charge=charge,
            mass=mass,
            factor=config.near_surface_factor,
            debye_length=config.near_surface_debye_length,
            cutoff_distance=config.near_surface_cutoff_distance,
        )
    return acceleration(
        electric_field=electric_field,
        magnetic_field=magnetic_field,
        velocity=velocity,
        charge=charge,
        mass=mass,
        gravity=config.gravity,
        electrostatic=config.electrostatic,
        extra_acceleration=extra,
    )


def _magnetic_field(field: FieldSnapshot, position: np.ndarray, config: TrajectoryRunConfig) -> np.ndarray:
    magnetic = field.magnetic_field_at(position)
    if config.magnetic_field is not None:
        magnetic = magnetic + np.asarray(config.magnetic_field, dtype=np.float64)
    return magnetic


def _surface_intersection_during_step(
    surface: SurfaceMesh,
    position: np.ndarray,
    velocity: np.ndarray,
    acceleration_at_start: np.ndarray,
    dt: float,
    config: TrajectoryRunConfig,
    *,
    ignore_face: Optional[int],
) -> Optional[SurfaceIntersection]:
    substep = config.surface_detection_substep
    if substep is None or substep <= 0.0 or substep >= dt:
        end = position + velocity * dt + 0.5 * acceleration_at_start * dt * dt
        return first_surface_intersection(surface, position, end, ignore_face=ignore_face)

    nsegment = max(1, int(np.ceil(dt / float(substep))))
    previous = position
    previous_tau = 0.0
    for isegment in range(1, nsegment + 1):
        tau = dt * float(isegment) / float(nsegment)
        current = position + velocity * tau + 0.5 * acceleration_at_start * tau * tau
        hit = first_surface_intersection(surface, previous, current, ignore_face=ignore_face)
        if hit is not None:
            segment_fraction = max(0.0, min(1.0, hit.fraction))
            global_tau = previous_tau + segment_fraction * (tau - previous_tau)
            return SurfaceIntersection(
                face=hit.face,
                fraction=0.0 if dt <= 0.0 else global_tau / dt,
                position=hit.position,
            )
        previous = current
        previous_tau = tau
    return None


def _advance_charge(
    *,
    current_charge: float,
    position: np.ndarray,
    radius: float,
    size_bin: int,
    source_face: int,
    elapsed: float,
    charging_model: EquilibriumChargingModel,
    mode: str,
    explicit_photoelectron_charging: bool = False,
) -> tuple[float, float]:
    q_eq, psi_eq = charging_model.charge_at(position, radius, size_bin=size_bin, source_face=source_face)
    dq_photo = 0.0
    if explicit_photoelectron_charging:
        dq_photo = charging_model.photoelectron_charge_increment(
            position,
            radius,
            elapsed,
            source_face=source_face,
        )
    if mode == "explicit":
        q = float(current_charge) + dq_photo
        return float(q), isolated_sphere_psi(q, radius)
    if mode == "equilibrium":
        q = q_eq + dq_photo
        return float(q), isolated_sphere_psi(q, radius)

    tau_q = charging_model.relaxation_time_at(position, size_bin=size_bin, source_face=source_face)
    if tau_q <= 0.0:
        q = q_eq + dq_photo
        return float(q), isolated_sphere_psi(q, radius)
    q = q_eq + (float(current_charge) - q_eq) * np.exp(-max(0.0, float(elapsed)) / tau_q)
    q += dq_photo
    return float(q), isolated_sphere_psi(q, radius)


__all__ = [
    "STATUS_ACTIVE",
    "STATUS_ESCAPED",
    "STATUS_FAILED",
    "STATUS_STUCK",
    "STATUS_TERMINATED",
    "TrajectoryResult",
    "TrajectoryRunConfig",
    "run_batch",
    "run_particle",
]
