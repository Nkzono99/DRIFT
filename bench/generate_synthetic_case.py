#!/usr/bin/env python3
"""Generate a reproducible synthetic DRIFT speed benchmark case."""

from __future__ import annotations

import argparse
from pathlib import Path

import h5py
import numpy as np


def vector3(raw: str) -> tuple[int, int, int]:
    values = tuple(int(value) for value in raw.split(","))
    if len(values) != 3 or any(value <= 0 for value in values):
        raise argparse.ArgumentTypeError("expected three positive integers, e.g. 32,16,8")
    return values


def real_vector3(raw: str) -> tuple[float, float, float]:
    values = tuple(float(value) for value in raw.split(","))
    if len(values) != 3:
        raise argparse.ArgumentTypeError("expected three comma-separated numbers, e.g. 15.2,3.0,3.0")
    return values


def write_metadata(handle: h5py.File, schema: str, product: str) -> None:
    handle.attrs["schema"] = schema
    handle.attrs["schema_version"] = "0.1.0-dev"
    handle.attrs["schema_status"] = "draft"
    handle.attrs["product"] = product
    handle.attrs["unit_system"] = "SI"


def write_field(path: Path, shape: tuple[int, int, int]) -> None:
    nx, ny, nz = shape
    x = np.arange(nx, dtype=np.float64)
    y = np.arange(ny, dtype=np.float64)
    z = np.arange(nz, dtype=np.float64)
    ex = np.zeros((nx, ny, nz), dtype=np.float64)
    ey = np.zeros_like(ex)
    ez = np.zeros_like(ex)
    ex[:] = 0.001 * x[:, None, None]
    ey[:] = 0.001 * y[None, :, None]
    with h5py.File(path, "w") as handle:
        write_metadata(handle, "drift.field_snapshot", "field_snapshot.h5")
        grid = handle.create_group("grid")
        grid.create_dataset("x", data=x)
        grid.create_dataset("y", data=y)
        grid.create_dataset("z", data=z)
        grid.create_dataset("Ex", data=ex)
        grid.create_dataset("Ey", data=ey)
        grid.create_dataset("Ez", data=ez)


def write_charging_lut(path: Path, shape: tuple[int, int, int]) -> None:
    nnode = int(np.prod(shape))
    psi = np.array([-1.0, 0.0, 1.0], dtype=np.float64)
    currents = np.zeros((nnode, psi.size), dtype=np.float64)
    currents[:, 0] = -1.0
    currents[:, 2] = 1.0
    psi_eq = np.zeros((nnode, 1), dtype=np.float64)
    tau_q = np.ones((nnode, 1), dtype=np.float64)
    with h5py.File(path, "w") as handle:
        write_metadata(handle, "drift.charging_lut", "charging_lut.h5")
        group = handle.create_group("charging_lut")
        group.create_dataset("psi_grid", data=psi)
        group.create_dataset("j_e", data=-currents)
        group.create_dataset("j_i", data=currents)
        group.create_dataset("psi_eq", data=psi_eq)
        group.create_dataset("tau_Q", data=tau_q)


def write_release(
    path: Path,
    source_count: int,
    shape: tuple[int, int, int],
    source_position: tuple[float, float, float] | None,
) -> None:
    nx, ny, nz = shape
    face_id = np.arange(source_count, dtype=np.int32)
    if source_position is not None:
        if source_count != 1:
            raise SystemExit("--source-position requires --source-count 1")
        positions = np.array([source_position], dtype=np.float64)
    else:
        x = (np.arange(source_count, dtype=np.float64) + 0.5) * max(1.0, nx - 2.0) / source_count + 0.5
        positions = np.column_stack(
            [x, np.full(source_count, 0.5 * max(1, ny - 1)), np.full(source_count, 0.5 * max(1, nz - 1))]
        )
    normals = np.tile(np.array([1.0, 0.0, 0.0], dtype=np.float64), (source_count, 1))
    one_face = np.ones((source_count, 1), dtype=np.float64)
    with h5py.File(path, "w") as handle:
        write_metadata(handle, "drift.release_kernels", "release_kernels.h5")
        release = handle.create_group("release")
        release.create_dataset("face_id", data=face_id)
        release.create_dataset("source_position", data=positions)
        release.create_dataset("source_normal", data=normals)
        release.create_dataset("source_area", data=np.ones(source_count, dtype=np.float64))
        release.create_dataset("size_bin", data=np.array([0], dtype=np.int32))
        release.create_dataset("J_emit", data=one_face)
        release.create_dataset("source_weight", data=one_face)
        release.create_dataset("launch_height", data=np.zeros((source_count, 1), dtype=np.float64))
        release.create_dataset("radius", data=np.array([1.0e-6], dtype=np.float64))
        release.attrs["radius_sampling"] = "bin_center"

        representatives = handle.create_group("representatives")
        representatives.create_dataset("representative_id", data=np.array([0], dtype=np.int32))
        representatives.create_dataset("face_id", data=np.array([0], dtype=np.int32))
        representatives.create_group("velocity").create_dataset("value", data=np.array([[0.0]], dtype=np.float64))
        representatives.create_group("charge").create_dataset("value", data=np.array([[0.0]], dtype=np.float64))

        assignment = handle.create_group("assignment")
        assignment.create_dataset("face_id", data=face_id)
        assignment.create_dataset("representative_id", data=np.zeros(source_count, dtype=np.int32))
        assignment.create_dataset("rank", data=np.zeros(source_count, dtype=np.int32))
        assignment.create_dataset("weight", data=np.ones(source_count, dtype=np.float64))
        assignment.create_dataset("distance", data=np.zeros(source_count, dtype=np.float64))


def write_config(args: argparse.Namespace, case_dir: Path) -> None:
    nx, ny, nz = args.output_grid
    interval = args.output_interval if args.output_interval is not None else args.max_steps
    text = f"""[time]
dt = {args.dt}
max_steps = {args.max_steps}
output_interval = {interval}

[fields]
field_snapshot = "{case_dir / 'field_snapshot.h5'}"

[forces]
gravity = false

[dust]
density = 3000.0

[charging]
mode = "equilibrium"
charging_lut = "{case_dir / 'charging_lut.h5'}"

[source]
scale = 1.0
macro_particles_per_step = {args.macro_particles_per_step}
release_kernels = "{case_dir / 'release_kernels.h5'}"

[output]
directory = "{case_dir / 'output'}"
grid_shape = [{nx}, {ny}, {nz}]

[parallel]
particle_parallel = true
nodes = [{args.nodes[0]}, {args.nodes[1]}, {args.nodes[2]}]
ohhelp_maxfrac = {args.ohhelp_maxfrac}
ohhelp_capacity_percent = {args.ohhelp_capacity_percent}
ohhelp_min_local_particles = {args.ohhelp_min_local_particles}
"""
    (case_dir / "drift.toml").write_text(text, encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--case-dir", type=Path, default=Path("working/bench_speed/case"))
    parser.add_argument("--field-grid", type=vector3, default=vector3("32,16,8"))
    parser.add_argument("--output-grid", type=vector3, default=vector3("32,16,8"))
    parser.add_argument("--nodes", type=vector3, default=vector3("1,1,1"))
    parser.add_argument("--source-count", type=int, default=1)
    parser.add_argument("--source-position", type=real_vector3, default=real_vector3("15.2,3.0,3.0"))
    parser.add_argument("--dt", type=float, default=0.01)
    parser.add_argument("--max-steps", type=int, default=100)
    parser.add_argument("--output-interval", type=int, default=100000)
    parser.add_argument("--macro-particles-per-step", type=int, default=10000)
    parser.add_argument("--ohhelp-maxfrac", type=int, default=10)
    parser.add_argument("--ohhelp-capacity-percent", type=int, default=10)
    parser.add_argument("--ohhelp-min-local-particles", type=int, default=0)
    args = parser.parse_args()

    if args.source_count <= 0:
        raise SystemExit("--source-count must be positive")
    if int(np.prod(args.nodes)) <= 0:
        raise SystemExit("--nodes product must be positive")

    case_dir = args.case_dir.resolve()
    case_dir.mkdir(parents=True, exist_ok=True)
    write_field(case_dir / "field_snapshot.h5", args.field_grid)
    write_charging_lut(case_dir / "charging_lut.h5", args.field_grid)
    write_release(case_dir / "release_kernels.h5", args.source_count, args.field_grid, args.source_position)
    write_config(args, case_dir)
    print(case_dir / "drift.toml")


if __name__ == "__main__":
    main()
