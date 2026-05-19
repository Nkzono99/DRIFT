from __future__ import annotations

import argparse
from collections.abc import Sequence
from typing import Optional

from drift.workspace import (
    CONFIG_FILE,
    DUST_OUTPUT,
    FIELD_SNAPSHOT,
    FIELD_SUMMARY,
    PLASMA_TOML,
    PREPARE_DIR,
    PREPARE_MANIFEST,
    PREPARE_RELEASE_KERNEL,
    RAW_OUTPUT_DIR,
    RELEASE_CONFIG_FILE,
    STAGING_DIR,
)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="drift")
    subparsers = parser.add_subparsers(dest="command", required=True)
    init = subparsers.add_parser("init")
    init.add_argument("root", nargs="?", default=".")
    init.add_argument("--config-template", required=False)
    init.add_argument("--release-config-template", required=False)
    init.add_argument("--force", action="store_true")

    build = subparsers.add_parser("build-release-kernel")
    build.add_argument("--field", required=True)
    build.add_argument("--beach", required=False)
    build.add_argument("--charging-lut", required=False)
    build.add_argument("--config", required=True)
    build.add_argument("--output", required=True)

    field_table = subparsers.add_parser("build-field-table")
    field_table.add_argument("--field", required=True)
    field_table.add_argument("--output", required=True)

    surface_table = subparsers.add_parser("build-surface-table")
    surface_table.add_argument("--field", required=True)
    surface_table.add_argument("--output", required=True)

    finbound_table = subparsers.add_parser("build-finbound-table")
    finbound_table.add_argument("--plasma-toml", required=True)
    finbound_table.add_argument("--field", required=False)
    finbound_table.add_argument("--output", required=True)

    charging_table = subparsers.add_parser("build-charging-table")
    charging_table.add_argument("--field", required=True)
    charging_table.add_argument("--charging-lut", required=True)
    charging_table.add_argument("--release-kernel", required=True)
    charging_table.add_argument("--output", required=True)

    launch_table = subparsers.add_parser("build-launch-table")
    launch_table.add_argument("--field", required=True)
    launch_table.add_argument("--release-kernel", required=True)
    launch_table.add_argument("--config", required=True)
    launch_table.add_argument("--output", required=True)
    launch_table.add_argument("--n-particles", type=int, default=None)
    launch_table.add_argument("--source-scale", type=float, default=None)

    vdist_jobs = subparsers.add_parser("build-vdist-jobs")
    vdist_jobs.add_argument("--field", required=True)
    vdist_jobs.add_argument("--output", required=True)
    vdist_jobs.add_argument("--targets", choices=["grid", "surface", "both"], default="surface")

    vdist_runlist = subparsers.add_parser("build-vdist-runlist")
    vdist_runlist.add_argument("--jobs", required=True)
    vdist_runlist.add_argument("--output", required=True)
    vdist_runlist.add_argument("--workdir", required=False)
    vdist_runlist.add_argument("--command-template", required=False)
    vdist_runlist.add_argument("--psi", type=float, action="append", default=None)

    beach_case_plan = subparsers.add_parser("build-beach-case-plan")
    beach_case_plan.add_argument("--field", required=True)
    beach_case_plan.add_argument("--output", required=True)
    beach_case_plan.add_argument("--assignment", required=False)
    beach_case_plan.add_argument("--representative-count", type=int, required=True)
    beach_case_plan.add_argument("--currents", required=False)
    beach_case_plan.add_argument("--velocity-distribution", required=False)
    beach_case_plan.add_argument(
        "--velocity-distance-metric",
        choices=["hellinger", "jensen_shannon", "l2"],
        default="hellinger",
    )
    beach_case_plan.add_argument("--velocity-weight", type=float, default=None)
    beach_case_plan.add_argument("--feature-weight", type=float, default=None)
    beach_case_plan.add_argument("--velocity-radial-bins", type=int, default=None)
    beach_case_plan.add_argument("--neighbors", type=int, default=3)
    beach_case_plan.add_argument("--sigma", type=float, default=None)

    beach_case_work = subparsers.add_parser("build-beach-case-work")
    beach_case_work.add_argument("--plan", required=True)
    beach_case_work.add_argument("--workdir", required=True)
    beach_case_work.add_argument("--command-template", required=False)
    beach_case_work.add_argument("--release-config", required=False)
    beach_case_work.add_argument("--assignment", required=False)

    build_kernels = subparsers.add_parser("build-kernels")
    _add_build_kernel_arguments(build_kernels)

    build_charging_kernels = subparsers.add_parser("build-charging-kernels")
    _add_build_kernel_arguments(build_charging_kernels)

    build_release_kernels = subparsers.add_parser("build-release-kernels")
    _add_build_kernel_arguments(build_release_kernels)

    run_vdist = subparsers.add_parser("run-vdist-runlist")
    run_vdist.add_argument("--runlist", required=True)
    run_vdist.add_argument("--log", required=True)
    run_vdist.add_argument("--dry-run", action="store_true")
    run_vdist.add_argument("--keep-going", action="store_true")

    run = subparsers.add_parser("run")
    run.add_argument("--field", required=False)
    run.add_argument("--charging-lut", required=False)
    run.add_argument("--release-kernel", required=False)
    run.add_argument("--config", default=str(CONFIG_FILE))
    run.add_argument("--output", default=str(DUST_OUTPUT))
    run.add_argument("--raw-output", default=str(RAW_OUTPUT_DIR))
    run.add_argument("--staging", default=str(STAGING_DIR))
    run.add_argument("--executable", required=False)
    run.add_argument("--layout", choices=["auto", "split", "combined"], default=None)
    run.add_argument("--n-particles", type=int, default=None)

    run_fortran = subparsers.add_parser("run-fortran")
    run_fortran.add_argument("--config", default="drift.toml")
    run_fortran.add_argument("--executable", required=False)

    run_fortran_pipeline = subparsers.add_parser("run-fortran-pipeline")
    run_fortran_pipeline.add_argument("--config", required=True)
    run_fortran_pipeline.add_argument("--output", required=True)
    run_fortran_pipeline.add_argument("--field", required=False)
    run_fortran_pipeline.add_argument("--charging-lut", required=False)
    run_fortran_pipeline.add_argument("--release-kernel", required=False)
    run_fortran_pipeline.add_argument("--raw-output", required=False)
    run_fortran_pipeline.add_argument("--staging", required=False)
    run_fortran_pipeline.add_argument("--executable", required=False)
    run_fortran_pipeline.add_argument("--layout", choices=["auto", "split", "combined"], default="auto")
    run_fortran_pipeline.add_argument("--n-particles", type=int, default=None)

    convert_fortran = subparsers.add_parser("convert-fortran-output")
    convert_fortran.add_argument("--input-directory", required=True)
    convert_fortran.add_argument("--output", required=True)
    convert_fortran.add_argument("--layout", choices=["auto", "split", "combined"], default="auto")

    analyze = subparsers.add_parser("analyze")
    analyze.add_argument("--input", required=True)
    analyze.add_argument("--field", required=False)
    analyze.add_argument("--output", required=True)
    analyze.add_argument(
        "--source-scale",
        type=float,
        action="append",
        default=None,
        help="repeatable source-strength multiplier for linear source_scaling.csv analysis",
    )

    plot_surface = subparsers.add_parser("plot-surface")
    plot_surface.add_argument("--input", required=True)
    plot_surface.add_argument("--field", required=True)
    plot_surface.add_argument("--quantity", default="generated_count")
    plot_surface.add_argument("--output", required=True)
    plot_surface.add_argument("--size-bin", type=int, default=None)
    plot_surface.add_argument("--projection", choices=["xy", "xz", "yz"], default="xy")
    plot_surface.add_argument("--cmap", default="viridis")

    inspect_output = subparsers.add_parser("inspect-output")
    inspect_output.add_argument("--input", required=True)
    inspect_output.add_argument("--output", required=False)
    inspect_output.add_argument("--source-scale", type=float, action="append", default=None)

    import_mpiemses = subparsers.add_parser("import-mpiemses")
    import_mpiemses.add_argument("emses_directory", nargs="?")
    import_mpiemses.add_argument("--output-directory", required=False)
    import_mpiemses.add_argument("--plasma-toml", required=False)
    import_mpiemses.add_argument("--plasma-output", default=str(PLASMA_TOML))
    import_mpiemses.add_argument("--timestep", type=int, default=-1)
    import_mpiemses.add_argument("--skip-charge-components", action="store_true")
    import_mpiemses.add_argument("--output", default=str(FIELD_SNAPSHOT))

    inspect_field = subparsers.add_parser("inspect-field")
    inspect_field.add_argument("--input", default=str(FIELD_SNAPSHOT))
    inspect_field.add_argument("--output", default=str(FIELD_SUMMARY))

    import_vdist = subparsers.add_parser("import-vdist-currents")
    import_vdist.add_argument("--input", required=True)
    import_vdist.add_argument("--output", required=True)

    inspect_charging = subparsers.add_parser("inspect-charging-lut")
    inspect_charging.add_argument("--input", required=True)
    inspect_charging.add_argument("--output", required=False)

    inspect_release = subparsers.add_parser("inspect-release-kernel")
    inspect_release.add_argument("--input", required=True)
    inspect_release.add_argument("--output", required=False)
    inspect_release.add_argument("--field", required=False)

    inspect_beach = subparsers.add_parser("inspect-beach")
    inspect_beach.add_argument("--input", required=True)
    inspect_beach.add_argument("--output", required=False)
    inspect_beach.add_argument("--target-object-id", type=int, default=None)
    inspect_beach.add_argument("--target-object-name", default=None)

    collect_vdist = subparsers.add_parser("collect-vdist-currents")
    collect_vdist.add_argument("--runlist", required=True)
    collect_vdist.add_argument("--output", required=True)
    collect_vdist.add_argument("--allow-missing", action="store_true")

    prepare = subparsers.add_parser("prepare")
    prepare.add_argument("--config", default=str(CONFIG_FILE))
    prepare.add_argument("--output", default=str(PREPARE_DIR))
    prepare.add_argument("--mpiemses-output", required=False)
    prepare.add_argument("--plasma-toml", required=False)
    prepare.add_argument("--field", required=False)
    prepare.add_argument("--charging-lut", required=False)
    prepare.add_argument("--surface-charging-lut", required=False)
    prepare.add_argument("--release-kernel", required=False)
    prepare.add_argument("--beach", required=False)
    prepare.add_argument("--release-config", required=False)
    prepare.add_argument("--vdist-targets", choices=["grid", "surface", "both"], default="both")
    prepare.add_argument("--vdist-command-template", required=False)
    prepare.add_argument("--vdist-workdir", required=False)
    prepare.add_argument("--vdist-psi", type=float, action="append", default=None)
    prepare.add_argument("--beach-representative-count", type=int, default=None)
    prepare.add_argument("--beach-command-template", required=False)
    prepare.add_argument("--beach-workdir", required=False)
    prepare.add_argument("--execute", action="store_true")
    prepare.add_argument("--run-vdist", action="store_true")
    prepare.add_argument("--n-particles", type=int, default=None)

    scaffold = subparsers.add_parser("scaffold")
    _add_prepare_like_arguments(scaffold)

    pre_sim = subparsers.add_parser("pre-sim")
    _add_prepare_like_arguments(pre_sim)

    inspect_prepare = subparsers.add_parser("inspect-prepare")
    inspect_prepare.add_argument("--input", default=str(PREPARE_MANIFEST))
    inspect_prepare.add_argument("--output", required=False)

    validate = subparsers.add_parser("validate")
    validate.add_argument(
        "--case",
        default="fortran_pipeline_bridge",
        help=(
            "validation case: release_sampling, charging_equilibrium, source_scaling, "
            "beach_release_kernel, prepare_pipeline, fortran_pipeline_bridge, hdf5_schema "
            "(field_snapshot, charging_lut, release_kernel), or all. For trajectory physics use fpm test."
        ),
    )
    return parser


def _add_prepare_like_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--config", default=str(CONFIG_FILE))
    parser.add_argument("--output", default=str(PREPARE_DIR))
    parser.add_argument("--mpiemses-output", required=False)
    parser.add_argument("--plasma-toml", required=False)
    parser.add_argument("--field", required=False)
    parser.add_argument("--charging-lut", required=False)
    parser.add_argument("--surface-charging-lut", required=False)
    parser.add_argument("--release-kernel", required=False)
    parser.add_argument("--beach", required=False)
    parser.add_argument("--release-config", required=False)
    parser.add_argument("--vdist-targets", choices=["grid", "surface", "both"], default="both")
    parser.add_argument("--vdist-command-template", required=False)
    parser.add_argument("--vdist-workdir", required=False)
    parser.add_argument("--vdist-psi", type=float, action="append", default=None)
    parser.add_argument("--beach-representative-count", type=int, default=None)
    parser.add_argument("--beach-command-template", required=False)
    parser.add_argument("--beach-workdir", required=False)
    parser.add_argument("--n-particles", type=int, default=None)


def _add_build_kernel_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--prepare", default=str(PREPARE_DIR))
    parser.add_argument("--vdist-targets", choices=["grid", "surface", "both"], default="both")
    parser.add_argument("--allow-missing", action="store_true")
    parser.add_argument("--field", default=str(FIELD_SNAPSHOT))
    parser.add_argument("--beach", required=False)
    parser.add_argument("--release-config", default=str(RELEASE_CONFIG_FILE))
    parser.add_argument("--charging-lut", required=False)
    parser.add_argument("--output", required=False)


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "init":
        from .init import main as command_main
    elif args.command == "build-release-kernel":
        from drift.prepare.release_kernel import main as command_main
    elif args.command == "build-field-table":
        from drift.bridge.fortran.field_table import main as command_main
    elif args.command == "build-surface-table":
        from drift.bridge.fortran.surface_table import main as command_main
    elif args.command == "build-finbound-table":
        from drift.bridge.fortran.finbound_table import main as command_main
    elif args.command == "build-charging-table":
        from drift.bridge.fortran.charging_table import main as command_main
    elif args.command == "build-launch-table":
        from drift.bridge.fortran.launch_table import main as command_main
    elif args.command == "build-vdist-jobs":
        from drift.prepare.vdist_jobs import main as command_main
    elif args.command == "build-vdist-runlist":
        from drift.prepare.vdist_runlist import main as command_main
    elif args.command == "build-beach-case-plan":
        from drift.prepare.beach_case_plan import main as command_main
    elif args.command == "build-beach-case-work":
        from drift.prepare.beach_case_work import main as command_main
    elif args.command in {"build-kernels", "build-charging-kernels", "build-release-kernels"}:
        from .build_kernels import main as command_main
    elif args.command == "run-vdist-runlist":
        from drift.prepare.run_vdist_runlist import main as command_main
    elif args.command == "run":
        from .run import main as command_main
    elif args.command == "run-fortran":
        from .run_fortran import main as command_main
    elif args.command == "run-fortran-pipeline":
        from drift.bridge.fortran.pipeline import main as command_main
    elif args.command == "convert-fortran-output":
        from drift.bridge.fortran.output import main as command_main
    elif args.command == "analyze":
        from .analyze import main as command_main
    elif args.command == "plot-surface":
        from .plot_surface import main as command_main
    elif args.command == "inspect-output":
        from .inspect_output import main as command_main
    elif args.command == "import-mpiemses":
        from .import_mpiemses import main as command_main
    elif args.command == "inspect-field":
        from .inspect_field import main as command_main
    elif args.command == "import-vdist-currents":
        from drift.prepare.import_vdist_currents import main as command_main
    elif args.command == "inspect-charging-lut":
        from .inspect_charging_lut import main as command_main
    elif args.command == "inspect-release-kernel":
        from .inspect_release_kernel import main as command_main
    elif args.command == "inspect-beach":
        from .inspect_beach import main as command_main
    elif args.command == "collect-vdist-currents":
        from drift.prepare.collect_vdist_currents import main as command_main
    elif args.command == "prepare":
        from drift.prepare.workflow import main as command_main
    elif args.command == "scaffold":
        from .scaffold import main as command_main
    elif args.command == "pre-sim":
        from .pre_sim import main as command_main
    elif args.command == "inspect-prepare":
        from .inspect_prepare import main as command_main
    elif args.command == "validate":
        from .validate import main as command_main
    else:
        parser.error(f"unknown command: {args.command}")
    return int(command_main(args))


__all__ = ["build_parser", "main"]
