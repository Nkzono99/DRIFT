from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence
from importlib import import_module
from typing import Callable, Optional

from drift.prepare.defaults import DEFAULT_MAX_VDIST_TARGETS
from drift.workspace import (
    CONFIG_FILE,
    FIELD_SNAPSHOT,
    FIELD_SUMMARY,
    PLASMA_TOML,
    PREPARE_DIR,
    PREPARE_MANIFEST,
    PREPARE_RELEASE_KERNELS,
    RELEASE_CONFIG_FILE,
)

_CommandMain = Callable[[argparse.Namespace], int]

_COMMAND_MAIN: dict[str, tuple[str, str]] = {
    "init": ("drift.cli.init", "main"),
    "build-vdist-jobs": ("drift.prepare.vdist.jobs", "main"),
    "build-vdist-runlist": ("drift.prepare.vdist.runlist", "main"),
    "build-beach-case-plan": ("drift.prepare.beach.case_plan", "main"),
    "build-beach-case-work": ("drift.prepare.beach.case_work", "main"),
    "build-kernels": ("drift.cli.build_kernels", "main"),
    "build-charging-kernels": ("drift.cli.build_kernels", "main"),
    "build-oml-charging-lut": ("drift.prepare.oml_maxwell", "main"),
    "build-release-kernels": ("drift.cli.build_kernels", "main"),
    "run-vdist-runlist": ("drift.prepare.vdist.run_runlist", "main"),
    "analyze": ("drift.cli.analyze", "main"),
    "plot-surface": ("drift.cli.plot_surface", "main"),
    "inspect-output": ("drift.cli.inspect.output", "main"),
    "import-mpiemses": ("drift.cli.import_mpiemses", "main"),
    "inspect-field": ("drift.cli.inspect.field", "main"),
    "import-vdist-currents": ("drift.prepare.vdist.import_currents", "main"),
    "inspect-charging-lut": ("drift.cli.inspect.charging_lut", "main"),
    "inspect-release-kernels": ("drift.cli.inspect.release_kernels", "main"),
    "inspect-beach": ("drift.cli.inspect.beach", "main"),
    "collect-vdist-currents": ("drift.prepare.vdist.collect_currents", "main"),
    "prepare": ("drift.prepare.workflow", "main"),
    "inspect-prepare": ("drift.cli.inspect.prepare", "main"),
    "validate": ("drift.cli.validation.command", "main"),
}

_PREPARE_COMMANDS: dict[str, tuple[str, bool]] = {
    "scaffold": ("scaffold", False),
    "pre-sim": ("pre-sim", True),
}


def _legacy_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="drift")
    subparsers = parser.add_subparsers(dest="command", required=True)
    oml = subparsers.add_parser("build-oml-charging-lut")
    oml.add_argument("--config", default="drift.toml")
    oml.add_argument("--targets", choices=["grid", "surface", "both"], default="both")
    init = subparsers.add_parser("init")
    init.add_argument("root", nargs="?", default=".")
    init.add_argument("--config-template", required=False)
    init.add_argument("--release-config-template", required=False)
    init.add_argument("--force", action="store_true")

    vdist_jobs = subparsers.add_parser("build-vdist-jobs")
    vdist_jobs.add_argument("--field", required=True)
    vdist_jobs.add_argument("--output", required=True)
    vdist_jobs.add_argument("--targets", choices=["grid", "surface", "both"], default="surface")
    vdist_jobs.add_argument("--input-units", choices=["si", "emses"], default="si")
    vdist_jobs.add_argument("--plasma-toml", required=False)
    vdist_jobs.add_argument("--max-grid-targets", type=int, default=DEFAULT_MAX_VDIST_TARGETS)
    vdist_jobs.add_argument("--grid-selection", choices=["feature_stratified", "all"], default="feature_stratified")
    vdist_jobs.add_argument("--max-surface-targets", type=int, default=DEFAULT_MAX_VDIST_TARGETS)
    vdist_jobs.add_argument("--surface-selection", choices=["feature_stratified", "all"], default="feature_stratified")

    vdist_runlist = subparsers.add_parser("build-vdist-runlist")
    vdist_runlist.add_argument("--jobs", required=True)
    vdist_runlist.add_argument("--output", required=True)
    vdist_runlist.add_argument("--workdir", required=False)
    vdist_runlist.add_argument("--command-template", required=False)
    vdist_runlist.add_argument("--psi", type=float, action="append", default=None)
    vdist_runlist.add_argument("--input-units", choices=["si", "emses"], default="si")
    vdist_runlist.add_argument("--plasma-toml", required=False)
    vdist_runlist.add_argument("--species-mode", choices=["auto", "per_species", "combined"], default="auto")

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

    analyze = subparsers.add_parser("analyze")
    analyze.add_argument("--input", required=True)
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
    import_mpiemses.add_argument("--plasma-toml", required=False)
    import_mpiemses.add_argument("--plasma-output", default=str(PLASMA_TOML))
    import_mpiemses.add_argument("--timestep", type=int, default=-1)
    import_mpiemses.add_argument(
        "--surface-mesh-target-length",
        type=float,
        default=1.0,
        help="Target surface mesh spacing in MPIEMSES grid units; set <=0 for coarse face-level mesh.",
    )
    import_mpiemses.add_argument("--skip-charge-components", action="store_true")
    import_mpiemses.add_argument("--output", default=str(FIELD_SNAPSHOT))
    import_mpiemses.add_argument("--config", default=str(CONFIG_FILE))
    import_mpiemses.add_argument("--no-update-config", action="store_true")

    inspect_field = subparsers.add_parser("inspect-field")
    inspect_field.add_argument("--input", default=str(FIELD_SNAPSHOT))
    inspect_field.add_argument("--output", default=str(FIELD_SUMMARY))

    import_vdist = subparsers.add_parser("import-vdist-currents")
    import_vdist.add_argument("--input", required=True)
    import_vdist.add_argument("--output", required=True)
    import_vdist.add_argument("--input-units", choices=["si", "emses"], default="si")
    import_vdist.add_argument("--plasma-toml", required=False)
    import_vdist.add_argument("--field", required=False)
    import_vdist.add_argument("--interpolation-neighbors", type=int, default=4)

    inspect_charging = subparsers.add_parser("inspect-charging-lut")
    inspect_charging.add_argument("--input", required=True)
    inspect_charging.add_argument("--output", required=False)

    inspect_release = subparsers.add_parser("inspect-release-kernels")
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

    prepare = subparsers.add_parser(
        "prepare",
        help="low-level prepare workflow with explicit --execute and --run-vdist controls",
    )
    _add_prepare_like_arguments(prepare)
    prepare.add_argument("--execute", action="store_true")
    prepare.add_argument("--run-vdist", action="store_true")

    scaffold = subparsers.add_parser(
        "scaffold",
        help="generate prepare jobs and manifest without running vdist",
    )
    _add_prepare_like_arguments(scaffold)

    pre_sim = subparsers.add_parser(
        "pre-sim",
        help="generate prepare jobs, run local vdist, and collect LUTs",
    )
    _add_prepare_like_arguments(pre_sim)

    inspect_prepare = subparsers.add_parser("inspect-prepare")
    inspect_prepare.add_argument("--input", default=str(PREPARE_MANIFEST))
    inspect_prepare.add_argument("--output", required=False)

    validate = subparsers.add_parser("validate")
    validate.add_argument(
        "--case",
        default="hdf5_schema",
        help=(
            "validation case: release_sampling, charging_equilibrium, source_scaling, "
            "beach_release_kernel, prepare_pipeline, workflow (synthetic levels 0–3), hdf5_schema "
            "(field_snapshot, charging_lut, release_kernel), or all. For trajectory physics use fpm test."
        ),
    )
    return parser


_PUBLIC = ("init", "prepare", "status", "submit", "build", "run", "sweep", "analyze", "plot-surface", "validate", "tool")


def build_parser() -> argparse.ArgumentParser:
    legacy = _legacy_parser()
    # Reuse the existing parsers so tool commands keep exactly their old flags.
    legacy_commands = legacy._subparsers._group_actions[0].choices
    parser = argparse.ArgumentParser(prog="drift")
    subparsers = parser.add_subparsers(dest="command", required=True, metavar="{" + ",".join(_PUBLIC) + "}")
    init = subparsers.add_parser("init", help="create a workspace for fidelity level 0–3")
    init.add_argument("root", nargs="?", default=".")
    init.add_argument("--level", type=int, choices=range(4), default=1)
    init.add_argument("--emses-dir", help="MPIEMSES3D run or output directory for a new level 1–3 preset")
    init.add_argument("--force", action="store_true")
    for name, help_text, choices in (
        ("prepare", "prepare all ready steps and external jobs", ["fields", "charging", "release"]),
        ("status", "show products, freshness, jobs, and the next command", None),
        ("submit", "submit pending external jobs", ["vdist", "beach"]),
        ("build", "collect external outputs and build products", ["charging", "release"]),
        ("run", "submit the prepared dust simulation", None),
    ):
        command = subparsers.add_parser(name, help=help_text)
        command.add_argument("--config", default="drift.toml")
        if choices:
            command.add_argument("--only", choices=choices)
        if name == "status":
            command.add_argument("--json", action="store_true")
        if name in {"submit", "run"}:
            command.add_argument("--local", action="store_true")
            command.add_argument("--dry-run", action="store_true")
        if name == "build":
            command.add_argument("--allow-missing", action="store_true")
    sweep = subparsers.add_parser("sweep", help="prepare, submit, and analyze model parameter sweeps")
    sweep_commands = sweep.add_subparsers(dest="sweep_command", required=True)
    for name in ("prepare", "submit", "status", "analyze"):
        command = sweep_commands.add_parser(name)
        command.add_argument("--config", default="drift.toml")
        if name == "submit":
            command.add_argument("--local", action="store_true")
            command.add_argument("--dry-run", action="store_true")
    for name in ("analyze", "plot-surface", "validate"):
        subparsers.add_parser(name, parents=[legacy_commands[name]], add_help=False, help=legacy_commands[name].description or name)
    tool = subparsers.add_parser("tool", help="advanced low-level commands")
    tools = tool.add_subparsers(dest="tool_command", required=True)
    for name, command in legacy_commands.items():
        if name in {"init", "analyze", "plot-surface", "validate"}:
            continue
        tools.add_parser(name, parents=[command], add_help=False)
        if name != "prepare":
            # No help entry: hidden aliases remain parseable for one release.
            subparsers.add_parser(name, parents=[command], add_help=False)
    return parser


def _add_prepare_like_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--config", default=str(CONFIG_FILE))
    parser.add_argument("--output", default=str(PREPARE_DIR))
    parser.add_argument("--mpiemses-output", required=False)
    parser.add_argument("--plasma-toml", required=False)
    parser.add_argument("--field", required=False)
    parser.add_argument("--charging-lut", required=False)
    parser.add_argument("--surface-charging-lut", required=False)
    parser.add_argument("--release-kernels", dest="release_kernel", required=False)
    parser.add_argument("--beach", required=False)
    parser.add_argument("--release-config", required=False)
    parser.add_argument("--vdist-targets", choices=["grid", "surface", "both"], default="both")
    parser.add_argument("--vdist-command-template", required=False)
    parser.add_argument("--vdist-workdir", required=False)
    parser.add_argument("--vdist-psi", type=float, action="append", default=None)
    parser.add_argument("--vdist-input-units", choices=["si", "emses"], default=None)
    parser.add_argument("--vdist-species-mode", choices=["auto", "per_species", "combined"], default=None)
    parser.add_argument("--vdist-max-grid-targets", type=int, default=None)
    parser.add_argument("--vdist-max-surface-targets", type=int, default=None)
    parser.add_argument("--beach-representative-count", type=int, default=None)
    parser.add_argument("--beach-command-template", required=False)
    parser.add_argument("--beach-workdir", required=False)


def _add_build_kernel_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--prepare", default=str(PREPARE_DIR))
    parser.add_argument("--vdist-targets", choices=["grid", "surface", "both"], default="both")
    parser.add_argument("--allow-missing", action="store_true")
    parser.add_argument("--field", default=str(FIELD_SNAPSHOT))
    parser.add_argument("--beach", required=False)
    parser.add_argument("--release-config", default=str(RELEASE_CONFIG_FILE))
    parser.add_argument("--charging-lut", required=False)
    parser.add_argument("--plasma-toml", default=str(PLASMA_TOML))
    parser.add_argument("--vdist-output-units", choices=["si", "emses"], default="emses")
    parser.add_argument("--interpolation-neighbors", type=int, default=4)
    parser.add_argument("--output", required=False)


def _load_command_main(command: str) -> _CommandMain:
    if command in _PREPARE_COMMANDS:
        label, run_vdist = _PREPARE_COMMANDS[command]

        def command_main(args: argparse.Namespace) -> int:
            from drift.prepare.workflow import run_prepare_command

            return run_prepare_command(args, label=label, execute=True, run_vdist=run_vdist)

        return command_main
    try:
        module_name, function_name = _COMMAND_MAIN[command]
    except KeyError as exc:
        raise ValueError(f"unknown command: {command}") from exc
    return getattr(import_module(module_name), function_name)


def main(argv: Optional[Sequence[str]] = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] in (_COMMAND_MAIN.keys() | _PREPARE_COMMANDS.keys()) - set(_PUBLIC):
        print(f"deprecated: drift {argv[0]}; use drift tool {argv[0]}", file=sys.stderr)
    # 'prepare' is shared by the old and new interfaces. Old override flags
    # unambiguously select the legacy tool for the compatibility release.
    legacy_prepare_flags = {"--output", "--execute", "--run-vdist", "--mpiemses-output", "--plasma-toml", "--field",
        "--charging-lut", "--surface-charging-lut", "--release-kernels", "--beach", "--release-config"}
    if argv and argv[0] == "prepare" and any(
        arg.split("=", 1)[0] in legacy_prepare_flags or arg.startswith(("--vdist-", "--beach-")) for arg in argv[1:]
    ):
        print("deprecated: drift prepare with legacy flags; use drift tool prepare", file=sys.stderr)
        argv.insert(0, "tool")
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "tool":
        args.command = args.tool_command
    try:
        if args.command == "sweep":
            from drift.prepare.sweep import main as command_main
        elif args.command in {"prepare", "status", "submit", "build", "run"} and not hasattr(args, "tool_command"):
            from drift.prepare.state_workflow import main as command_main
        else:
            command_main = _load_command_main(args.command)
        return int(command_main(args))
    except (ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


__all__ = ["build_parser", "main"]
