"""runops (>= 2.13) adapter for DRIFT, published as the ``drift`` entry point.

runops discovers :class:`Adapter` through the ``runops.adapters`` entry point group
declared in ``pyproject.toml``. runops is imported lazily inside the methods, and the
module imports only the standard library and :mod:`drift.config`, so runops can load it
from a project ``.venv`` built for another Python.

Run directory conventions (the job's working directory is the run directory):

* ``input/drift.toml``: the case's ``drift.toml`` with run parameters applied as dotted
  keys (e.g. ``time.max_steps``). It is rewritten with one ``key = value`` per line,
  because drift-sim reads it line by line. ``[output] directory`` becomes
  ``../work/latest`` (drift-sim resolves relative paths against the directory of
  ``drift.toml``); a non-empty ``[output] hdf5`` keeps its file name in that directory.
* The products drift-sim reads (``fields.field_snapshot``, ``charging.charging_lut``,
  ``source.release_kernels``) are made by ``drift prepare`` in a DRIFT workspace. Give
  absolute paths, or ship the files with the case (its top-level files and ``input/`` are
  copied into the run's ``input/``) and give paths relative to ``drift.toml``.
* ``work/latest/``: drift-sim output. With more than one MPI rank each rank writes
  ``rank_NNNNNN/``. ``drift_diagnostics.txt`` is the last file each rank writes, so a run
  is complete when every rank has one.

``check_inputs`` (``runo submit`` refuses the run) catches a job that would start the
``drift`` Python CLI instead of drift-sim (the executable ``runo init drift`` writes with
runops 2.13; 2.14 writes ``drift-sim`` from the simulator index) and a job whose MPI ranks
differ from the product of ``[parallel] nodes``; drift-sim stops on both only after the job
has waited in the queue.

drift-sim cannot resume, so the adapter has no ``extend_inputs``: runops refuses
``runo new --from RUN --continue``.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

INPUT = "input/drift.toml"
OUTPUT = "work/latest"
DIAGNOSTICS = "drift_diagnostics.txt"
# drift-sim resolves relative paths against the directory of drift.toml (input/).
OUTPUT_FROM_INPUT = "../work/latest"
# The Python CLI of this package; a job that starts it instead of drift-sim fails at once.
PYTHON_CLI = "drift"
# drift-sim keeps these paths in character(len=256) after joining "input/" to relative ones.
PATH_LIMIT = 256
PRODUCT_KEYS = (
    ("fields", "field_snapshot"),
    ("charging", "charging_lut"),
    ("source", "release_kernels"),
)
# Sections `drift prepare` builds the products from (`drift sweep` does not vary them
# either). Changing them per run can leave products made for the old values.
PRODUCT_SECTIONS = ("fields", "charging", "domain", "photoemission")
# Keys in those sections that only steer drift-sim (or name a product).
RUNTIME_KEYS = (
    *PRODUCT_KEYS,
    ("charging", "mode"),
    ("charging", "stochastic_max_mean_per_substep"),
)
# Sections only `drift prepare` reads; drift-sim skips them.
PREPARE_ONLY_SECTIONS = (
    "pipeline",
    "oml",
    "vdist",
    "vdist_velocity_range",
    "beach_cases",
    "jobs",
    "sweep",
)

_PACKAGE_DIR = Path(__file__).resolve().parent

TEMPLATE = """\
# DRIFT input for runops: one run of drift-sim (no [pipeline] or [jobs]; runops submits).
#
# drift-sim reads the products named below. Make them with `drift init <dir> --level 0`
# and `drift prepare` in a DRIFT workspace, then give their absolute paths here, or copy
# them into this case's input/ directory and give paths relative to this file.
# `drift prepare` builds the products from [fields], [charging], [domain] and
# [photoemission]: after changing those, prepare again (`runo new` warns when a run
# changes them).
#
# runops sets [output] for each run (work/latest). The product of [parallel].nodes must
# equal the number of MPI ranks of the job. Vary values per run with dotted keys,
# e.g. `runo new CASE --set time.max_steps=5000`.

[run]
random_seed = 12345

[time]
dt = 0.001
max_time = 1.0
max_steps = 1000
output_interval = 100

[fields]
field_snapshot = "/path/to/workspace/inputs/field_snapshot.h5"
electric = [0.0, 0.0, 0.0]
magnetic = [0.0, 0.0, 0.0]

[dust]
density = 3000.0

[charging]
mode = "fixed"

[forces]
electrostatic = true
gravity = true

[gravity]
acceleration = [0.0, 0.0, -1.62]

[collision]
mode = "stick"

[domain]
lower = [-1.0, -1.0, 0.0]
upper = [1.0, 1.0, 2.0]
periodic_axes = [false, false, false]

[source]
scale = 1.0
macro_particles_per_step = 10
start_step = 0
end_step = -1
release_kernels = "/path/to/workspace/products/release_kernels.h5"

[output]
directory = "output"

[parallel]
particle_parallel = true
nodes = [1, 1, 1]
"""


def agent_context_path() -> Path | None:
    """Directory with ``skills/`` for runops to deploy into the project."""
    candidate = _PACKAGE_DIR / "agent_context"
    return candidate if (candidate / "skills").is_dir() else None


class Adapter:
    """DRIFT adapter for runops: one ``drift-sim`` run per run directory."""

    name = "drift"

    # ---- required ----------------------------------------------------
    def render_inputs(self, params: dict[str, Any], run_dir: Path) -> list[str]:
        """Apply dotted-key ``params`` to ``input/drift.toml`` and point the output at work/."""
        from runops.adapters import toml_override

        from drift.config import write_toml

        path = run_dir / INPUT
        if not path.is_file():
            raise ValueError("case must contain drift.toml")
        config = toml_override(path, params)
        output = config.setdefault("output", {})
        if not isinstance(output, dict):
            raise ValueError("output in drift.toml must be a table")
        output["directory"] = OUTPUT_FROM_INPUT
        hdf5 = str(output.get("hdf5", "") or "")
        output["hdf5"] = f"{OUTPUT_FROM_INPUT}/{Path(hdf5).name}" if hdf5 else ""
        # toml_override writes arrays over several lines, which drift-sim cannot read.
        write_toml(path, config)
        problems = _product_problems(config, run_dir / "input")
        if problems:
            raise ValueError("; ".join(problems))
        return [INPUT]

    def build_command(self, runtime: Any, run_dir: Path) -> list[str]:
        """``drift-sim input/drift.toml``; runops puts the MPI launcher in front."""
        executable = str(runtime.executable)
        return [executable if executable not in ("", ".") else "drift-sim", INPUT]

    def detect_status(self, run_dir: Path) -> str:
        """``completed`` when every MPI rank wrote ``drift_diagnostics.txt``.

        drift-sim writes it after ``dust_output.h5``, as the last step of a run. A run
        whose ``work/`` has content (job logs, partial output) but not all diagnostics is
        ``failed``; an empty ``work/`` is ``unknown``.
        """
        work = run_dir / "work"
        if not work.is_dir():
            return "unknown"
        if _completed(run_dir):
            return "completed"
        return "failed" if any(work.iterdir()) else "unknown"

    # ---- optional ----------------------------------------------------
    def case_template(self) -> dict[str, str]:
        """A level-0 ``drift.toml`` (uniform field, fixed charge) without workflow tables."""
        return {"drift.toml": TEMPLATE}

    def keep_patterns(self) -> list[str]:
        return [
            f"latest/{DIAGNOSTICS}",
            f"latest/rank_*/{DIAGNOSTICS}",
            "stdout.*",
            "stderr.*",
            "*.out",
            "*.err",
        ]

    def validate_params(self, params: dict[str, Any]) -> list[str]:
        """Warn about keys drift-sim does not read and keys that leave products stale."""
        schema = _schema()
        warnings = []
        for key in params:
            parts = _key_parts(key)
            if not parts:
                continue
            if parts[0] == "output" and parts[1:2] in (["directory"], ["hdf5"]):
                warnings.append(f"{key!r} is set by the runops adapter (work/latest)")
            elif parts[0] in PREPARE_ONLY_SECTIONS:
                warnings.append(
                    f"{key!r} is read only by `drift prepare`; drift-sim ignores it in a run"
                )
            elif schema is not None and not _schema_has(schema, parts):
                warnings.append(
                    f"{key!r} is not a drift.toml key (schemas/drift_config.schema.json); "
                    "drift-sim stops on unknown keys"
                )
            elif parts[0] in PRODUCT_SECTIONS and tuple(parts) not in RUNTIME_KEYS:
                warnings.append(
                    f"{key!r}: `drift prepare` builds the field snapshot, charging LUT and "
                    "release kernels from this section, so a per-run value can disagree with "
                    "products made for the case's value. Prepare a workspace for each value "
                    "and set the product paths per run instead"
                )
        return warnings

    def check_inputs(self, run_dir: Path) -> list[str]:
        """Problems that make drift-sim stop at start, after the job's queue wait.

        Reads the executable and the job's rank count that runops recorded in
        ``manifest.toml``.
        """
        manifest = _load_toml(run_dir / "manifest.toml") or {}
        problems = []
        simulator = manifest.get("simulator", {})
        executable = str(simulator.get("executable", "") or "")
        if Path(executable).name == PYTHON_CLI:
            name = simulator.get("name", "drift")
            problems.append(
                f"the job would start {executable}, the `drift` Python CLI, not drift-sim. "
                f"Point simulators.{name} in runops.toml at the drift-sim binary, e.g. "
                'resolver_mode = "local_executable" and executable = "/path/to/drift-sim", '
                "then make the run again"
            )
        job = manifest.get("job", {})
        ranks = job.get("ntasks") or job.get("processes")
        world = _world_size(run_dir)
        if isinstance(ranks, int) and world is not None and ranks != world:
            problems.append(
                f"parallel.nodes in input/drift.toml multiply to {world} but the job starts "
                f"{ranks} MPI ranks; drift-sim stops unless they are equal "
                "(change parallel.nodes or the ranks in case.toml)"
            )
        return problems

    def agent_context_dir(self) -> Path | None:
        return agent_context_path()


def _product_problems(config: dict[str, Any], input_dir: Path) -> list[str]:
    """Product paths drift-sim would fail to open, as messages for ``render_inputs``."""
    problems = []
    fields = config.get("fields")
    if not isinstance(fields, dict) or not str(fields.get("field_snapshot", "") or ""):
        problems.append(
            "fields.field_snapshot must name the field snapshot made by `drift prepare` "
            "(drift-sim requires it)"
        )
    for section, key in PRODUCT_KEYS:
        table = config.get(section)
        value = str(table.get(key, "") or "") if isinstance(table, dict) else ""
        if not value:
            continue
        path = Path(value)
        seen = value if path.is_absolute() else f"input/{value}"
        if len(seen) > PATH_LIMIT:
            problems.append(
                f"{section}.{key}: drift-sim holds at most {PATH_LIMIT} characters per path, "
                f"and this one has {len(seen)}"
            )
        elif path.is_absolute() and not path.is_file():
            problems.append(f"{section}.{key} = {value!r} does not exist")
        elif not path.is_absolute() and not (input_dir / path).is_file():
            problems.append(
                f"{section}.{key} = {value!r} is not in the run's input/ (a relative path "
                "resolves against drift.toml). Give the absolute path of the product made by "
                "`drift prepare`, or put the file in the case's input/ directory"
            )
    return problems


def _completed(run_dir: Path) -> bool:
    output = run_dir / OUTPUT
    ranks = _world_size(run_dir)
    if ranks is None:
        # Unreadable input: trust the world size rank 0 recorded.
        first = output / DIAGNOSTICS
        if not first.is_file():
            first = output / "rank_000000" / DIAGNOSTICS
        ranks = _diagnostics_value(first, "mpi_world_size")
        if ranks is None:
            return False
    if ranks == 1:
        files = [output / DIAGNOSTICS]
    else:
        files = [output / f"rank_{rank:06d}" / DIAGNOSTICS for rank in range(ranks)]
    return all(_diagnostics_value(path, "max_steps") is not None for path in files)


def _load_toml(path: Path) -> dict[str, Any] | None:
    import tomllib

    try:
        return tomllib.loads(path.read_text(encoding="utf-8"))
    except (OSError, tomllib.TOMLDecodeError):
        return None


def _world_size(run_dir: Path) -> int | None:
    """Product of ``[parallel] nodes``, which drift-sim requires to equal the MPI ranks."""
    config = _load_toml(run_dir / INPUT)
    if config is None:
        return None
    try:
        size = 1
        for count in config.get("parallel", {}).get("nodes", [1, 1, 1]):
            size *= int(count)
    except (AttributeError, TypeError, ValueError):
        return None
    return size if size > 0 else None


def _diagnostics_value(path: Path, name: str) -> int | None:
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    for line in text.splitlines():
        key, sep, value = line.partition("=")
        if sep and key.strip() == name:
            try:
                return int(value.strip())
            except ValueError:
                return None
    return None


def _key_parts(key: str) -> list[str]:
    """``a.b`` / ``a.0.b`` / ``a[0].b`` as table names, without array indices."""
    parts = key.replace("[", ".").replace("]", "").split(".")
    return [part for part in parts if part and not part.isdigit()]


def _schema() -> dict[str, Any] | None:
    """drift.toml JSON schema from a source checkout or a wheel's data files."""
    name = "drift_config.schema.json"
    candidates = [
        _PACKAGE_DIR.parent / "schemas" / name,  # source checkout / editable install
        # wheel: <prefix>/lib/pythonX.Y/site-packages/drift -> <prefix>/share/drift/schemas
        _PACKAGE_DIR.parents[3] / "share" / "drift" / "schemas" / name
        if len(_PACKAGE_DIR.parents) > 3
        else None,
    ]
    for path in candidates:
        if path is not None and path.is_file():
            try:
                schema = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                return None
            return schema if isinstance(schema, dict) else None
    return None


def _schema_has(schema: dict[str, Any], parts: list[str]) -> bool:
    node: Any = schema
    for part in parts:
        if not isinstance(node, dict):
            return False
        ref = node.get("$ref")
        if isinstance(ref, str) and ref.startswith("#/definitions/"):
            node = schema.get("definitions", {}).get(ref.rsplit("/", 1)[-1], {})
        if node.get("type") == "array" and isinstance(node.get("items"), dict):
            node = node["items"]
        properties = node.get("properties")
        if not isinstance(properties, dict):
            # A value (or a free-form table): deeper keys are not checked.
            return node.get("additionalProperties") is not False
        if part not in properties:
            return node.get("additionalProperties") is not False
        node = properties[part]
    return True
