from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

from drift.prepare.paths import vdist_runner_paths


def write_vdist_runner(
    output: Path,
    *,
    targets: tuple[str, ...],
    progress: Callable[[str], None] | None = None,
) -> None:
    paths = vdist_runner_paths(output)
    paths["workdir"].mkdir(parents=True, exist_ok=True)
    script = "\n".join(
        [
            "#!/usr/bin/env bash",
            "set -euo pipefail",
            'ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"',
            'KEEP_GOING="${DRIFT_VDIST_KEEP_GOING:-1}"',
            "",
            "run_one() {",
            '  local target="$1"',
            '  local runlist="$ROOT/$target/runlist.csv"',
            '  local log="$ROOT/$target/execution.csv"',
            '  if [[ ! -f "$runlist" ]]; then',
            '    echo "missing $target vdist runlist: $runlist" >&2',
            "    return 1",
            "  fi",
            '  echo "run $target vdist: $runlist"',
            '  if [[ "$KEEP_GOING" == "1" || "$KEEP_GOING" == "true" ]]; then',
            '    drift run-vdist-runlist --runlist "$runlist" --log "$log" --keep-going',
            "  else",
            '    drift run-vdist-runlist --runlist "$runlist" --log "$log"',
            "  fi",
            "}",
            "",
            *[f'run_one "{target}"' for target in targets],
            "",
        ]
    )
    job = "\n".join(
        [
            "#!/usr/bin/env bash",
            "set -euo pipefail",
            'cd "$(dirname "${BASH_SOURCE[0]}")"',
            "bash ./run_vdist.sh",
            "",
        ]
    )
    _progress(progress, f"writing aggregate vdist runner {paths['job']}")
    paths["script"].write_text(script, encoding="utf-8")
    paths["job"].write_text(job, encoding="utf-8")
    paths["script"].chmod(0o755)
    paths["job"].chmod(0o755)


def _progress(progress: Callable[[str], None] | None, message: str) -> None:
    if progress is not None:
        progress(message)


__all__ = ["write_vdist_runner"]
