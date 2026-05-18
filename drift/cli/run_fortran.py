from __future__ import annotations

import shutil
import subprocess
from typing import Any


def main(args: Any) -> int:
    executable = args.executable or shutil.which("drift_run")
    if executable:
        command = [executable, args.config]
    else:
        command = ["fpm", "run", "drift_run", "--", args.config]
    completed = subprocess.run(command, check=False)
    return int(completed.returncode)


__all__ = ["main"]
