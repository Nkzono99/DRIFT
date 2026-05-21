from __future__ import annotations

import sys
import time
from collections.abc import Callable


def create_progress_reporter(command: str) -> Callable[[str], None]:
    start = time.monotonic()

    def report(message: str) -> None:
        elapsed = time.monotonic() - start
        print(f"[{command} {elapsed:7.1f}s] {message}", file=sys.stderr, flush=True)

    return report


__all__ = ["create_progress_reporter"]
