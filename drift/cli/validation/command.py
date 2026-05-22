from __future__ import annotations

from typing import Any

from .cases import VALIDATION_CASES


def main(args: Any) -> int:
    if args.case == "all":
        cases = VALIDATION_CASES
    else:
        if args.case not in VALIDATION_CASES:
            names = ", ".join(["all"] + sorted(VALIDATION_CASES))
            raise SystemExit(f"unknown validation case: {args.case}; choose one of: {names}")
        cases = {args.case: VALIDATION_CASES[args.case]}
    for name, validator in cases.items():
        validator()
        print(f"validation passed: {name}")
    return 0


__all__ = ["main"]
