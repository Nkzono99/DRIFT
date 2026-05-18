from __future__ import annotations

from pathlib import Path
from typing import Any


def main(args: Any) -> int:
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required for `drift analyze`") from exc

    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    summary_path = output / "summary.txt"
    with h5py.File(args.input, "r") as handle:
        diagnostics = handle["diagnostics"]
        lines = ["DRIFT diagnostics summary"]
        for name in sorted(diagnostics.keys()):
            lines.append(f"{name} = {float(diagnostics[name][()]):.16e}")
    summary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {summary_path}")
    return 0


__all__ = ["main"]
