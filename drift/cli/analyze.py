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
    input_path = _diagnostics_input_path(Path(args.input))
    with h5py.File(input_path, "r") as handle:
        diagnostics = handle["diagnostics"]
        lines = ["DRIFT diagnostics summary"]
        for name in sorted(diagnostics.keys()):
            lines.append(f"{name} = {float(diagnostics[name][()]):.16e}")
    summary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {summary_path}")
    return 0


def _diagnostics_input_path(path: Path) -> Path:
    if path.is_dir():
        diagnostics = path / "drift_diagnostics.h5"
        if not diagnostics.exists():
            raise FileNotFoundError(f"split output diagnostics not found: {diagnostics}")
        return diagnostics
    return path


__all__ = ["main"]
