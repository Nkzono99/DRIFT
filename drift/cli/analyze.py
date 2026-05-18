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
            lines.append(f"{name} = {_format_diagnostic_value(diagnostics[name][()])}")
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


def _format_diagnostic_value(value: object) -> str:
    try:
        import numpy as np
    except ImportError:
        np = None
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, str):
        return value
    if np is not None:
        array = np.asarray(value)
        if array.ndim > 0:
            if array.dtype.kind in {"S", "O", "U"}:
                text = [
                    item.decode("utf-8") if isinstance(item, bytes) else str(item)
                    for item in array.reshape(-1)
                ]
                return "[" + ", ".join(text) + "]"
            return np.array2string(array, precision=6, separator=", ")
    return f"{float(value):.16e}"


__all__ = ["main"]
