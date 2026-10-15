"""Optional vdist API boundary; importing DRIFT never imports vdsolverf."""
from importlib import import_module


def vdist_module(name: str):
    try:
        return import_module("vdsolverf." + name)
    except ImportError as exc:
        raise ImportError(
            "vdist batch charging requires the optional 'vdist' extra: "
            "pip install 'drift-simulator[vdist]' (vdist-solver-fortran>=1.8)"
        ) from exc
