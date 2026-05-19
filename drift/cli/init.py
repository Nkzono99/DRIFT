from __future__ import annotations

import shutil
from pathlib import Path
from typing import Any

from drift.workspace import (
    ANALYSIS_DIR,
    CONFIG_FILE,
    INPUT_DIR,
    OUTPUT_DIR,
    PREPARE_BRIDGE_DIR,
    PREPARE_DIR,
    PREPARE_RELEASE_KERNELS_DIR,
    PREPARE_RELEASE_KERNELS_WORK_DIR,
    PREPARE_VDIST_GRID_DIR,
    PREPARE_VDIST_SURFACE_DIR,
    RAW_OUTPUT_DIR,
    RELEASE_CONFIG_FILE,
    STAGING_DIR,
)


def init_workspace(
    *,
    root: str | Path = ".",
    config_template: str | Path | None = None,
    release_config_template: str | Path | None = None,
    force: bool = False,
) -> Path:
    root_path = Path(root).expanduser().resolve()
    root_path.mkdir(parents=True, exist_ok=True)
    for directory in (
        INPUT_DIR,
        PREPARE_DIR,
        PREPARE_BRIDGE_DIR,
        PREPARE_VDIST_GRID_DIR / "work",
        PREPARE_VDIST_SURFACE_DIR / "work",
        PREPARE_RELEASE_KERNELS_DIR,
        PREPARE_RELEASE_KERNELS_WORK_DIR,
        RAW_OUTPUT_DIR,
        STAGING_DIR,
        OUTPUT_DIR,
        ANALYSIS_DIR,
    ):
        (root_path / directory).mkdir(parents=True, exist_ok=True)
    _copy_template(
        config_template or _repo_root() / "configs" / "example_drift.toml",
        root_path / CONFIG_FILE,
        force=force,
    )
    _copy_template(
        release_config_template or _repo_root() / "configs" / "example_release_kernel.toml",
        root_path / RELEASE_CONFIG_FILE,
        force=force,
    )
    return root_path


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def _copy_template(source: str | Path, destination: Path, *, force: bool) -> None:
    source_path = Path(source).expanduser().resolve()
    if not source_path.exists():
        raise FileNotFoundError(source_path)
    if destination.exists() and not force:
        return
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source_path, destination)


def main(args: Any) -> int:
    root = init_workspace(
        root=args.root,
        config_template=args.config_template,
        release_config_template=args.release_config_template,
        force=args.force,
    )
    print(f"initialized {root}")
    return 0


__all__ = ["init_workspace", "main"]
