from __future__ import annotations

import shutil
from collections.abc import Callable
from pathlib import Path
from typing import Any

from drift.workspace import (
    ANALYSIS_DIR,
    CONFIG_FILE,
    INPUT_DIR,
    OUTPUT_DIR,
    PREPARE_DIR,
    PREPARE_RELEASE_KERNELS_DIR,
    PREPARE_RELEASE_KERNELS_WORK_DIR,
    PREPARE_VDIST_GRID_DIR,
    PREPARE_VDIST_SURFACE_DIR,
    PREPARE_VDIST_WORK_DIR,
    RAW_OUTPUT_DIR,
    RELEASE_CONFIG_FILE,
    STAGING_DIR,
)
from drift.progress import create_progress_reporter


def init_workspace(
    *,
    root: str | Path = ".",
    config_template: str | Path | None = None,
    release_config_template: str | Path | None = None,
    force: bool = False,
    progress: Callable[[str], None] | None = None,
) -> Path:
    root_path = Path(root).expanduser().resolve()
    _report(progress, f"initializing workspace at {root_path}")
    root_path.mkdir(parents=True, exist_ok=True)
    directories = (
        INPUT_DIR,
        PREPARE_DIR,
        PREPARE_VDIST_WORK_DIR,
        PREPARE_VDIST_GRID_DIR / "work",
        PREPARE_VDIST_SURFACE_DIR / "work",
        PREPARE_RELEASE_KERNELS_DIR,
        PREPARE_RELEASE_KERNELS_WORK_DIR,
        RAW_OUTPUT_DIR,
        STAGING_DIR,
        OUTPUT_DIR,
        ANALYSIS_DIR,
    )
    _report(progress, f"ensuring {len(directories)} standard directories")
    for directory in directories:
        (root_path / directory).mkdir(parents=True, exist_ok=True)
    config_status = _copy_template(
        config_template or _repo_root() / "configs" / "example_drift.toml",
        root_path / CONFIG_FILE,
        force=force,
    )
    _report(progress, f"{config_status} {root_path / CONFIG_FILE}")
    release_status = _copy_template(
        release_config_template or _repo_root() / "configs" / "example_release_kernel.toml",
        root_path / RELEASE_CONFIG_FILE,
        force=force,
    )
    _report(progress, f"{release_status} {root_path / RELEASE_CONFIG_FILE}")
    _report(progress, "workspace initialization complete")
    return root_path


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def _copy_template(source: str | Path, destination: Path, *, force: bool) -> str:
    source_path = Path(source).expanduser().resolve()
    if not source_path.exists():
        raise FileNotFoundError(source_path)
    if destination.exists() and not force:
        return "kept existing"
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source_path, destination)
    return "copied"


def _report(progress: Callable[[str], None] | None, message: str) -> None:
    if progress is not None:
        progress(message)


def main(args: Any) -> int:
    progress = create_progress_reporter("init")
    root = init_workspace(
        root=args.root,
        config_template=args.config_template,
        release_config_template=args.release_config_template,
        force=args.force,
        progress=progress,
    )
    print(f"initialized {root}")
    return 0


__all__ = ["init_workspace", "main"]
