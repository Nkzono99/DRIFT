from __future__ import annotations

from pathlib import Path


INPUT_DIR = Path("inputs")
PREPARE_DIR = Path("prepare")
RUN_DIR = Path("run")
OUTPUT_DIR = Path("output")
ANALYSIS_DIR = Path("analysis")

CONFIG_FILE = Path("drift.toml")
RELEASE_CONFIG_FILE = Path("release_kernel.toml")
FIELD_SNAPSHOT = INPUT_DIR / "field_snapshot.h5"
PLASMA_TOML = INPUT_DIR / "plasma.toml"
CHARGING_LUT = INPUT_DIR / "charging_lut.h5"
SURFACE_CHARGING_LUT = INPUT_DIR / "surface_charging_lut.h5"
RELEASE_KERNEL = INPUT_DIR / "release_kernel.h5"
FIELD_SUMMARY = PREPARE_DIR / "field_summary.json"
PREPARE_MANIFEST = PREPARE_DIR / "prepare_manifest.json"
PREPARE_FIELD_SNAPSHOT = PREPARE_DIR / "field_snapshot.h5"
PREPARE_CHARGING_LUT = PREPARE_DIR / "charging_lut.h5"
PREPARE_SURFACE_CHARGING_LUT = PREPARE_DIR / "surface_charging_lut.h5"
PREPARE_RELEASE_KERNEL = PREPARE_DIR / "release_kernel.h5"
RAW_OUTPUT_DIR = RUN_DIR / "raw"
STAGING_DIR = RUN_DIR / "staging"
DUST_OUTPUT = OUTPUT_DIR / "dust_output.h5"


__all__ = [
    "ANALYSIS_DIR",
    "CHARGING_LUT",
    "CONFIG_FILE",
    "DUST_OUTPUT",
    "FIELD_SNAPSHOT",
    "FIELD_SUMMARY",
    "INPUT_DIR",
    "OUTPUT_DIR",
    "PLASMA_TOML",
    "PREPARE_DIR",
    "PREPARE_CHARGING_LUT",
    "PREPARE_FIELD_SNAPSHOT",
    "PREPARE_MANIFEST",
    "PREPARE_RELEASE_KERNEL",
    "PREPARE_SURFACE_CHARGING_LUT",
    "RAW_OUTPUT_DIR",
    "RELEASE_CONFIG_FILE",
    "RELEASE_KERNEL",
    "RUN_DIR",
    "STAGING_DIR",
    "SURFACE_CHARGING_LUT",
]
