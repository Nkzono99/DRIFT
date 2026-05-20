# DRIFT

> Dust Release, Impact, and Flight Tracker
>
> Lang: [日本語](README.md) | **English**

DRIFT is a forward test-particle simulator for charged dust release, flight, and
impact tracking. The current specification draft lives in [SPEC.md](SPEC.md).
The intended split is a Fortran simulator from `drift.toml` through output, with
Python used for external-data preparation, visualization, and run management.

## Current Scope

- Fortran core/runner: dust injection, time advance, charging, forces,
  collision, and raw CSV/text output
- Fortran runner: `drift-sim`, which reads `drift.toml`, injects dust
  continuously, advances particles in a particle-parallel loop, and writes
  combined `dust_output.h5` plus text diagnostics. It can also read
  Python-prepared field/launch table CSV files for grid electric fields and
  release conditions.
- fpm / Makefile / setuptools: Fortran tests, runner build, and Python-package skeleton
- Python workflow layer for canonical HDF5 readers, release sampling, bridge
  table generation, Fortran raw-output conversion to combined or split HDF5,
  BEACH charge-history reading / target-charge calculation, MPIEMSES3D field
  and finbound-compatible boundary import to SI canonical products, raycast
  photoelectron metadata, split prepare-phase vdist LUT generation for
  MPIEMSES3D grid targets and BEACH surface release gates, plus
  `drift init` / `drift scaffold` / `drift build-kernels` /
  `drift build-charging-kernels` / `drift build-release-kernels` / `drift pre-sim` /
  `drift build-field-table` / `drift build-surface-table` /
  `drift build-charging-table` / `drift build-launch-table` /
  `drift build-beach-case-work` / `drift build-vdist-jobs` /
  `drift build-vdist-runlist` / `drift collect-vdist-currents` /
  `drift run-vdist-runlist` / `drift convert-fortran-output` /
  `drift import-mpiemses` / `drift validate`
- docs / AGENTS.md / `.agents/skills`: development guidance for future specs

## Requirements

- `gfortran`
- `make`
- `fpm`
- Python 3.11 or newer

## Quick Start

```bash
fpm test
fpm run drift-sim -- configs/example_drift.toml
python -m drift.cli validate --case all
```

See [docs/development.md](docs/development.md) for the current development flow.
Input parameters are summarized in [docs/inputs.md](docs/inputs.md), and the
physics models including BEACH adhesion are summarized in
[docs/physics.md](docs/physics.md).
