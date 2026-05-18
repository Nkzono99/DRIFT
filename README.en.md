# DRIFT

> Dust Release, Impact, and Flight Tracker
>
> Lang: [日本語](README.md) | **English**

DRIFT is a forward test-particle simulator for charged dust release, flight, and
impact tracking. The current specification draft lives in [SPEC.md](SPEC.md).
The intended split is a Fortran simulator from `drift.toml` through output, with
Python used for external-data preparation, visualization, and run management.

## Current Scope

- Fortran core: a minimal one-step charged-particle update in uniform fields
- Fortran runner: `drift_run`, which reads a subset of `drift.toml`, injects dust
  continuously, advances particles in a particle-parallel loop, and writes CSV
  diagnostics. It can also read Python-prepared field/launch table CSV files for
  grid electric fields and release conditions
- Python wrapper: `ctypes` entry point for `libdrift.*`
- fpm / Makefile / setuptools: test, shared-library, and source-package skeleton
- Python MVP for canonical HDF5 readers, release sampling, equilibrium charging,
  `tau_Q` relaxation, `Q E + m g` trajectory integration, triangle-surface
  sticking, combined or split HDF5 output, and BEACH charge-history reading /
  target-charge calculation, MPIEMSES3D field and finbound-compatible boundary
  import in EMSES grid coordinates, raycast
  photoelectron charge increments, split prepare-phase vdist LUT generation for
  MPIEMSES3D grid targets and BEACH surface release gates, optional Python
  trajectory polarization, image force, ion drag, and near-surface correction options, plus
  `drift build-release-kernel` /
  `drift build-field-table` / `drift build-surface-table` /
  `drift build-charging-table` / `drift build-launch-table` / `drift run` /
  `drift run-fortran` / `drift convert-fortran-output` /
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
fpm run drift_run -- configs/example_drift.toml
make
python -c "from drift import Particle, advance_uniform; print('ok')"
python -m drift.cli validate --case all
```

See [docs/development.md](docs/development.md) for the current development flow.
The BEACH adhesion model adopted from `_handoff/adh.md` is summarized in
[docs/adhesion.md](docs/adhesion.md).
