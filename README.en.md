# DRIFT

> Dust Release, Impact, and Flight Tracker
>
> Lang: [日本語](README.md) | **English**

DRIFT is a forward test-particle simulator for charged dust release, flight, and
impact tracking. The current specification draft lives in [SPEC.md](SPEC.md);
this scaffold starts with the same broad shape as `vdist-solver-fortran`: a
Fortran core exposed to Python through a small wrapper.

## Current Scope

- Fortran core: a minimal one-step charged-particle update in uniform fields
- Python wrapper: `ctypes` entry point for `libdrift.*`
- fpm / Makefile / setuptools: test, shared-library, and source-package skeleton
- Python MVP for canonical HDF5 readers, release sampling, equilibrium charging,
  `tau_Q` relaxation, `Q E + m g` trajectory integration, triangle-surface
  sticking, combined or split HDF5 output, and BEACH charge-history reading /
  target-charge calculation, plus
  `drift build-release-kernel` / `drift run` / `drift validate`
- docs / AGENTS.md / `.agents/skills`: development guidance for future specs

## Requirements

- `gfortran`
- `make`
- `fpm`
- Python 3.9 or newer

## Quick Start

```bash
fpm test
make
python -c "from drift import Particle, advance_uniform; print('ok')"
python -m drift.cli validate --case uniform_field
```

See [docs/development.md](docs/development.md) for the current development flow.
