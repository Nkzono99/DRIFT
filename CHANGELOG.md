# Changelog

## [Unreleased]

### Changed

- DRIFT is distributed under the Apache License 2.0 (`LICENSE`); the README notes the OhHelp
  non-commercial terms that apply to the required `ohhelp2` dependency.
- The vdist extra is installed from the checkout (`pip install -e ".[vdist]"`); DRIFT is not on PyPI.
- The MPI test and benchmark scripts require `DRIFT_TSSRUN_QUEUE` instead of defaulting to a site partition.

## [0.1.1] - 2026-11-23

### Fixed

- Use surface face IDs to look up equilibrium charge for release kernels.
- Align OhHelp field and charging lookups with the grid data at clipped boundaries.
- Use the actual sampled radii when accumulating particle charge on the output grid.
- Check collisions along periodic trajectories and advance charging only to the first impact or escape.

## [0.1.0] - 2026-10-21

First tagged release. See `.release-notes/v0.1.0.md` for highlights.

### Added

- Fortran runner `drift-sim` with MPI/OhHelp spatial decomposition, HDF5 inputs/outputs,
  Lorentz/gravity/polarization/image/ion-drag/near-surface forces and finbound v0.7.1 collisions.
- `[pipeline]` declarations and the `drift init --level / prepare / status / submit / build / run`
  workflow; low-level commands under `drift tool`.
- Analytic Maxwell OML charging LUTs and the vdist-solver-fortran batch backend with thermal and
  autorange velocity boxes.
- `current_balance` and `stochastic` transient charging modes.
- `equilibrium_status` codes (root, above_grid, multiple, below_grid, no_current), their summary
  in `drift status` / `inspect-charging-lut`, and the runner counter `charging_no_equilibrium_lookups`.
- Analytic release launch models, `charge_model`, `rate_model`, BEACH-derived release kernels.
- `drift sweep` parameter studies and `drift analyze` / `Drift(path)` analysis.

## 0.1.0.dev0

- Initial DRIFT scaffold for a forward charged dust test-particle simulator.
