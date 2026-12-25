# Changelog

## [Unreleased]

### Changed

- `ohhelp2` is pinned to v2.7.2 (was a commit just before v2.1.3). A transbound that gives a rank more
  particles than its buffer holds now stops with `transbound: local particle buffer overflow` and the
  numbers, before any particle moves. Before, it wrote past the end of the buffer, and DRIFT stopped
  at the next particle count with `OhHelp particle count outside buffer` (or crashed). If a run stops
  this way, raise `[parallel] ohhelp_capacity_percent` or `ohhelp_min_local_particles`.
- Building with gfortran needs version 9 or newer, because `ohhelp2` uses `is_contiguous`.

## [0.2.0] - 2026-12-10

### Added

- runops adapter `drift.runops_adapter:Adapter` (entry point `drift` in `runops.adapters`, runops 2.13
  or later): applies run parameters to `input/drift.toml`, writes output to `work/latest`, refuses
  missing products, judges completion from every rank's `drift_diagnostics.txt`, warns about
  per-run changes to product sections, and makes `runo submit` refuse runs that would start the
  `drift` Python CLI or a rank count that differs from `[parallel] nodes`. The wheel ships the
  agent skill `drift-runops`.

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
