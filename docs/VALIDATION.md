# Validation Plan

The validation cases are listed in [../SPEC.md](../SPEC.md#14-検証項目).

Initial targets:

- Fortran integrator and runner behavior, including uniform fields, source
  injection, charging, forces, collision, and output diagnostics (`fpm test`).
- Charging equilibrium from analytic OML-like lookup tables.
- Release-kernel face, velocity, direction, and charge sampling probabilities.
- Fortran flux, grid accumulation, and diagnostics consistency
  through the Fortran test suite and HDF5 input smoke tests.
- finbound v0.7.1 integration (`test_finbound_collision`): all 22 canonical
  primitive codes, stationary segments, finite-cylinder second roots,
  near-linear hyperboloid intersections, short sphere-crossing segments,
  tangency, endpoint/release contacts, nearest-hit selection, material tags,
  equal-distance priorities, and independent geometry copies.
- BEACH charge-history postprocess into a release kernel with charging-time weights
  and Monte Carlo velocity diagnostics.
- Prepare-phase smoke test covering split grid/surface vdist LUTs and BEACH
  release-kernel generation.
- Canonical HDF5 schema smoke validation for `field_snapshot.h5`,
  `charging_lut.h5`, `release_kernels.h5`, and combined `dust_output.h5`.

Implemented CLI validation cases:

```bash
python -m drift.cli validate --case all
python -m drift.cli validate --case charging_equilibrium
python -m drift.cli validate --case release_sampling
python -m drift.cli validate --case source_scaling
python -m drift.cli validate --case beach_release_kernel
python -m drift.cli validate --case prepare_pipeline
python -m drift.cli validate --case hdf5_schema
```
