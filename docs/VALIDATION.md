# Validation Plan

The validation cases are listed in [../SPEC.md](../SPEC.md#14-検証項目).

Initial targets:

- Fortran integrator and runner behavior, including uniform fields, source
  injection, charging, forces, collision, and output diagnostics (`fpm test`).
- Charging equilibrium from analytic OML-like lookup tables.
- Release-kernel face, velocity, direction, and charge sampling probabilities.
- Fortran flux, accumulation, diagnostics, and source-to-sink output consistency
  through the Fortran test suite and finbound bridge smoke tests.
- BEACH charge-history postprocess into a release kernel with charging-time weights
  and Monte Carlo velocity diagnostics.
- Prepare-phase smoke test covering split grid/surface vdist LUTs and BEACH
  release-kernel generation.
- Fortran bridge smoke test covering raw CSV to canonical HDF5 conversion.
- Canonical HDF5 schema smoke validation for `field_snapshot.h5`,
  `charging_lut.h5`, `release_kernels.h5`, combined `dust_output.h5`,
  and split SPEC output files.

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
