# Validation Plan

The validation cases are listed in [../SPEC.md](../SPEC.md#14-検証項目).

Initial targets:

- Gravity-only ballistic trajectory against the analytic solution
  (`python -m drift.cli validate --case ballistic_gravity`).
- Uniform electric field plus gravity trajectory against the analytic solution
  (`python -m drift.cli validate --case uniform_field`).
- Uniform magnetic field one-step Lorentz update
  (`python -m drift.cli validate --case uniform_magnetic_field`).
- Charging equilibrium from analytic OML-like lookup tables.
- Charge relaxation against the analytic one-step exponential update.
- Polarization force against an analytic `grad(|E|^2)` field.
- Image force against the analytic grounded-plane distance law.
- Ion drag force against the MVP uniform ion-flow momentum-flux law.
- Near-surface correction against the MVP locally charged-plane field law.
- Release-kernel face, velocity, direction, and charge sampling probabilities.
- Flux conservation for steady sources.
- Accumulation map conservation against the impact diagnostics, plus a
  deterministic multi-face/source-to-sink distribution check.
- Surface collision with both direct segment hit and `surface_detection_substep`
  detection for a curved Verlet path.
- BEACH charge-history postprocess into a release kernel with charging-time weights
  and Monte Carlo velocity diagnostics.
- Prepare-phase end-to-end smoke test covering split grid/surface vdist LUTs,
  BEACH release-kernel generation, and `drift run`.
- Fortran bridge smoke test covering canonical HDF5 input validation, generated
  CSV bridge tables/config, and Fortran raw CSV to canonical HDF5 conversion.
- Canonical HDF5 schema smoke validation for `field_snapshot.h5`,
  `charging_lut.h5`, `release_kernel.h5`, combined `dust_output.h5`,
  and split SPEC output files.

Implemented CLI validation cases:

```bash
python -m drift.cli validate --case all
python -m drift.cli validate --case ballistic_gravity
python -m drift.cli validate --case uniform_field
python -m drift.cli validate --case uniform_magnetic_field
python -m drift.cli validate --case charging_equilibrium
python -m drift.cli validate --case release_sampling
python -m drift.cli validate --case surface_collision
python -m drift.cli validate --case charge_relaxation
python -m drift.cli validate --case polarization_force
python -m drift.cli validate --case image_force
python -m drift.cli validate --case ion_drag_force
python -m drift.cli validate --case near_surface_correction
python -m drift.cli validate --case source_scaling
python -m drift.cli validate --case flux_conservation
python -m drift.cli validate --case accumulation_map
python -m drift.cli validate --case beach_release_kernel
python -m drift.cli validate --case prepare_pipeline
python -m drift.cli validate --case fortran_pipeline_bridge
python -m drift.cli validate --case hdf5_schema
```
