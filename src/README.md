# Fortran Source Layout

DRIFT の Fortran source は MPIEMSES3D の層分けに合わせて、低レベル型、
実行 driver、物理モデル、I/O、MPI runtime を分けています。Fortran module 名は
既存の `drift_*` のまま維持し、directory は責務を読むための分類として使います。

```text
src/
  drift.f90                 public module aggregator
  core/
    common/                 kind, constants
    types/                  particle, field, simulation state types
    utils/                  small reusable numerical utilities
  main/
    config/                 drift.toml parser and runner config
    driver/                 top-level simulation orchestration
  physics/
    fields/                 field interpolation and charging table lookup
    forces/                 Lorentz, gravity, image, ion drag, near-surface forces
    particles/              source injection, particle stepping, history, accumulators
    collision/              finbound, surface geometry, collision helpers
  io/
    hdf5/                   canonical HDF5 input/output
    tables/                 CSV bridge table readers
    diagnostics/            text/CSV fallback diagnostics
  mpi/
    runtime/                MPI startup, rank split, output policy
```

Dependency direction should stay mostly top-down:

- `core/*` must not depend on `main/*`, `physics/*`, `io/*`, or `mpi/*`.
- `physics/*` may use `core/*` and runner types, but should not parse files.
- `io/*` may translate external products into runner types, but should not own
  simulation time stepping.
- `main/driver` wires config, IO, MPI policy, physics, and output together.

If a module grows enough to need further subdivision, prefer adding a directory
under the existing layer before creating a new top-level layer.
